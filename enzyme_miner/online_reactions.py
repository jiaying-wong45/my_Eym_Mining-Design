"""Scoped public reaction records used when the interactive snapshots are incomplete."""

import json
import re
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from urllib.parse import urlencode

from .compatibility.inputs import pull_interactive


RHEA_GRAPH = "https://sparql.rhea-db.org/sparql"


@lru_cache(maxsize=128)
def rhea_record(identifier):
    identifier = int(identifier)
    query = f"""
PREFIX rh: <http://rdf.rhea-db.org/>
SELECT DISTINCT ?master ?forward ?reverse ?both ?ec ?transport WHERE {{
    VALUES ?entry {{ rh:{identifier} }}
    {{ BIND(?entry AS ?master) }} UNION {{ ?master (rh:directionalReaction|rh:bidirectionalReaction) ?entry }}
    ?master rh:id ?masterId ; rh:status rh:Approved ; rh:side ?left ;
            rh:directionalReaction ?forward, ?reverse ; rh:bidirectionalReaction ?both .
    FILTER(STRENDS(STR(?left), "_L"))
    ?forward rh:substrates ?left .
    ?reverse rh:products ?left .
    OPTIONAL {{ ?master rh:ec ?ec }}
    OPTIONAL {{ ?master rh:isTransport ?transport }}
}}
"""
    url = RHEA_GRAPH + "?" + urlencode({"query": query, "format": "application/sparql-results+json"})
    body, _ = pull_interactive(url, "application/sparql-results+json")
    rows = json.loads(body)["results"]["bindings"]
    quartets = {tuple(int(row[field]["value"].rsplit("/", 1)[-1])
                      for field in ("master", "forward", "reverse", "both")) for row in rows}
    if len(quartets) != 1:
        raise ValueError("Rhea 未返回唯一的有向反应映射。")
    master, forward, reverse, both = quartets.pop()
    if identifier not in {master, forward, reverse, both} or len({master, forward, reverse, both}) != 4:
        raise ValueError("Rhea 返回的方向编号与查询不符。")
    ec = sorted({match[0] for row in rows
                 if (match := re.search(r"(?:\d+\.){3}[\d-]+$", row.get("ec", {}).get("value", "")))})
    return {"master": master, "directions": (forward, reverse, both), "ec": ec,
            "transport": any(row.get("transport", {}).get("value") == "true" for row in rows), "source": url}


def reaction_structure(step):
    """Build directed SMILES from exact Rhea participants and concrete ChEBI records."""
    from .activity import chemical_record
    from .mining_similarity import normalized_reaction
    from .sources import QUERY_ONLY

    selected = step.get("rhea_direction_id")
    directions = step.get("rhea_direction_ids")
    if not selected or not directions or selected not in directions[:2]:
        raise ValueError("请用有向 Rhea 编号或完整的有向反应式确认反应方向。")
    participants = step.get("rhea_participants") or []
    if len(participants) != 2 or any(not side for side in participants):
        raise ValueError("Rhea 未提供可核验的反应参与物。")
    if step.get("rhea_transport") or any(
        not entry["chebi"] for side in participants for entry in side
    ):
        raise ValueError("存在不能用具体 ChEBI 小分子重建的反应参与物。")
    identifiers = sorted({entry["chebi"] for side in participants for entry in side})
    with ThreadPoolExecutor(max_workers=4) as pool:
        records = dict(zip(identifiers, pool.map(lambda number: chemical_record(number, QUERY_ONLY), identifiers),
                           strict=True))
    missing = [f"CHEBI:{identifier}" for identifier, row in records.items()
               if row is None or row.get("variable_polymer")]
    if missing:
        raise ValueError("无法核实完整结构：" + "、".join(missing))
    raw = ">>".join(".".join(records[item["chebi"]]["smiles"] for item in side for _ in range(item["count"]))
                   for side in participants)
    smiles, _ = normalized_reaction(raw)
    forward, reverse, both = directions
    row = {"rhea": selected, "master": step["rhea"][0], "direction": "LR" if selected == forward else "RL",
           "bidirectional": both, "opposite": reverse if selected == forward else forward,
           "ec": step["ec"], "equation": step["equation"], "reaction_smiles": smiles, "source": step["rhea_url"]}
    return {"record": row, "reaction_smiles": smiles, "source_reaction_smiles": raw,
            "hydrolysis_orientation_applied": False,
            "structure_source": "rhea_chebi_query", "sources": [records[key]["source"] for key in identifiers]}
