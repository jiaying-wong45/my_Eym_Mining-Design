"""Reuse the original EzHit archives and score only the exact expansion delta."""

import gzip
import json

from .compatibility.inputs import read_json
from .mining_ezhit_cache import read_full_scores, reuse_full_scores
from .mining_frozen import CURRENT_LIBRARY, CURRENT_SHA256
from .sources import ROOT, readable_archive, write_json


BASE_LIBRARY = ROOT / "experiments/phase3_multispecies_protein_library.json.gz"
BASE_HASH = "b9fcc67051931a526e10ee14b5b4a88ef13cd046b61eb46d516d44c6c799f1b4"
BASE_DATABASE_HASH = "c43e01ef6af38b41ece508b98e3eee08c06c9cd4d8433aa84d23a611a14d15fb"
DELTA_HASH = "e0c236b8de42fc701c9c13b4f06e01bf2992178ca1ff882b8b3dc617a786d25b"
BASE_ARCHIVE = "results/ezhit_full_multispecies"
LYXOSE_ARCHIVE = "aacfdf54ce279782fee46643065f30fc0599f551db338844adf5ca89a50db3eb"
DELTA_ARCHIVE = "phase3-v2-delta-four-species"
DELTA_WORK = ROOT / "data/agent_multichannel/expansion" / DELTA_ARCHIVE
PUBLISHED = ROOT / "github_publish/my_Eym_Mining-Design"
SCORE_FILES = ("resume_validation.json", "status.json", "scores.sqlite3")
EXPANDED_TARGETS = {"30680", "58149", "14202"}


def locate_archive(name, local=None):
    public = f"results/ezhit_agent_runs/{name}"
    paths = [ROOT / public, PUBLISHED / public]
    if local is not None:
        paths.insert(0, local)
    return readable_archive(paths, SCORE_FILES)


def exact_reaction_archives(query, library_hash):
    """Find sealed full-library scores independent of the archive's query alias."""
    from .mining_structure_review import directed_reaction

    target = directed_reaction(query["reaction_smiles"])
    if not target:
        return
    for root in (ROOT, PUBLISHED):
        for status_path in sorted((root / "results/ezhit_agent_runs").glob("*/status.json")):
            try:
                status = read_json(status_path)
                if not status.get("complete") or status["config"]["library_sha256"] != library_hash:
                    continue
                matches = [row for row in status["queries"] if directed_reaction(row["reaction_smiles"]) == target]
                if len(matches) == 1 and readable_archive([status_path.parent], SCORE_FILES):
                    yield status_path.parent, matches[0]
            except (OSError, ValueError, KeyError):
                continue


def historical_archive(identifier):
    if identifier == "14202":
        return locate_archive(LYXOSE_ARCHIVE, ROOT / "data/agent_multichannel/ezhit_checkpoints" / LYXOSE_ARCHIVE / "cci_result")
    return readable_archive((ROOT / BASE_ARCHIVE, PUBLISHED / BASE_ARCHIVE), SCORE_FILES)


def prepare_delta(output):
    from .ezhit_full_worker import read_library

    baseline, parent_hash = read_library(BASE_LIBRARY)
    expanded, library_hash = read_library(CURRENT_LIBRARY)
    if parent_hash != BASE_HASH or library_hash != CURRENT_SHA256 or not baseline["proteins"].keys() < expanded["proteins"].keys():
        raise ValueError("Cannot derive the exact delta from these frozen libraries")
    proteins = {key: row for key, row in expanded["proteins"].items() if key not in baseline["proteins"]}
    count = sum(len(row["records"]) for row in proteins.values())
    subset = {"schema": 1, "complete": True, "accessions": count, "excluded": [], "proteins": proteins,
              "source": {"release": "phase3-industrial-four-species-v2-delta", "complete": True, "total": count,
                         "parent_sha256": parent_hash, "expanded_sha256": library_hash}}
    output.mkdir(parents=True, exist_ok=True)
    library_path = output / "delta_library.json.gz"
    payload = json.dumps(subset, ensure_ascii=False, sort_keys=True, separators=(",", ":")).encode("utf-8")
    library_path.write_bytes(gzip.compress(payload, compresslevel=6, mtime=0))
    queries = {}
    for identifier in sorted(EXPANDED_TARGETS):
        source = historical_archive(identifier)
        query = next(row for row in read_json(source / "run_config.json")["queries"] if row["id"] == identifier)
        queries[identifier] = query
    query_path = output / "queries.json"
    write_json(query_path, list(queries.values()))
    return library_path, query_path, len(proteins)


def expanded_scores(library, query, output, minimum):
    from .ezhit_full_worker import read_library

    identifier = query["id"]
    historical = historical_archive(identifier)
    if historical is None:
        raise FileNotFoundError("Verified historical EzHit scoring is unavailable for this reaction")
    base_rows, base_queries, base = read_full_scores(historical)
    if (base["source_library_sha256"] != BASE_HASH or base_queries.get(identifier) != query["reaction_smiles"] or
            base["feature_versions"] is None and base["database_sha256"] != BASE_DATABASE_HASH):
        raise ValueError("Historical EzHit scores cannot be authenticated for this reaction and feature recipe")
    source_library, digest = read_library(BASE_LIBRARY)
    if digest != BASE_HASH or not (base_rows.keys() == source_library["proteins"].keys() <= library["proteins"].keys()):
        raise ValueError("Historical EzHit sequences do not exactly match the parent library")
    delta_count = 0
    if path := locate_archive(DELTA_ARCHIVE, DELTA_WORK / "cci_result"):
        delta_rows, delta_queries, delta = read_full_scores(path)
        if (delta_queries.get(identifier) != query["reaction_smiles"] or delta["source_library_sha256"] != DELTA_HASH or
                not delta["feature_versions"] or
                base["feature_versions"] and base["feature_versions"] != delta["feature_versions"] or
                delta_rows.keys() != library["proteins"].keys() - base_rows.keys()):
            raise ValueError("Delta EzHit scores do not match the exact expansion and reaction contract")
        delta_count = len(delta_rows)
        rows = {**base_rows, **delta_rows}
    else:
        delta = None
        rows = base_rows
    receipt = {**base, "target_library_sha256": CURRENT_SHA256, "historical": base, "delta": delta}
    cache = {"rows": rows, "queries": {identifier: query["reaction_smiles"]}, "provenance": receipt}
    result = reuse_full_scores(library, query, output, None, cache, minimum)
    return {**result, "historical_reused": len(base_rows), "expansion_scored": delta_count,
            "error": None if result["complete"] else "Verified delta scores are pending for the current frozen library"}
