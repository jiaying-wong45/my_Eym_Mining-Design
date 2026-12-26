"""Read top-level InterPro families with explicitly annotated catalytic GO functions."""

import gzip, json, re
from xml.etree import ElementTree
from enzyme_miner.sources import ROOT, digest, write_json
from enzyme_miner.enzymind_p0_report import observed_profiles
from tools.enzymind_longseq_baseline import OUT


def build(out):
    database = ROOT / "data/phase3_final/interpro/interpro.xml.gz"
    base = ROOT / "enzyme_miner/enzymind_interpro_families.json"
    resource = json.loads(base.read_bytes())
    if digest(database) != resource["sha256"]:
        raise ValueError("InterPro release mismatch")
    ids = {
        p
        for path in out.glob("R00/workbench/*/exports/candidate_overall_ranking.json")
        for row in json.loads(path.read_bytes())["candidates"]
        for p in observed_profiles(row, direct=True)
        if p.startswith("IPR")
    }
    if not ids:
        raise ValueError("No directly annotated profiles")
    ids.difference_update(r["id"] for r in resource["families"])
    families = []
    with gzip.open(database) as stream:
        for _, x in ElementTree.iterparse(stream):
            if x.tag != "interpro":
                continue
            code = x.get("id")
            if code in ids and x.get("type") == "Family" and x.find("parent_list") is None:
                functions = {
                    node.get("id"): node.findtext("description")
                    for node in x.findall("./class_list/classification")
                    if re.search(
                        r"(?i)(?:ase activity|catalytic activity)$", node.findtext("description") or ""
                    )
                }
                if functions:
                    families.append(
                        dict(id=code, name=x.findtext("name"), profiles=[code], evidence=functions)
                    )
            x.clear()
    resource.update(
        scope="Direct top-level InterPro Family entries with enzyme activity GO annotations in observed proteins. No substrate specificity implied.",
        families=sorted(families, key=lambda x: x["id"]),
    )
    write_json(base.with_name("enzymind_interpro_extensions.json"), resource)
    print(len(families), "direct catalytic family entries")


if __name__ == "__main__":
    build(OUT)
