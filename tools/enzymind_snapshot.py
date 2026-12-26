"""Revalidate the original strain queries, keeping only exact, versioned cross-references."""

import hashlib, json
from urllib.parse import urlencode
from enzyme_miner.sources import ROOT, UNIPROT, write_json
from enzyme_miner.uniprot_paging import collect_pages, json_records
from enzyme_miner.mining_frozen import CURRENT_LIBRARY
from enzyme_miner.ezhit_full_worker import read_library
from tools.enzymind_longseq_baseline import OUT


def records(body):
    rows = []
    for r in json_records(body):
        xrefs = {}
        for x in r.get("uniProtKBCrossReferences", []):
            if x["database"] in {"PDB", "RefSeq", "InterPro", "Pfam"}:
                xrefs.setdefault(x["database"], []).append(x["id"])
        seq = r["sequence"]["value"]
        rows.append(
            dict(
                accession=r["primaryAccession"],
                secondary=r.get("secondaryAccessions", []),
                sequence_id=hashlib.sha256(seq.encode()).hexdigest(),
                taxon=str(r["organism"]["taxonId"]),
                version=r["entryAudit"]["entryVersion"],
                xrefs=xrefs,
            )
        )
    return rows


def build(out):
    base, sha = read_library(CURRENT_LIBRARY)
    cfg = json.loads((ROOT / "experiments/phase3_multispecies_hydrolysis.json").read_text(encoding="utf8"))
    queries = [cfg["protein_library_query"], base["source"]["scopes"]["proteomes"]["UniProtKB"]["query"]]
    expected = {
        (r["accession"], sid, str(r["taxonomy_id"])): r
        for sid, p in base["proteins"].items()
        for r in p["records"]
        if r["database"] == "UniProtKB"
    }
    updates = {}
    receipts = []
    for q in queries:
        url = UNIPROT + "/search?" + urlencode({"query": q, "format": "json", "size": 250})
        result = collect_pages(
            url, out / "library" / "pages", "application/json", records, lambda x: x["accession"]
        )
        info = {k: result[k] for k in ("release", "total", "complete", "error")}
        info.update(query=q, received=len(result["records"]), pages=len(result["pages"]))
        print(info, flush=True)
        if not result["complete"] or not result["total"]:
            raise ValueError("No verified provider snapshot")
        receipts.append(info)
        for item in result["records"]:
            key = (item["accession"], item["sequence_id"], item["taxon"])
            original = expected.pop(key, None)
            if (
                not original
                or result["release"] != original["database_release"]
                or str(item["version"]) != str(original["entry_version"])
            ):
                raise ValueError("Release drift, rebuild the versioned sequence index before switching")
            updates[item["accession"]] = item
    if expected:
        raise ValueError("Missing provider records")
    index = dict(schema=1, base_sha256=sha, receipts=receipts, records=updates)
    write_json(out / "library" / "snapshot.json", index)
    print(len(updates), sum(len(x["secondary"]) for x in updates.values()), flush=True)


if __name__ == "__main__":
    build(OUT)
