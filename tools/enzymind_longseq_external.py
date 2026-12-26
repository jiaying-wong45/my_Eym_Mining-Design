"""Verified Pfam-A scans for retrieved proteins outside the frozen sequence universe."""

import gzip, json
from argparse import Namespace
from hashlib import sha256
from tools.enzymind_longseq_baseline import ROOT, OUT
from tools.scan_pfam_release import run
from enzyme_miner.sources import write_json
from enzyme_miner.mining_pfam_cache import read_scan, interpro_crosswalk, domain_evidence, digest


def observed_candidates(out):
    # An insufficient decision pool may still have a valid union and an overall ranking.
    for result in out.glob("*/workbench/*/result.json"):
        exported = result.parent / "exports/candidate_overall_ranking.json"
        if exported.is_file():
            yield from json.loads(exported.read_bytes())["candidates"]
        elif (result.parent / "flow.json").is_file():
            yield from json.loads(result.read_bytes())["multichannel"]["union"]


def scan(out):
    folder = out / "library/external"
    folder.mkdir(parents=True, exist_ok=True)
    proteins = {}
    for row in observed_candidates(out):
        if row.get("pfam_full_scan_status") != "outside_frozen_library":
            continue
        seq = row["sequence"]
        sid = sha256(seq.encode("ascii")).hexdigest()
        if sid != row["sequence_id"]:
            raise ValueError("Non-exact sequence")
        proteins[sid] = dict(sequence=seq, length=len(seq))
    dest = folder / "index.json"
    index = json.loads(dest.read_bytes()) if dest.exists() else {}
    for key in index:
        proteins.pop(key, None)
    if not proteins:
        return
    raw = json.dumps(dict(complete=True, proteins=proteins), sort_keys=True).encode()
    scope = sha256(raw).hexdigest()
    file = folder / (scope[:14] + ".json.gz")
    file.write_bytes(gzip.compress(raw, mtime=0))
    output = folder / scope[:14]
    print(len(proteins), "external sequences", flush=True)
    run(
        Namespace(
            threads=4,
            batch_size=256,
            dependencies=ROOT / "data/tools/sequence_audit_sources/deps",
            library=file,
            output=output,
            cache=folder / "checkpoints",
            archive_cache=ROOT / "data/phase3_final/pfam_transfer",
            require_cached_archive=True,
        )
    )
    domains, meta = read_scan(
        output, scope, digest(output / "status.json"), digest(output / "domains.jsonl.gz")
    )
    if meta["proteins"] != len(proteins) or not domains.keys() <= proteins.keys():
        raise ValueError("External Pfam identity mismatch")
    links = interpro_crosswalk(ROOT / "data/phase3_multispecies")
    for key, item in proteins.items():
        index[key] = dict(
            version=meta["pfam_version"],
            receipt=meta["status_sha256"],
            hits=domain_evidence(domains.get(key, ()), item["length"], links),
        )
    write_json(dest, index)
    print(len(index), len(domains), "external Pfam scan verified", flush=True)


if __name__ == "__main__":
    scan(OUT)
