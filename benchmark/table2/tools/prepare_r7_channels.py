"""Export the CPU annotation and reaction-similarity scores on frozen EzHit pools."""

from concurrent.futures import ProcessPoolExecutor
import gzip
import json

from rdkit import RDLogger

from enzyme_miner.sources import digest
from run_snapshot_baselines import ROOT, history, scores_for


DATASETS = ("D01", "D02", "D04", "A00", "A01", "A02", "A03")
BASE = ROOT / "runs/gpu_preparation"
REFERENCE = None


def read(path):
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        return json.load(handle)


def export(dataset):
    frozen = BASE / "R4" / dataset
    paths = [frozen / name for name in ("proteins.json.gz", "pools.json.gz", "queries.json.gz")]
    protein, pools, queries = (read(path) for path in paths)
    keys = [row[0] for row in protein]
    index_by_key = {key: i for i, key in enumerate(keys)}
    keyed_pools = [{keys[i] for i in pool} for pool in pools]
    output = BASE / "R7" / dataset
    output.mkdir(parents=True, exist_ok=True)
    summary = {"dataset": dataset, "queries": len(queries), "frozen_input_sha256": {p.name: digest(p) for p in paths}}
    result = output / "r0_r1_scores.jsonl.gz"
    stage = result.with_name(result.name + ".tmp")
    counts = {"R0": 0, "R1": 0, "R1_unscorable": 0}
    with gzip.open(stage, "wt", encoding="utf-8", compresslevel=3) as stream:
        for i, row in enumerate(queries):
            scored = {"query_index": i}
            for method in ("R0", "R1"):
                values = scores_for(method, row["reaction"], keyed_pools[row["pool"]], REFERENCE)
                if values is None:
                    scored[method] = None
                    counts["R1_unscorable"] += 1
                    continue
                scored[method] = {index_by_key[key]: score for key, score in values.items()}
                counts[method] += len(values)
            stream.write(json.dumps(scored, separators=(",", ":")) + "\n")
    stage.replace(result)
    summary.update(counts=counts, score_sha256=digest(result))
    (output / "r0_r1_receipt.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(dataset, summary["queries"], counts, flush=True)


def main():
    global REFERENCE
    RDLogger.DisableLog("rdApp.*")
    REFERENCE = history()
    with ProcessPoolExecutor(max_workers=4) as workers:
        jobs = [workers.submit(export, dataset) for dataset in DATASETS]
        for job in jobs:
            job.result()


if __name__ == "__main__":
    main()
