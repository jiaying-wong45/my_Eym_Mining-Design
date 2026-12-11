"""Index completed Table 2 EnzymeCAGE scores by directed reaction and exact sequence."""

import argparse
import json
from math import isclose
from pathlib import Path
import sqlite3
from tempfile import NamedTemporaryFile

from ablate_retrieval_channels import RUNS, cage_evidence
from enzyme_miner.mining_structure_review import CACHE, CACHE_SCHEMA, directed_reaction
from sync_cpu_results import DATASETS
from table2_files import read


def build(output):
    models = RUNS.parent / "models"
    weights, = [row["sha256"] for row in read(models / "verified_checkpoints.json")
                if row["file"] == "EnzymeCAGE/checkpoints/pretrain/seed_42/epoch_19.pth"]
    manifest = {"schema": CACHE_SCHEMA, "weights_sha256": weights, "datasets": {}}
    output.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=output.parent, suffix=".tmp", delete=False) as handle:
        pending = Path(handle.name)
    try:
        db = sqlite3.connect(pending)
        try:
            db.executescript(f"""
                PRAGMA user_version = {CACHE_SCHEMA};
                CREATE TABLE scores (
                    reaction TEXT NOT NULL, sequence_id TEXT NOT NULL,
                    score REAL CHECK (score BETWEEN 0 AND 1),
                    PRIMARY KEY (reaction, sequence_id)
                ) WITHOUT ROWID;
                CREATE TABLE provenance (manifest TEXT NOT NULL);
            """)
            insert = """
                INSERT INTO scores VALUES (?, ?, ?)
                ON CONFLICT(reaction, sequence_id) DO UPDATE SET score =
                    CASE WHEN scores.score IS NULL OR abs(scores.score - excluded.score) > 0.000001
                         THEN NULL ELSE scores.score END
            """
            for dataset in DATASETS:
                receipt = read(RUNS / "gpu_formal" / "R5" / dataset / "summary.json")
                inputs, by_reaction = cage_evidence(dataset)
                pairs = 0
                for (_, smiles), queries in by_reaction.items():
                    reaction = directed_reaction(smiles)
                    if not reaction:
                        continue
                    for _, scores, _ in queries:
                        db.executemany(insert, ((reaction, key, value) for key, value in scores.items()))
                        pairs += len(scores)
                manifest["datasets"][dataset] = {**inputs, "indexed_input_pairs": pairs,
                                                 "completed_model_pairs": receipt["scored_pairs"]}
                print(dataset, pairs, flush=True)
            manifest["conflicting_pairs_excluded"] = db.execute("DELETE FROM scores WHERE score IS NULL").rowcount
            manifest["unique_pairs"], manifest["reactions"] = db.execute(
                "SELECT count(*), count(DISTINCT reaction) FROM scores").fetchone()
            if not manifest["unique_pairs"]:
                raise ValueError("No structure scores passed indexing")
            db.execute("INSERT INTO provenance VALUES (?)", (json.dumps(manifest, sort_keys=True),))
            db.commit()
            if db.execute("PRAGMA quick_check").fetchone() != ("ok",):
                raise ValueError("EnzymeCAGE cache integrity check failed")
        finally:
            db.close()
        pending.replace(output)
    finally:
        pending.unlink(missing_ok=True)
    return manifest


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=CACHE)
    args = parser.parse_args()
    manifest = build(args.output)
    print(f"{manifest['unique_pairs']} unique structure scores across {manifest['reactions']} reactions; "
          f"{manifest['conflicting_pairs_excluded']} conflicting pairs excluded")
