"""Evaluate when local EnzymeCAGE scores can inform the agent's shortlist."""

from contextlib import closing
import os
from pathlib import Path
import sqlite3

from .chemistry import canonical_molecule
from .mining_ranking import ranked_groups
from .sources import ROOT


CACHE = ROOT / "data" / "agent_multichannel" / "enzymecage.sqlite"
CACHE_SCHEMA = 1


def directed_reaction(smiles):
    if not smiles or len(parts := smiles.split(">")) != 3:
        return None
    left, right = canonical_molecule(parts[0]), canonical_molecule(parts[2])
    return f"{left[0]}>>{right[0]}" if left and right and left[0] != right[0] else None


def review_structure(smiles, ranking):
    """Choose whether scores justify a separate shortlist comparison and report its scope."""
    pool = {row["sequence_id"]: row for row in ranking["ranking"]}
    report = {"method": "R5 EnzymeCAGE", "action": "skip", "reason": "empty_r7_pool",
              "pool": "protected_r7", "candidate_count": len(pool), "scored_count": 0,
              "score_source": None, "ranking": [], "first_choices": {}}
    if not pool:
        return report
    reaction = directed_reaction(smiles)
    if not reaction:
        return {**report, "reason": "missing_directed_reaction"}
    cache = Path(os.environ.get("ENZYME_MINER_CAGE_CACHE") or CACHE)
    if not cache.is_file():
        return {**report, "reason": "cache_unavailable"}
    try:
        with closing(sqlite3.connect(cache.resolve().as_uri() + "?mode=ro", uri=True)) as db:
            version = db.execute("PRAGMA user_version").fetchone()[0]
            if version != CACHE_SCHEMA:
                return {**report, "reason": "incompatible_cache"}
            slots = ",".join("?" for _ in pool)
            scores = {key: value for key, value in db.execute(
                f"SELECT sequence_id, score FROM scores WHERE reaction = ? AND sequence_id IN ({slots})",
                (reaction, *pool))}
    except (OSError, sqlite3.Error):
        return {**report, "reason": "cache_unavailable"}
    if not scores:
        return {**report, "reason": "no_exact_structure_scores"}

    rows = [{"sequence_id": key, "accession": pool[key]["accession"], "structure_rank": first,
             "structure_score": scores[key], "r7_rank": pool[key]["rank"]}
            for first, _, group in ranked_groups(scores) for key in group]
    report.update(scored_count=len(rows), ranking=rows, score_source="registered_table2_scores")
    if len(rows) < len(pool):
        return {**report, "action": "review", "reason": "partial_structure_coverage"}
    if ranking["status"] != "complete":
        return {**report, "action": "review", "reason": "incomplete_r7"}

    best_r7 = min(row["rank"] for row in pool.values())
    first_r7 = sorted(key for key, row in pool.items() if row["rank"] == best_r7)
    first_structure = [row["sequence_id"] for row in rows if row["structure_rank"] == 1]
    report["first_choices"] = {
        "r7": [pool[key]["accession"] for key in first_r7],
        "enzymecage": [pool[key]["accession"] for key in first_structure],
    }
    if first_r7 == first_structure and len(first_r7) == 1:
        return {**report, "action": "corroborate", "reason": "top_candidate_agreement"}
    reason = "top_rank_tie" if max(len(first_r7), len(first_structure)) > 1 else "top_candidate_disagreement"
    return {**report, "action": "compare", "reason": reason}
