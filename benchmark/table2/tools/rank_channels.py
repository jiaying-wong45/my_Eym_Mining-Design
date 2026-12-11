"""Rank the four R7 channel groups using frozen per-channel scores."""

import argparse
from collections import defaultdict
import hashlib
from itertools import groupby
import json
from math import isfinite
from pathlib import Path


CHANNELS = ("R0", "R1", "R2", "R3", "R4")
GROUPS = (("R0",), ("R1",), ("R2", "R3"), ("R4",))


def channel_results(report):
    scores = {channel: {} for channel in CHANNELS}

    def add(channel, candidate, values):
        values = list(values)
        if values:
            key = candidate.get("sequence_id") or hashlib.sha256(candidate["sequence"].encode()).hexdigest()
            scores[channel][key] = max(values + [scores[channel].get(key, -float("inf"))])

    channels = report["channels"]
    for name in ("annotation", "reaction_similarity", "homology", "ezhit"):
        if channels[name].get("complete") is False:
            raise ValueError(f"Channel is incomplete: {name}")
    for row in channels["annotation"]["candidates"]:
        matches = {match for evidence in row.get("retrieval_evidence", ()) for match in evidence.get("match_types", ())}
        if row.get("exact_reaction_annotation") or "exact_reaction_annotation" in matches:
            add("R0", row, [2.0])
        elif "full_ec_annotation" in matches or "protein_index_ec_match" in matches:
            add("R0", row, [1.0])
    for row in channels["reaction_similarity"]["candidates"]:
        add("R1", row, (e["drfp_tanimoto"] for e in row.get("evidence", ()) if "drfp_tanimoto" in e))
    for row in channels["homology"]["candidates"]:
        for method, label in (("R2", "MMseqs2"), ("R3", "Pfam/HMMER")):
            add(method, row, (e["bitscore"] for e in row.get("evidence", ()) if e.get("type") == label))
    for row in channels["ezhit"]["candidates"]:
        add("R4", row, [row["evidence"]["probability"]])
    return scores


def ranks(scores):
    if any(not isfinite(score) for score in scores.values()):
        raise ValueError("Channel scores must be finite numbers")
    ordered = sorted(scores.items(), key=lambda entry: (-entry[1], entry[0]))
    position = 1
    result = {}
    for _, tied in groupby(ordered, key=lambda entry: entry[1]):
        group = list(tied)
        result.update((candidate, position) for candidate, _ in group)
        position += len(group)
    return result


def rank_candidates(scores_by_channel, offset=60):
    if set(scores_by_channel) != set(CHANNELS) or offset < 0:
        raise ValueError("Supply exactly R0 through R4 and a nonnegative offset")
    evidence = defaultdict(dict)
    for channel in CHANNELS:
        for candidate, rank in ranks(scores_by_channel[channel]).items():
            evidence[candidate][channel] = rank

    def fused_score(candidate_ranks):
        return sum(max((1 / (offset + candidate_ranks[c]) for c in group if c in candidate_ranks),
                       default=0.0) for group in GROUPS)

    fused = {candidate: fused_score(candidate_ranks) for candidate, candidate_ranks in evidence.items()}
    return [{"sequence_sha256": candidate, "score": fused[candidate], "rank": rank,
             "channel_ranks": evidence[candidate]}
            for candidate, rank in ranks(fused).items()]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="Multi-channel result or method scores indexed by sequence SHA-256")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    record = json.loads(args.input.read_text(encoding="utf-8"))
    scores_by_channel = channel_results(record) if "channels" in record else record
    ranked = rank_candidates(scores_by_channel)
    output = args.output.with_suffix(args.output.suffix + ".tmp")
    output.write_text(json.dumps(ranked, indent=2) + "\n", encoding="utf-8")
    output.replace(args.output)


if __name__ == "__main__":
    main()
