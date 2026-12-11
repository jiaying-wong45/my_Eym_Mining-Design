"""Run the R0 EC annotation branch when an assay identifies a reaction class."""

import argparse
from collections import Counter

from rdkit import RDLogger

from run_assay_reaction_extensions import BKACE
from run_cpu_extensions import b02_data, held_out, summarize
from run_mmseqs_panels import rank_metrics
from run_pfam_panels import fixed_tasks
from run_catnip_panel import build_task as catnip_task
from run_snapshot_baselines import history


HALOGENASES = frozenset({"1.14.19.9", "1.14.19.58", "1.14.19.59", "1.14.19.60"})
CLASS_RULES = {
    "A05": (HALOGENASES, None, "flavin-dependent aromatic halogenase"),
    "A06": (HALOGENASES, None, "flavin-dependent aromatic halogenase"),
    "A08": (BKACE, None, "beta-keto acid cleavage"),
    "A09": (None, "2.4.1.", "hexosyltransferase"),
    "A10": (None, "2.4.1.", "hexosyltransferase"),
    "A11": (HALOGENASES, None, "flavin-dependent halogenase"),
    "A12": (None, "1.14.11.", "2-oxoglutarate-dependent oxygenase"),
    "B02": (HALOGENASES, None, "flavin-dependent aromatic halogenase"),
}


def score(dataset, queries, by_ec):
    choices, prefix, label = CLASS_RULES[dataset]
    matched_classes = sorted(ec for ec in by_ec if ec in choices) if choices else sorted(ec for ec in by_ec if ec.startswith(prefix))
    hits = set().union(*(by_ec[ec] for ec in matched_classes))
    rows = []
    annotation_counts = Counter()
    for split, query, _, pool, known in queries:
        selected = {key: 1.0 for key in pool & hits}
        rows.append({"split": split, "query": query, **rank_metrics(selected, known, len(pool))})
        annotation_counts["hits"] += len(selected)
        annotation_counts["positives"] += len(known & selected.keys())
    protocol = f"R0 EC branch only; {label}; 2023-07 frozen Rhea/UniProt EC mappings; same labeled pool as R2/R3"
    summarize(dataset, "R0", protocol, rows)
    print(dataset, len(rows), len(matched_classes), dict(annotation_counts), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("datasets", nargs="*")
    args = parser.parse_args()
    requested = set(args.datasets or CLASS_RULES)
    if requested - CLASS_RULES.keys():
        parser.error("No curated EC class for one of the requested panels")
    RDLogger.DisableLog("rdApp.*")
    _, _, _, by_ec, _ = history()
    for dataset, _, _, queries, _ in fixed_tasks():
        if dataset in requested:
            score(dataset, queries, by_ec)
    if "A12" in requested:
        _, _, _, queries, _ = catnip_task()
        score("A12", queries, by_ec)
    if "B02" in requested:
        _, _, _, queries, _ = held_out("B02", *b02_data(), "measured conversion >=8% with soluble constructs")
        score("B02", queries, by_ec)


if __name__ == "__main__":
    main()
