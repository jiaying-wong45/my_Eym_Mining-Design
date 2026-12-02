"""Build the manuscript tables from checksum-matched historical replays."""

import argparse
import csv
import json
from pathlib import Path
from statistics import mean

from .screening import read_panel, without_ezhit_exposure, without_property_homologs
from .screening_comparison import EZHIT_EXPOSURE_MODES, PROTOCOL
from .screening_panels import PANELS
from .sources import ROOT, digest, write_json


RESULTS = ROOT / "results" / "ismb2027_screening"
TARGET = ROOT / "output" / "ismb2027_manuscript"
REPLAYS = {
    "gao2014": "gao2014_matched_ezhit.json",
    "esterase2018": "esterase2018_matched_local_pu.json",
    "huang2015": "huang2015_matched_local_pu.json",
}
STUDY_LABELS = {"gao2014": "Gao 2014 (pilot)", "esterase2018": "Martinez 2018", "huang2015": "Huang 2015"}
METHOD_LABELS = {"specificity": "Specificity", "kcat_only": "$k_{\\mathrm{cat}}$ only",
                 "property_fusion": "Property fusion", "fixed_fusion": "Full fixed fusion",
                 "fixed_budget": "Fixed budget", "adaptive": "Adaptive"}


def summarize(path, audit, audit_path):
    report = json.loads(path.read_text(encoding="utf-8"))
    study = report["panel"]
    k, budget = report["top_k"], report["budget"]
    roster = audit["panels"][study]
    if report["panel_sha256"] != digest(PANELS[study]) or roster["sha256"] != report["panel_sha256"]:
        raise ValueError(f"Stale assay or audit checksum for {study}")
    if report["protocol"] != PROTOCOL:
        raise ValueError(f"Unexpected comparison protocol for {study}")
    frozen_panel, proteins = read_panel(study)
    if sensitivity := report["property_homology_sensitivity"]:
        mode = sensitivity["mode"]
        if (mode not in {"exact_or_homology", "local_models_homology_and_exact_reactions", *EZHIT_EXPOSURE_MODES}
                or sensitivity["audit_sha256"] != digest(audit_path)):
            raise ValueError(f"Sensitivity result does not match the selected audit for {study}")
        if mode in EZHIT_EXPOSURE_MODES:
            frozen_panel, proteins, excluded = without_ezhit_exposure(frozen_panel, proteins, study, audit_path,
                                                                     extended=EZHIT_EXPOSURE_MODES[mode])
        else:
            frozen_panel, proteins, excluded = without_property_homologs(
                frozen_panel, proteins, study, audit_path, include_local_pu=mode == "local_models_homology_and_exact_reactions"
            )
        if excluded != sensitivity["excluded"]:
            raise ValueError(f"Sensitivity exclusions disagree with the training audit for {study}")
    assay_by_id = {query["id"]: query for query in frozen_panel["queries"]}
    if list(assay_by_id) != report["query_order"] or len(proteins) != report["n_candidates"]:
        raise ValueError(f"Replay does not cover the frozen roster for {study}")
    methods = PROTOCOL["methods"]
    comparison = []
    queries = report["by_query"]
    for method in methods:
        results = [queries[qid][method] for qid in report["query_order"]]
        for (query_id, assay), row in zip(assay_by_id.items(), results, strict=True):
            if row["status"] != "scored" or len(set(row["top_accessions"])) != k:
                raise ValueError(f"Incomplete ranking in {study}/{method}/{query_id}")
            active = sum(assay["observations"][key] == "detected" for key in row["top_accessions"])
            readouts = assay.get("assay_readout", {})
            top = set(row["top_accessions"])
            if active != row["top_k_detected"] or (
                top <= readouts.keys() and mean(readouts[key] for key in top) != row["top_k_measured_mean"]
            ):
                raise ValueError(f"Top-K observations disagree with the assay in {study}/{method}/{query_id}")
        allocated = sum(row["cost"]["allocated_candidate_metric_calls"] for row in results)
        physical = sum(row["cost"]["requested_candidate_metric_calls"] for row in results)
        hits = mean(row["top_k_detected"] for row in results)
        if method in {"fixed_budget", "adaptive"} and allocated != 3 * budget * len(results):
            raise ValueError(f"Unmatched inference budget for {study}/{method}")
        summary = report["macro"][method]
        if (summary["auxiliary_cost"]["requested_candidate_metric_calls"] != physical
                or summary["endpoints"]["top_k_detected"]["mean"] != hits):
            raise ValueError(f"Inconsistent aggregate result for {study}/{method}")
        comparison.append({"panel": study, "method": method, "top_k": k, "queries": len(results),
                           "candidates": report["n_candidates"], "mean_detected": hits,
                           "mean_recall": summary["endpoints"]["top_k_recall"]["mean"],
                           "auroc": summary["endpoints"]["AUROC"]["mean"],
                           "average_precision": summary["endpoints"]["AUPRC_AP"]["mean"],
                           "allocated_calls": allocated, "physical_calls": physical})
    paired = []
    for query_id in report["query_order"]:
        adj, fixed = (queries[query_id][name] for name in ("adaptive", "fixed_budget"))
        row = {"panel": study, "query": query_id, "adaptive_detected": adj["top_k_detected"],
               "fixed_detected": fixed["top_k_detected"],
               "adaptive_measured_mean": adj.get("top_k_measured_mean"),
               "fixed_measured_mean": fixed.get("top_k_measured_mean"),
               "assay_readout_unit": report["readout_units_by_query"][query_id]}
        paired.append(row)
    return report, comparison, paired


def write_tsv(path, records):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(records[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def latex_body(reports, records):
    panels = [STUDY_LABELS[study] for study in REPLAYS]
    roster_rows, outcome_rows = [], []
    for label, report in zip(panels, reports, strict=True):
        counts = report["assay_counts"]
        roster_rows.append(f"{label} & {report['n_candidates']} & {len(report['families'])} & "
                           f"{len(report['by_query'])} & {counts['detected']} & {counts['not_detected']} \\\\")
    for method in PROTOCOL["methods"]:
        values = [f"{row['mean_detected']:.1f} / {row['physical_calls']}"
                  for row in records if row["method"] == method]
        outcome_rows.append(" & ".join([METHOD_LABELS[method], *values]) + r" \\")
    return "\n".join([
        r"\begin{table*}[t]", r"\caption{Frozen historical assay rosters. The Huang groups are SFLD subgroups "
        r"of a single superfamily. A non-detection is defined by the assay.\label{tab:roster}}",
        r"\begin{tabular}{lrrrrr}", r"\hline", r"Study & Sequences & Named groups & Queries & Detections & Non-detections \\",
        r"\hline", *roster_rows, r"\hline", r"\end{tabular}", r"\end{table*}", "",
        r"\begin{table*}[t]", r"\caption{Mean detected candidates per query / total auxiliary candidate--metric requests after caching. "
        r"The pilot used $K=2$ and the two external studies used $K=5$. Specificity inference was shared within each study.\label{tab:results}}",
        r"\begin{tabular}{lrrr}", r"\hline", "Method & " + " & ".join(panels) + r" \\",
        r"\hline", *outcome_rows, r"\hline", r"\end{tabular}", r"\end{table*}", "",
    ])


def ezhit_latex_table(external, sensitivity):
    if not external:
        return ""
    methods = ("specificity", "fixed_budget", "adaptive")
    labels = {"ezhit_exact_and_property_homology": "Exact exposure filter",
              "ezhit_neighbors_and_reaction_equivalence": "Extended exposure filter"}
    groups = [("Full measured roster", external)]
    for mode in EZHIT_EXPOSURE_MODES:
        rows = [row for row in sensitivity if row["analysis"] == mode and row["panel"] == external[0]["panel"]]
        if rows:
            groups.append((labels[mode], rows))
    lines = []
    for label, rows in groups:
        selected = {row["method"]: row for row in rows}
        sample = selected["specificity"]
        cells = [label, str(sample["candidates"]), str(sample["queries"])]
        for method in methods:
            row = selected[method]
            detections = round(row["mean_detected"] * row["queries"])
            selections = row["top_k"] * row["queries"]
            cells.append(f"{detections}/{selections} ({row['physical_calls']})")
        lines.append(" & ".join(cells) + r" \\")
    return "\n".join([r"\begin{table*}[t]",
                      r"\caption{Published EzHit esterase comparison. Cells report detected candidates per total selections "
                      r"and auxiliary calls after cache lookup in parentheses.\label{tab:ezhit}}",
                      r"\begin{tabular}{lrrrrr}", r"\hline",
                      r"Roster & Enzymes & Reactions & EzHit alone & Fixed budget & Adaptive \\",
                      r"\hline", *lines, r"\hline", r"\end{tabular}", r"\end{table*}", ""])


def build(results, out, audit_path, sensitivity_paths=(), external_path=None):
    audit = json.loads(audit_path.read_text(encoding="utf-8"))
    reports, comparison, paired = [], [], []
    input_hashes = {audit_path.name: digest(audit_path)}
    for name in REPLAYS.values():
        path = results / name
        report, rows, comparisons = summarize(path, audit, audit_path)
        if report["property_homology_sensitivity"]:
            raise ValueError(f"Unfiltered results required for the main manuscript table: {name}")
        reports.append(report)
        comparison.extend(rows)
        paired.extend(comparisons)
        input_hashes[name] = digest(path)

    sensitivity_rows = []
    for path in sensitivity_paths:
        report, rows, _ = summarize(path, audit, audit_path)
        scope = report["property_homology_sensitivity"]
        if not scope:
            raise ValueError(f"Unfiltered result supplied as a sensitivity analysis: {path.name}")
        sensitivity_rows.extend({"analysis": scope["mode"], **row} for row in rows)
        input_hashes[path.name] = digest(path)

    external_rows, external_pairs, external_provenance = [], [], None
    if external_path:
        report, external_rows, external_pairs = summarize(external_path, audit, audit_path)
        if (report["study_role"] != "external_replay" or report["property_homology_sensitivity"]
                or report["specificity"]["model"] != "EzHit general ensemble"):
            raise ValueError("The external-model table requires a full external assay roster scored with EzHit")
        input_hashes[external_path.name] = digest(external_path)
        external_provenance = {"panel": report["panel"], "panel_sha256": report["panel_sha256"],
                               "specificity": report["specificity"]}

    out.mkdir(parents=True, exist_ok=True)
    write_tsv(out / "main_results.tsv", comparison)
    write_tsv(out / "paired_queries.tsv", paired)
    (out / "comparison_tables.tex").write_text(latex_body(reports, comparison) + ezhit_latex_table(external_rows, sensitivity_rows),
                                               encoding="utf-8", newline="\n")
    outputs = ["main_results.tsv", "paired_queries.tsv", "comparison_tables.tex"]
    if sensitivity_rows:
        write_tsv(out / "sensitivity_results.tsv", sensitivity_rows)
        outputs.append("sensitivity_results.tsv")
    if external_rows:
        write_tsv(out / "external_ezhit_results.tsv", external_rows)
        write_tsv(out / "external_ezhit_paired.tsv", external_pairs)
        outputs.extend(("external_ezhit_results.tsv", "external_ezhit_paired.tsv"))
    write_json(out / "replay_manifest.json", {
        "inputs_sha256": input_hashes,
        "frozen_protocol": PROTOCOL,
        "panels": {r["panel"]: {"sha256": r["panel_sha256"], "source": r["source"]["doi"],
                               "specificity": {k: v for k, v in r["specificity"].items() if k != "wall_seconds"}}
                   for r in reports},
        "cross_study_sequence_clusters": len(audit["mmseqs"]["cross_panel_clusters"]),
        "cross_study_exact_reactions": audit["exact_reaction_overlap"],
        "external_ezhit": external_provenance,
        "upstream_ezhit_audit": audit["ezhit_upstream"],
        "upstream_ezhit_scope": audit.get("ezhit_scope_extension"),
        "property_checkpoints": {metric: sorted({checksum for report in reports
                                                 for query in report["by_query"].values()
                                                 for row in query.values()
                                                 if (checksum := row["cost"]["models"].get(metric))})
                                 for metric in ("kcat", "tm", "solubility")},
        "outputs_sha256": {name: digest(out / name) for name in outputs},
    })


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=RESULTS)
    parser.add_argument("--audit", type=Path, default=RESULTS / "submission_split_audit.json")
    parser.add_argument("--out", type=Path, default=TARGET)
    parser.add_argument("--sensitivity", action="append", type=Path, default=[])
    parser.add_argument("--external-ezhit", type=Path, help="Full matched-budget replay from a separate external assay")
    args = parser.parse_args()
    try:
        build(args.results, args.out, args.audit, args.sensitivity, args.external_ezhit)
    except (OSError, ValueError, KeyError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
