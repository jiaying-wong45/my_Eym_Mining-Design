"""Rebuild the publication supplement from checked screening and audit artifacts."""

import argparse
import json
import math
from collections import Counter
from pathlib import Path
from statistics import mean
from zipfile import ZipFile

from .screening_policy import METRICS, rank_candidates, sequence_property_scorer
from .screening_table_replay import METHODS, candidate_metrics, observe, write_tsv


COMPARISONS = (
    ("gao2014", "gao2014", "gao2014_cold_ezhit"),
    ("esterase2018", "esterase2018_ezhit", "esterase2018_cold_ezhit"),
    ("huang2015", "huang2015", "huang2015_cold_local_pu"),
    ("esterase2018_no_known_exposure", "esterase2018_ezhit_scope", "esterase2018_scope_cold_ezhit"),
)
WARM_REPORTS = {
    "gao2014": "gao2014_matched_ezhit",
    "esterase2018": "esterase2018_matched_ezhit",
    "huang2015": "huang2015_matched_local_pu",
    "esterase2018_no_known_exposure": "esterase2018_matched_ezhit_scope",
}


def read(path):
    return json.loads(path.read_bytes())


def freeze(work, out):
    """Verify source panels and evaluate the frozen database results."""
    from .screening import read_panel
    from .screening_audit import reaction_key
    from .screening_panels import PANELS, WORKBOOK, build_esterase_panel, build_sugar_phosphate_panel
    from .screening_retrieval import ROUTES, audit, rank_catalogue_pool
    from .screening_policy import sequence_key
    from .sources import digest, write_json

    snapshot = work / "uniprot_retrieval_snapshot.json"
    retrieval = audit(snapshot, 5)
    previous = read(work / "retrieval_expansion_audit.json")
    if previous["snapshot_sha256"] != retrieval["snapshot_sha256"]:
        raise ValueError("The UniSave archive audit describes another snapshot")
    retrieval["unisave"] = previous["unisave"]
    for name, route in retrieval["cases"].items():
        route["last_channel"] = ROUTES[name][-1][0]
    retrieval["property_top_k"] = {case: rank_catalogue_pool(snapshot, 5, case) for case in ROUTES}
    write_json(out / "closure_retrieval_audit.json", retrieval)
    exposure_path = work / "submission_ezhit_scope_audit.json"
    exposure = read(exposure_path)
    if any(exposure["panels"][name]["sha256"] != digest(path) for name, path in PANELS.items()):
        raise ValueError("The exposure audit describes another source panel")
    if exposure["exact_sequence_overlap_count"] or exposure["exact_reaction_overlap"] or exposure["mmseqs"]["cross_panel_clusters"]:
        raise ValueError("The frozen study split has cross-study overlaps")
    panels = {}
    for name, builder, method in (
        ("gao2014", None, "Frozen transcription with verified UniProt sequence snapshots"),
        ("esterase2018", lambda: build_esterase_panel(WORKBOOK), "Rebuilt and matched Supplementary Tables S1 and S3"),
        ("huang2015", lambda: build_sugar_phosphate_panel(WORKBOOK.parent), "Rebuilt and matched Datasets S1 and S2"),
    ):
        if builder is not None and builder() != read(PANELS[name]):
            raise ValueError(f"Historical source rebuild differs for {name}")
        panel, proteins = read_panel(name)
        families = {sequence_key(row): row["family"] for row in proteins.values()}
        panels[name] = {
            "derived_from_sha256": digest(PANELS[name]), "source": panel["source"], "verification": method,
            "family_by_sequence_sha256": dict(sorted(families.items())), "observations": [
                {"query": q["id"], "assay": q["assay"], "temperature_c_model_input": q["temperature_c"], "ph": q["ph"],
                 "label_counts": dict(Counter(q["observations"].values())), "readout_unit": q.get("assay_readout_unit"),
                 "n_numeric_readouts": len(q.get("assay_readout", {})), "n_kcat_measurements": len(q.get("kcat_s_inv", {})),
                 "normalized_reaction_checks_enabled": reaction_key(q["reaction_smiles"]) is not None}
                for q in panel["queries"]],
        }
    development = set(panels["gao2014"]["family_by_sequence_sha256"].values())
    for name in ("esterase2018", "huang2015"):
        groups = set(panels[name]["family_by_sequence_sha256"].values())
        panels[name]["development_family_name_overlap"] = sorted(groups & development)
        panels[name]["development_family_overlap_scope"] = "Source-defined groups; Huang groups are within one superfamily."
    write_json(out / "closure_panel_audit.json", {
        "exposure_audit_sha256": digest(exposure_path), "exact_sequence_overlap_count": 0, "exact_reaction_overlap": [],
        "cross_panel_mmseqs_clusters": [], "panels": panels})


def replay_query(query, proteins, k, budget, scorers):
    outcomes = {key: query["candidates"][key] for key in proteins}
    inputs = {"properties": {key: row["properties"] for key, row in outcomes.items()}}
    specificity = {key: row["specificity"] for key, row in outcomes.items()}
    for method, scorer in scorers.items():
        policy = "fixed_fusion" if method.startswith("fusion_without_") else method
        result = rank_candidates(policy, inputs, proteins, specificity, k, budget, scorer=scorer)
        if result["status"] != "scored":
            raise ValueError(f"Incomplete ranking: {query['id']}/{method}")
        yield method, result, outcomes


def ablation_scorer(omitted):
    def score(inputs, proteins, selected, metrics):
        used = tuple(metric for metric in metrics if metric != omitted)
        return candidate_metrics(inputs, proteins, selected, used)
    return sequence_property_scorer(score)


def matched_tables(work, archive_path):
    tables = {"comparison": [], "paired": [], "ablation": [], "family": [], "whole_family": [], "specificity_cost": []}
    panels = read(work / "closure_panel_audit.json")["panels"]
    with ZipFile(archive_path) as archive:
        for context, evidence_name, report_name in COMPARISONS:
            study = json.loads(archive.read(f"reviewer/{evidence_name}.json"))
            report = read(work / f"{report_name}.json")
            warm = read(work / f"{WARM_REPORTS[context]}.json")
            panel = panels[study["panel"]]
            families = panel["family_by_sequence_sha256"]
            if report["panel_sha256"] != study["panel_sha256"] or panel["derived_from_sha256"] != study["panel_sha256"]:
                raise ValueError(f"Panel provenance mismatch: {context}")
            k, budget = study["k"], study["budget"]
            if report["top_k"] != k or report["budget"] != budget or list(report["by_query"]) != [q["id"] for q in study["queries"]]:
                raise ValueError(f"Report protocol mismatch: {context}")
            proteins = {key: {"sequence_sha256": key, "family": families[key], "source_accession": key}
                        for key in study["queries"][0]["candidates"]}
            specificity = report["specificity"]
            tables["specificity_cost"].append({"panel": context, "engine": study["engine"],
                "assay_pairs_used": len(proteins) * len(study["queries"]),
                "producer_pairs": specificity["candidate_pairs"], "producer_seconds": specificity["wall_seconds"],
                "reused_primary_scores": "reused_scores_from_sha256" in specificity,
                "ensemble_members": 5 if study["engine"] == "ezhit" else 2})
            scorers = dict.fromkeys(METHODS, candidate_metrics)
            for query in study["queries"]:
                runs = report["by_query"][query["id"]]
                warm_runs = warm["by_query"][query["id"]]
                for method, result, outcomes in replay_query(query, proteins, k, budget, scorers):
                    stats = observe(result, outcomes)
                    live = runs[method]
                    if (stats["detected"] != live["top_k_detected"]
                            or stats["physical_calls"] != live["cost"]["requested_candidate_metric_calls"]
                            or len(proteins) != live["metrics"]["phenotyped"]):
                        raise ValueError(f"Live and replay disagree: {context}/{query['id']}/{method}")
                    available = sum(live["cost"]["available"].values())
                    if available != stats["physical_calls"]:
                        raise ValueError(f"Missing predictions: {context}/{query['id']}/{method}")
                    if live["top_accessions"] != warm_runs[method]["top_accessions"]:
                        raise ValueError(f"Cache reuse changed the ranking: {context}/{query['id']}/{method}")
                    for key, reference in (("auroc", "AUROC"), ("average_precision", "AUPRC_AP")):
                        recorded = live["metrics"][reference]
                        if not (stats[key] == recorded or (stats[key] is not None and recorded is not None
                                                          and math.isclose(stats[key], recorded, abs_tol=1e-12))):
                            raise ValueError(f"{key} differs: {context}/{query['id']}/{method}")
                    tables["comparison"].append({"panel": context, "engine": study["engine"], "query": query["id"],
                        "method": method, "k": k, "n_candidates": len(proteins), "assay_positives": sum(x["detected"] for x in outcomes.values()),
                        **stats, "precision": stats["detected"] / k, "assay_unit": query["assay_unit"],
                        "needs_specificity": method not in {"kcat_only", "property_fusion"},
                        "warm_cache_calls": warm_runs[method]["cost"]["requested_candidate_metric_calls"],
                        "successful_auxiliary_predictions": available,
                        "auxiliary_estimator_batches": len(live["cost"]["models"]),
                        "auxiliary_inference_seconds": live["cost"]["wall_seconds"]})
                    by_family = Counter(families[key] for key, row in outcomes.items() if row["detected"])
                    recovered = Counter(row["family"] for row in result["top_k"] if outcomes[row["accession"]]["detected"])
                    for family, available in sorted(by_family.items()):
                        tables["family"].append({"panel": context, "query": query["id"], "method": method,
                            "family_or_subgroup": family, "positive": available, "in_top_k": recovered[family],
                            "recall_at_k": recovered[family] / available})
                fixed, adaptive = (runs[method] for method in ("fixed_budget", "adaptive"))
                delta = report["paired_query_differences"][query["id"]]
                tables["paired"].append({"panel": context, "query": query["id"], "k": k, "engine": study["engine"],
                    "fixed_detected": fixed["top_k_detected"], "adaptive_detected": adaptive["top_k_detected"],
                    "delta_detected": delta["top_k_detected"], "delta_mean_assay_readout": delta.get("top_k_measured_mean"),
                    "assay_unit": query["assay_unit"], "fixed_calls": fixed["cost"]["requested_candidate_metric_calls"],
                    "adaptive_calls": adaptive["cost"]["requested_candidate_metric_calls"]})
            ablations = {name: sequence_property_scorer(candidate_metrics) for name in ("specificity", "fixed_fusion")}
            ablations.update({f"fusion_without_{metric}": ablation_scorer(metric) for metric in METRICS})
            for query in study["queries"]:
                for method, result, outcomes in replay_query(query, proteins, k, budget, ablations):
                    tables["ablation"].append({"panel": context, "query": query["id"], "method": method,
                                               "assay_unit": query["assay_unit"], **observe(result, outcomes)})
            if context == "esterase2018_no_known_exposure":
                blocked = {family for key, family in families.items() if key not in proteins}
                clean = {key: row for key, row in proteins.items() if row["family"] not in blocked}
                for query in study["queries"]:
                    for group in sorted({row["family"] for row in clean.values()}):
                        subset = {key: row for key, row in clean.items() if row["family"] == group}
                        if len(subset) < k:
                            continue
                        for method, result, outcomes in replay_query(query, subset, k, min(budget, len(subset)), scorers):
                            tables["whole_family"].append({"panel": context, "query": query["id"],
                                "family": group, "n_candidates": len(subset), "k": k, "budget": min(budget, len(subset)),
                                "positive": sum(row["detected"] for row in outcomes.values()), "method": method,
                                **observe(result, outcomes)})
    return tables


def aggregate(rows):
    summary = []
    for context, _, _ in COMPARISONS:
        for method in METHODS:
            sample = [row for row in rows if row["panel"] == context and row["method"] == method]
            averages = {}
            for field in ("recall", "auroc", "average_precision"):
                values = [row[field] for row in sample if row[field] is not None]
                averages[f"macro_{field}"] = mean(values) if values else None
                averages[f"n_queries_with_{field}"] = len(values)
            summary.append({"panel": context, "engine": sample[0]["engine"], "method": method, "queries": len(sample),
                            "detected": sum(row["detected"] for row in sample), "top_k_slots": sum(row["k"] for row in sample),
                            **averages, **{field: sum(row[field] for row in sample)
                                          for field in ("allocated_calls", "physical_calls", "warm_cache_calls",
                                                        "auxiliary_estimator_batches", "auxiliary_inference_seconds")}})
    return summary


def retrieval_table(report):
    rows = []
    for case, record in report["cases"].items():
        stage = record["by_stage"][record["last_channel"]]["pool"]
        ranking = report["property_top_k"][case]["evaluation"]
        for label, counts in (("database_pool", stage), ("property_top_5", ranking)):
            rows.append({"case": case, "stage": label, "n_candidates": counts["candidates"],
                         "known_positive": counts["known_actives"], "recovered_positive": counts["retrieved_known_actives"],
                         "positive_families": counts["positive_families"], "recovered_families": counts["recovered_positive_families"],
                         "without_assay_label": counts["without_resolved_assay_label"]})
    return rows


def property_table(audit):
    rows = []
    for kind, record in audit["properties"].items():
        for stratum, metrics in record["test_metrics"].items():
            if metrics:
                rows.append({"model": kind, "stratum": stratum, "n": metrics["n"],
                             **{key: metrics.get(key) for key in ("mae", "rmse", "spearman", "auroc", "auprc",
                                                                  "brier", "covered", "interval_radius")}})
    return rows


def plot(paired, retrieval, out):
    from matplotlib import pyplot as plt

    fig, (left, right) = plt.subplots(1, 2, figsize=(9, 3.4), layout="constrained")
    labels = ["Cellobiose, global", "Cellobiose, strain", "Ethyl acetate, global"]
    for i in range(len(labels)):
        pool, top = retrieval[2 * i:2 * i + 2]
        for row, y, color in ((pool, i - .14, "#3c7b87"), (top, i + .14, "#ae622a")):
            value = row["recovered_positive"] / row["known_positive"]
            left.barh(y, value, height=.2, color=color)
            left.text(value + .028, y, f"{row['recovered_positive']}/{row['known_positive']}", va="center", fontsize=8)
    left.set(yticks=list(range(3)), yticklabels=labels, xlim=(0, 1.21), xticks=[0, .25, .5, .75, 1],
             xlabel="Recall of known assay positives", title="A   Frozen UniProt retrieval and ranking")
    left.invert_yaxis()
    from matplotlib.patches import Patch
    left.legend(handles=[Patch(color="#3c7b87", label="Retrieved pool"), Patch(color="#ae622a", label="Property Top-5")],
                loc="lower right", frameon=False, fontsize=8)
    for i, (context, _, _) in enumerate(COMPARISONS):
        subset = [row for row in paired if row["panel"] == context]
        grouped = Counter(row["delta_detected"] for row in subset)
        right.scatter(grouped.keys(), [i] * len(grouped), s=[45 * n for n in grouped.values()], color="#376975")
        for delta, n in grouped.items():
            right.text(delta + .13, i, f"{n} {'query' if n == 1 else 'queries'}", va="center", fontsize=8)
    right.axvline(0, color="#a0a9ad", lw=1, zorder=0)
    right.set(xlim=(-1.3, 1.3), xticks=[-1, 0, 1], yticks=list(range(4)),
              yticklabels=["Gao", "Esterase", "Huang", "Esterase, exposure-filtered"],
              xlabel="Detected Top-K hits, adaptive minus fixed", title="B   Equal cold-cache calls")
    right.invert_yaxis()
    for ax in (left, right):
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(labelsize=8)
        ax.title.set_fontsize(10)
    fig.savefig(out / "retrieval_and_budget.png", dpi=320)
    svg = out / "retrieval_and_budget.svg"
    with plt.rc_context({"svg.hashsalt": "enzyme-screening"}):
        fig.savefig(svg, metadata={"Date": None})
    cleaned = "\n".join(line.rstrip() for line in svg.read_text(encoding="utf-8").splitlines())
    svg.write_text(cleaned + "\n", encoding="utf-8", newline="\n")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--replay-archive", type=Path, required=True)
    parser.add_argument("--refresh-audits", action="store_true")
    parser.add_argument("--plot", action="store_true")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    if args.refresh_audits:
        freeze(args.work, args.work)
    tables = matched_tables(args.work, args.replay_archive)
    tables["summary"] = aggregate(tables["comparison"])
    tables["retrieval"] = retrieval_table(read(args.work / "closure_retrieval_audit.json"))
    tables["property_models"] = property_table(read(args.work / "property_validation_audit.json"))
    for name, rows in tables.items():
        if rows:
            write_tsv(args.out / f"{name}.tsv", rows)
        print(f"{name}: {len(rows)} rows")
    if args.plot:
        plot(tables["paired"], tables["retrieval"], args.out)


if __name__ == "__main__":
    main()
