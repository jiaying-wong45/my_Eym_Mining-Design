"""Fourth round of the existing open suite. No panel labels enter the online path."""

from collections import Counter
import csv
import gc
from functools import lru_cache
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
from zipfile import BadZipFile

from enzyme_miner.compatibility.inputs import read_json
from enzyme_miner.enzymind_decision import replay, percentiles
from enzyme_miner.enzymind_p0 import P0_ROOT, ezspec_assets, native_profile, read_config, with_substrate
from enzyme_miner.enzymind_p0_report import (MODELS, TRACK, candidate_scores, compare_orders, cross_family, reason_label,
    decision_coverage, decision_sets, family_counts, ranking_evidence, rows_csv, scored, candidate_family)
from enzyme_miner.mining_frozen import CURRENT_LIBRARY, CURRENT_SHA256, library_context
from enzyme_miner.sources import ROOT, write_json
from tools.enzymind_p0_acceptance import historical_check
from tools.enzymind_p0_open import REQUESTS, candidate_output, configure, isolated_case, labels_for

OLD = P0_ROOT / "p0_v3"
FINAL = {"C1": ("C1_recheck", 6), "C2": ("C2_recheck", 4), "C3": ("C3", 3), "C4": ("C4", 5)}
CHECKS = {"C1": (147, 9, 145, 9, 1, 1, 2, 92), "C2": (48, 10, 0, 0, 0, 1, 2, 38),
          "C3": (2890, 10, 14, 0, 0, 0, 2, 2066), "C4": (84, 10, 74, 10, 0, 0, 3, 16)}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def csv_data(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def unique(rows):
    result = {r["sequence_id"]: r for r in rows}
    require(len(result) == len(rows) and all(result), "Missing or duplicate full sequence ID within query")
    for key, row in result.items():
        if row.get("sequence"):
            require(sha256(row["sequence"].encode("ascii")).hexdigest() == key, "Wrong sequence digest")
    return result


def positions(order):
    return {key: rank for rank, key in enumerate(order, 1)}


def columns(decision, method):
    return {model: {key: item["score"] for key in decision["candidate_ids"]
                    if scored(item := candidate_scores(decision, method, key)[model])} for model in MODELS}


def old_decision(rows, directory, verified):
    ids = verified["V6"]["sets"]["D"]
    result = {"candidate_ids": ids, "k": 5, "rankings": {}, "trajectory_predictions": {},
              "model_requests": {}, "participating_models": {}}
    for method in ("V6", "V3"):
        track = TRACK[method]
        predictions = {}
        for model in MODELS:
            prefix = f"{track}_{model}_"
            items = {}
            for sid in ids:
                row = rows[sid]
                if row[prefix + "reason"] == "not_requested":
                    continue
                raw = row[prefix + "score"]
                items[sid] = dict(score=float(raw) if raw else None, status="ok" if raw else "missing",
                                  source=row[prefix + "source"], reason=row[prefix + "reason"], unit=row[prefix + "unit"])
            if items:
                predictions[model] = items
        result["trajectory_predictions"][track] = predictions
        raw = columns(result, method)
        state = replay(ids, 5, lambda model, _: raw[model], adaptive=track == "adaptive")
        result[track] = state
        used = [m for m, n, *_ in state["trace"] if n]
        result["model_requests"][track] = [{"model": m} for m, *_ in state["trace"]]
        order = state["robust" if method == "V6" else "fixed"]
        result["rankings"][method] = order
        result["participating_models"][method] = used
        exported = csv_data(directory / f"exports/decision_ranking_{method}.csv")
        sets = verified[method]["sets"]
        require(order[:5] == sets["T"] == [row["sequence_id"] for row in exported] and len(sets["T"]) == 5,
                f"{directory.name}: {method} saved Top5 mismatch")
        require(sets["U"] == verified["V6"]["sets"]["U"] and ids == sets["D"], "Inconsistent pools")
        for row in exported:
            key = row["sequence_id"]
            require(row["method"] == method and int(row["rank"]) == order.index(key)+1 and
                    row["participating_models"] == "; ".join(ranking_evidence(result, method, key)), "Export mismatch")
        ranks = positions(order)
        for key in ids:
            require(str(ranks.get(key, "")) == rows[key][method + "_rank"] and
                    "、".join(ranking_evidence(result, method, key)) == rows[key][method + "_used_models"], "Replay mismatch")
    return result


def baseline():
    (OLD / "SUMMARY.md").read_text(encoding="utf8")
    records = csv_data(OLD / "p0_results.csv")
    totals, participation, cases = Counter(), Counter(), {}
    for case, (name, task) in FINAL.items():
        path = OLD / "workbench" / name
        trace = read_json(path / "workbench.json")
        require(trace["task_id"] == task and trace["request"] == REQUESTS[case], "Unexpected task or query")
        saved = read_json(path / "verified_rankings.json")
        sets = saved["V6"]["sets"]
        rows = unique([r for r in records if (r["run_id"], r["scenario"], r["task_id"]) == ("p0_v3", case, str(task))])
        export = read_json(path / "exports/candidate_overall_ranking.json")
        candidates = unique(export["candidates"])
        overall = [r["sequence_id"] for r in export["ranking"]]
        require(len(sets["U"]) == len(rows) and set(sets["U"]) == set(rows) == set(candidates) == set(overall),
                f"{case}: incomplete baseline")
        decision = old_decision(rows, path, saved)
        comparison = compare_orders(overall, sets["D"], decision["rankings"]["V6"], 5)
        counts = [sum(rows[key]["family_status"] == "confirmed" for key in sets[group]) for group in ("U", "D")]
        check = (len(rows), len(sets["D"]), *counts, comparison["overlap"], comparison["eligible"],
                 comparison["same_pool"], overall.index(sets["T"][0])+1)
        require(check == CHECKS[case], f"{case}: unexpected baseline {check}")
        totals.update(decision_coverage(candidates, decision, "V6")["effective"])
        participation.update(len(ranking_evidence(decision, "V6", k)) for k in sets["T"])
        cases[case] = (path, trace, candidates, overall, decision, rows)
    require([totals[m] for m in MODELS] == [39, 39, 34, 2] and participation == {3: 16, 2: 4}, "Coverage mismatch")
    print("v3 verified: 3169/39, 39/39/34/2, 1/20 2/20 9/20", flush=True)
    return cases


def seed_coordinates(output, previous):
    # Reuse only input pointers for successful, non-fragment coordinates.
    # No rankings, labels or negative lookup results are transferred.
    index = {}
    for _, _, candidates, *_ in previous.values():
        for key, row in candidates.items():
            source = row.get("coordinate_source")
            if source and not source.get("partial") and not source.get("template_dependent"):
                index.setdefault(key, source)
    write_json(output / "cache/structure/prior_sources.json", index)


def prepare_workbench(output):
    work = output / "workbench"
    configure(work)
    os.environ["ENZYME_MINER_P0_PRIOR_MODELS"] = str(OLD / "workbench/models")
    for variable, source, name in (("ENZYME_MINER_RAW_CACHE", "raw", "raw"),
                                   ("ENZYME_MINER_STRUCTURE_CACHE", "structure_review_cache", "structure")):
        target = output / "cache" / name
        os.environ[variable] = str(target)
        if not (target / ".initialized").exists():
            # No links to mutable snapshots. Ignore only unfinished temporary folders.
            location = ROOT / "data" / source
            target.mkdir(parents=True, exist_ok=True)
            if location.is_dir():
                shutil.copytree(location, target, dirs_exist_ok=True,
                                ignore=shutil.ignore_patterns("tmp*", ".ranges", "*.tmp", "*.lock"))
            (target / ".initialized").touch()
    return work


def run_v4(output, *, baseline_only, retry_case):
    marker = output / "run.json"
    identity = {"suite": "open-v4", "run_id": output.name, "queries": REQUESTS, "baseline_only": baseline_only}
    if marker.is_file():
        record = read_json(marker)
        require(all(record.get(k) == v for k, v in identity.items()), "Cannot resume another suite, run or mode")
    else:
        record = {**identity, "attempts": {}, "primary": {}}
        write_json(marker, record)
    previous = baseline()
    if baseline_only or not record["primary"]:
        summarize(output, previous, {}, record)
    if baseline_only:
        return
    work = prepare_workbench(output)
    seed_coordinates(output, previous)
    del previous
    local_library.cache_clear()
    gc.collect()
    for case in ([retry_case] if retry_case else REQUESTS):
        attempts = record["attempts"].setdefault(case, [])
        if not retry_case and case in record["primary"]:
            continue
        if retry_case or not attempts:
            attempts.append(case if not attempts else f"{case}_retry{len(attempts)}")
            write_json(marker, record)
        attempt = attempts[-1]
        directory = work / attempt
        try:
            first = directory / "first_submission.json"
            original = not first.exists()
            trace, result, methods = isolated_case(work, case, attempt=attempt, original_only=original, switch_back=True)
            if original:
                write_json(first, trace)
            if original and not result and trace.get("state") == "waiting":
                trace, result, methods = isolated_case(work, case, attempt=attempt, switch_back=True)
            print(attempt, trace.get("state"), trace.get("issue"), list(methods), flush=True)
            if (result and trace.get("state") in {"completed", "structure_pending"} and
                    all(methods.get(m, {}).get("check", {}).get("download") for m in ("V6", "V3")) and
                    methods["V6"]["check"].get("switch_back")):
                record["primary"][case] = attempt
                record.get('issues', {}).pop(attempt, None)
            else:
                issue = next((v["check"]["reason"] for v in methods.values() if v.get("check", {}).get("reason")), None)
                record.setdefault("issues", {})[attempt] = trace.get("issue") or issue or str(trace.get("state"))
        except Exception as exc:
            record.setdefault("issues", {})[attempt] = str(exc)
            print(attempt, "incomplete", repr(exc), flush=True)
        write_json(marker, record)
        result = methods = None
        gc.collect()
    summarize(output, baseline(), record["primary"], record)



def member(key, library):
    return "未知" if library is None else "在库" if key in library else "库外"


def member_detail(key, aliases, library, ids_by_alias):
    if library is None:
        return "未知", []
    if key in library:
        names = sorted({r["accession"] for r in library[key]["records"] if r.get("accession")})
        return ("全长相同，编号不同" if aliases and names and set(names).isdisjoint(aliases) else "全长相同"), names
    if any(alias in ids_by_alias for alias in aliases):
        return "同编号但全长不同", []
    return "未匹配完整序列", []


def stage(key, pools, ranking, k):
    if key not in pools["U"]:
        return "未进入检索结果"
    if key not in pools["S"]:
        return "筛选未保留"
    if key not in pools["R"]:
        return "未进 R7 短名单"
    if key not in ranking:
        return "缺少可用排序依据"
    return "推荐命中" if ranking.index(key) < k else "已排名，未进前五"


@lru_cache(maxsize=1)
def local_library():
    if not CURRENT_LIBRARY.is_file():
        return None, {}
    data, meta = library_context(CURRENT_LIBRARY)
    require(meta["sha256"] == CURRENT_SHA256 and len(data["proteins"]) == 18050, "Wrong local library")
    return data["proteins"], meta


def assess_methods(decision, overall, labels):
    ids, k = decision["candidate_ids"], decision["k"]
    raw = columns(decision, "V3")["EzHit"]
    comparison = compare_orders(overall, ids, decision["rankings"]["V6"], k)
    methods = {"O_D": comparison["overall_in_d"], "EzHit": sorted(raw, key=lambda x: (-raw[x], x)),
               "V3": decision["rankings"]["V3"], "V6": decision["rankings"]["V6"]}
    observations = {}
    for name, order in methods.items():
        require(len(order) == len(set(order)) and set(order) <= set(ids), "Invalid method order")
        measured = set(key for key, row in labels.items() if row["historic_status"] in {"detected", "not_detected"})
        positive = {key for key in measured if labels[key]["historic_status"] == "detected"}
        top = set(order[:k])
        recall_base = len(positive.intersection(ids))
        observations[name] = {"rankable": len(order), "returned": len(top), "measured": len(measured & top),
                              "positive": len(positive & top), "positive_in_d": recall_base,
                              "recall": len(positive & top)/recall_base if recall_base else None,
                              "first_positive": next((n for n, key in enumerate(order, 1) if key in positive), None),
                              "families": sorted({labels[key]["historic_family"] for key in positive & top
                                                  if labels[key].get("historic_family")})}
    comparison["common_rankable"] = len(set.intersection(*(set(v) for v in methods.values())))
    return methods, observations, comparison


def replay_omissions(decision, labels):
    ids = decision["candidate_ids"]
    raw = columns(decision, "V6")
    normalized = {name: percentiles(ids, col) for name, col in raw.items()}
    info = {}
    for key in ids:
        if labels.get(key, {}).get("historic_status") != "detected":
            continue
        values = {name: col[key] for name, col in normalized.items() if key in col}
        info[key] = {"family": labels[key]["historic_family"], "logit": raw["EZSpecificity"].get(key),
                     "valid_counts": {m: len(col) for m,col in raw.items()}, "percentiles": values, "columns": len(values), "mean": decision["adaptive"]["score"][key],
                     "votes": decision["adaptive"]["votes"][key], "masked_rank": {}}
        for omit in MODELS:
            def fetch(name, _):
                if name == omit:
                    return {}
                if name not in decision["trajectory_predictions"]["adaptive"]:
                    raise LookupError
                return raw[name]
            try:
                alt = replay(ids, decision["k"], fetch, adaptive=True)
                info[key]["masked_rank"][omit] = positions(alt["robust"]).get(key)
            except LookupError:
                info[key]["masked_rank"][omit] = "不可重放"
    return info


def saved_labels(path, rows):
    matches = read_json(path / "historical_matches.json")
    positive = matches["V6"]["positive_paths"]
    require(positive.keys() == matches["V3"]["positive_paths"].keys(), "Different label snapshots")
    return {**{key: {k: r.get(k, "") for k in ("historic_family", "historic_status", "historic_accession")}
               for key, r in rows.items() if r.get("historic_status")},
            **{key: {"historic_status": "detected", "historic_family": r.get("family") or "",
                      "historic_accession": r.get("accession") or ""} for key, r in positive.items()}}


def channel_context(mining, meta, candidates, library):
    scopes = {}
    for name in ("annotation", "reaction_similarity", "homology", "ezhit"):
        channel = mining.get("channels", {}).get(name, {})
        db = channel.get("database") or {}
        metadata_match = bool(meta and db.get("sha256") == meta["sha256"]
                              and db.get("manifest_sha256") == meta["manifest_sha256"])
        entry = {field: channel.get(field) for field in ("status", "error", "candidate_count", "database",
                 "scope", "association_scope", "interactive_sequences_outside_frozen_library", "minimum_probability",
                 "unfiltered_candidate_count", "library_size", "evaluated", "query", "prediction_executed",
                 "prediction_reused", "scores_sha256")}
        remote = channel.get("lookup") or {}
        if remote:
            entry["lookup"] = {provider: {k: value for k, value in (remote.get(provider) or {}).items()
                                        if k in ("status", "query", "release", "database_matches", "returned", "total")}
                               for provider in ("uniprot", "ncbi")}
            entry["external_universe"] = "未知"
        entry["local_universe"] = (meta["version"] if metadata_match and entry["status"] in {"complete", "no_hits"}
                                   and entry["association_scope"] != "structure_only" else "未知")
        if library is not None:
            entry["outside_local_in_union"] = sum(key not in library and name in row.get("channels", ())
                                                  for key, row in candidates.items())
        scopes[name] = entry
    return scopes


def model_counts(candidates, decision, method, replay_only):
    coverage = decision_coverage(candidates, decision, method)
    n = len(decision["candidate_ids"])
    requests = {r["model"]: r for r in decision.get("model_requests", {}).get(TRACK[method], ())}
    for name in MODELS:
        successes = coverage["effective"][name]
        actual = 0 if replay_only else requests.get(name, {}).get("actual_predictions", 0)
        coverage.setdefault("breakdown", {})[name] = {
            "actual": actual, "reused": successes - actual, "not_requested": n if name not in requests else 0,
            "missing": n - successes if name in requests else 0, "valid": successes, "participating": coverage["used"][name],
            "top_participating": coverage["used_top"][name], "not_discriminating": successes - coverage["used"][name]}
    return coverage


def input_gaps(candidates, decision, mining):
    reaction = with_substrate(mining.get("reaction", {}))
    try:
        runtime = native_profile(read_config(), "EZSpecificity")
    except (OSError, ValueError, TypeError):
        return {}, dict.fromkeys(decision["candidate_ids"], "undetermined")
    rows = [candidates[key] for key in decision["candidate_ids"]]
    observed = {}
    if not reaction.get("substrate_smiles"):
        return {}, {key: "undetermined" for key in decision["candidate_ids"]}
    evidence = next((item for item in decision["model_requests"].get("fixed", ()) if item["model"] == "EZSpecificity"), {})
    _, _, reasons = ezspec_assets({"candidates": rows, "reaction": reaction, "model": evidence}, runtime,
                                  diagnostics=observed)
    return observed, reasons


def pool_info(case, prior, work, attempt):
    path, trace, candidates, overall, decision, old = prior
    conflicts = set()
    if not attempt:
        mining = read_json(path / "result.json")["multichannel"] if (path / "result.json").exists() else {}
        labels = saved_labels(path, old)
        verified = True
    else:
        path = work / attempt
        trace = read_json(path / "workbench.json")
        require(trace["request"] == REQUESTS[case], "Wrong workbench query")
        first_submission = read_json(path / "first_submission.json")
        require(first_submission["task_id"] == trace["task_id"] and first_submission["actions"] == ["submitted_original_text_in_app"],
                "First submission has extra input or wrong task")
        mining = read_json(path / "result.json")["multichannel"]
        candidates = unique(mining["union"])
        overall = [row["sequence_id"] for row in mining["overall_ranking"]["ranking"]]
        decision = read_json(path / "V3.json")["decision"]
        first = read_json(path / "V6.json")["decision"]
        require(first["rankings"]["V6"] == decision["rankings"]["V6"] and
                first["trajectory_predictions"]["adaptive"] == decision["trajectory_predictions"]["adaptive"],
                "V6 was overwritten by V3")
        checks = read_json(path / "verified_rankings.json")
        verified = all(checks[m]["check"]["download"] for m in ("V3", "V6")) and checks["V6"]["check"].get("switch_back")
        try:
            labels = labels_for(case, mining["reaction"], conflicts=conflicts)
        except (OSError, ValueError, KeyError, ImportError, BadZipFile):
            labels = {}
    sets = decision_sets(candidates, decision, "V6")
    if attempt:
        for meth in ("V6", "V3"):
            require(checks[meth].get("task_id", trace["task_id"]) == trace["task_id"] and
                    checks[meth]["sets"] == decision_sets(candidates, decision, meth), "Wrong UI record or order")
    selected = set(overall)
    shortlist = [row["sequence_id"] for row in mining["r7_ranking"]["shortlist"]] if mining else sets["D"]
    require(len(shortlist) == len(set(shortlist)) and selected <= candidates.keys() and
            selected.intersection(shortlist) == set(sets["D"]), "S intersection R differs from D")
    if mining:
        require(decision["candidate_ids"] == mining["p0_decision_input"]["candidate_ids"], "D changed")
    library, meta = local_library()
    channels = mining.get("channels", {})
    db = channels.get("ezhit", {}).get("database", {})
    if mining and (not db or any(db.get(field) != meta.get(field) for field in ("sha256", "manifest_sha256", "sequences"))):
        library, meta = None, {}
    aliases = {r["accession"] for row in (library or {}).values() for r in row["records"] if r.get("accession")}
    pools = {**sets, "S": overall, "R": shortlist}
    if mining:
        require(mining["screening"].get("retained_count", len(overall)) == len(overall), "Incorrect screening count")
        require(selected == {key for key in candidates if mining["p0_decision_input"].get("excluded", {}).get(key) != "filtered"}, "O and S disagree")
    seen, gaps = input_gaps(candidates, decision, mining)
    methods, stats, comp = assess_methods(decision, overall, labels)
    group = {key: family_counts(candidates, members) for key, members in sets.items()}
    positives = {key for key, row in labels.items() if row["historic_status"] == "detected"}
    exclusions = mining.get("p0_decision_input", {}).get("excluded", {})
    scores = ROOT / mining["p0_decision_input"]["score_file"] if mining else None
    ezhit = read_json(scores) if scores and scores.is_file() else {}
    paths = {}
    alignment = ROOT / mining["artifact_directory"] / "homology" / str(channels.get("homology", {}).get("query")) / "mmseqs.tsv" if mining else None
    targets = None
    if alignment and alignment.is_file():
        with alignment.open(encoding="utf8") as stream:
            targets = {r[1] for r in csv.reader(stream, delimiter="\t") if len(r) >= 2}
    for method in ("V3", "V6"):
        ranking = methods[method]
        current = {**sets, "T": ranking[:decision["k"]]}
        counts, tracks = historical_check(labels, current, ranking)
        for key, item in tracks.items():
            reason = exclusions.get(key)
            if reason == "filtered":
                reason = candidates[key].get("screening_status") or reason
            prob = ezhit.get(key, {}).get("probability")
            threshold = channels.get("ezhit", {}).get("minimum_probability")
            if key not in candidates and prob is not None and threshold is not None and prob < threshold:
                reason = f"EzHit {prob:.8g} < {threshold}，其他通道未召回"
            if key not in candidates and not reason:
                reason = "具体原因未确定"
            if key in sets["D"] and key not in ranking:
                reason = {name: row.get("reason") or ("score_not_used" if scored(row) else
                          "not_requested" if name not in decision["trajectory_predictions"][TRACK[method]] else "no_prediction")
                          for name, row in candidate_scores(decision, method, key).items()}
            historic_name = labels[key].get("historic_accession")
            identity, accessions = member_detail(key, [historic_name] if historic_name else [], library, aliases)
            if library and key in library and key not in candidates:
                item["local_records"] = [{field: r.get(field) for field in ("accession", "rhea", "ec")}
                                         for r in library[key]["records"]]
                item["mmseqs_output"] = key in targets if targets is not None else None
                item["ezhit_probability"] = prob
                item["ezhit_threshold"] = threshold
                item["channel_status"] = {name: channel.get("status") for name, channel in channels.items()}
            item.update(identity=identity, local_accessions=accessions,
                        outcome=stage(key, pools, ranking, decision["k"]), rank=positions(ranking).get(key),
                        library=member(key, library), reason=reason, accession=labels[key].get("historic_accession"),
                        overall_rank=positions(overall).get(key), ranks={n: positions(v).get(key) for n,v in methods.items()})
        paths[method] = {"positive_paths": tracks, "counts": counts,
                         "families": {**group, "T": family_counts(candidates, current["T"])},
                         "coverage": model_counts(candidates, decision, method, not attempt)}
    if case == "C1" and not attempt:
        paths["omissions"] = replay_omissions(decision, labels)
    fixed_ez = columns(decision, "V3")["EZSpecificity"]
    prior_ez = columns(prior[4], "V3")["EZSpecificity"]
    shared = set(sets["D"]).intersection(prior[4]["candidate_ids"])
    paths["same_pool"] = {"D_intersection": len(shared), "D_prior": len(prior[4]["candidate_ids"]),
                          "D_current": len(sets["D"]), "added_valid": len(shared & (fixed_ez.keys() - prior_ez.keys())),
                          "lost_valid": len(shared & (prior_ez.keys() - fixed_ez.keys()))}
    missing = set(sets["D"]) - fixed_ez.keys()
    cage_scores = columns(decision, "V3")["EnzymeCAGE"]
    paths["cage_missing"] = dict(Counter(
        candidate_scores(decision, "V3", key)["EnzymeCAGE"].get("reason") or "undetermined"
        for key in set(sets["D"]) - cage_scores.keys()))
    paths["input_diagnostics"] = dict(Counter(
        "substrate_only" if gaps.get(key) == "missing_exact_enzyme_substrate_complex" and
        seen.get(key, {}).get("substrate_present") and not seen[key]["sequence_present"] else
        gaps.get(key, "undetermined") for key in missing))
    paths["reaction_context"] = {k: mining.get("reaction", {}).get(k) for k in
                                 ("equation", "rhea_direction", "ec", "smiles", "direction")}
    paths["family_reasons"] = {g: dict(Counter(candidate_family(candidates[sid])["family_reason"] for sid in members))
                               for g, members in sets.items()}
    paths["structure_status"] = dict(Counter(row.get("structure_status", "unknown") for row in candidates.values()))
    paths.update(methods=stats, comparison={k: v for k,v in comp.items() if k != "overall_in_d"},
                 library=meta, channels=channel_context(mining, meta, candidates, library),
                 history_available=bool(labels), conflicting_labels=sorted(conflicts),
                 reaction=with_substrate(mining.get("reaction", {})).get("substrate_smiles"),
                 screening=mining.get("screening", {}).get("status"), task_id=trace["task_id"],
                 gaps=dict(Counter(gaps.values())))
    for name, order in methods.items():
        measured_hits = set(order[:decision["k"]]) & positives
        stats[name]["confirmed_families"] = family_counts(candidates, sorted(measured_hits))
    if not labels:
        for m in ("V3", "V6"):
            paths[m]["counts"] = None
        for values in stats.values():
            for field in ("positive_in_d", "positive", "measured", "families", "confirmed_families"):
                values[field] = None
    hit_cross = bool(labels) and cross_family(stats["V6"]["confirmed_families"])
    paths["acceptance"] = {"original_only": trace.get("actions") == ["submitted_original_text_in_app"] if attempt else None,
                           "all_steps_complete": trace["state"]=="completed" if attempt else None,
                           "ui_matches_download": verified if attempt else None,
                           "cross_family_top": cross_family(group["T"]),
                           "cross_family_measured_positive": hit_cross if labels else None,
                           "automatic_cross_family": bool(attempt and verified and len(sets["T"])==5 and
                               trace["actions"] == ["submitted_original_text_in_app"] and cross_family(group["T"]))}
    directory = (work / attempt) if attempt else (work.parent / "replay" / case)
    write_json(directory / "historical_matches.json", paths)
    rows = []
    if attempt:
        items = candidate_output(work.parent.name, case, trace["task_id"], candidates, decision, labels,
                                 exclusions, mining.get("reference_selection"))
    else:
        items = ({**r, "original_family_id": r["family_id"], "original_family_reason": r["family_reason"],
                  **candidate_family(candidates[key])} for key,r in old.items())
    ro, rd, re = positions(overall), positions(methods["O_D"]), positions(methods["EzHit"])
    short = set(shortlist)
    for row in items:
        key = row["sequence_id"]
        if key in sets["D"]:
            row["EZSpecificity_input_check"] = reason_label(gaps[key]) if key in gaps else "完整配对"
            row["EZSpecificity_sequence_present"] = seen.get(key, {}).get("sequence_present")
            row["EZSpecificity_substrate_present"] = seen.get(key, {}).get("substrate_present")
        row["library_identity"] = member_detail(key, [row.get("accession")] if row.get("accession") else [], library, aliases)[0]
        row.update(run_type="workbench" if attempt else "replay", primary=bool(attempt), local_library=meta.get("version"),
                   library_status=member(key, library), retained=key in selected, in_r7=key in short, overall_rank=ro.get(key),
                   overall_rank_in_D=rd.get(key), EzHit_rank=re.get(key))
        rows.append(row)
    actions = trace.get("actions", [])
    auto = actions == ["submitted_original_text_in_app"] and bool(attempt)
    valid = paths["V3"]["coverage"]
    active = paths["V6"]["coverage"]
    old_pools = decision_sets(prior[2], prior[4], "V6")
    gains = [sum(old[key].get("family_status") in ("unknown", "ambiguous") and
                 candidate_family(candidates[key])["family_status"] == "confirmed"
                 for key in set(sets[scope]).intersection(old_pools[scope])) for scope in ("U", "D", "T")]
    return rows, {"case": case, "attempt": attempt, "screening": paths["screening"], "task": trace.get("task_id"), "n": [len(pools[k]) for k in ("U","S","D","T")],
                   "confirmed": [group[k]["confirmed_sequences"] for k in ("U","D","T")],
                   "gains": gains,
                   "intersection": len(shared),
                   "families": group["T"], "auto": auto, "state": trace["state"], "actions": actions, "verified": verified,
                   "p": [len(positives), *(sum(member(key,library)==s for key in positives) for s in ("在库","库外","未知"))],
                   "outside": len(set(candidates) - library.keys()) if library is not None else None,
                   "progress": [len(positives.intersection(sets[g])) for g in ("U","D","T")],
                   "cross": cross_family(group["T"]), "validated_cross": hit_cross, "comparison": paths["comparison"], "stats": stats, "valid": valid, "active": active,
                   "methods": paths, "measured": bool(labels)}


def summarize(output, previous, primary, record):
    rows, snapshots, current = [], [], []
    for case, prior in previous.items():
        data, snap = pool_info(case, prior, output / "workbench", None)
        rows.extend(data)
        snapshots.append(snap)
        if attempt := primary.get(case):
            data, info = pool_info(case, prior, output / "workbench", attempt)
            rows.extend(data)
            current.append(info)
    (output / "p0_results.csv").write_text(rows_csv(rows), encoding="utf-8-sig", newline="")
    require([sum(s["progress"][i] for s in snapshots) for i in range(3)] == [2, 2, 0], "Unexpected historical matches")
    require([sum(s["comparison"][key] for s in snapshots) for key in ("overlap", "eligible", "same_pool")] ==
            [1, 2, 9], "Wrong scope for original and same-pool comparisons")
    write_summary(output, snapshots, current, record)


def subset_check():
    from enzyme_miner.ezhit_full_worker import read_library
    library, _ = local_library()
    if library is None:
        return False
    for name, count in (("ezhit_full_protein_library", 3760), ("phase3_multispecies_protein_library", 14072)):
        path = ROOT / "experiments" / (name + ".json.gz")
        if not path.is_file():
            return False
        keys = read_library(path)[0]["proteins"].keys()
        require(len(keys) == count and keys <= library.keys(), "Unexpected earlier library scope")
    return True


def fixed_comparison():
    """The independent, fully measured panels use their saved K and score trajectories."""
    from enzyme_miner.enzymind_p0_panels import fixed_panels
    path = P0_ROOT / "p0_v2/fixed_decisions_with_ezspec.json"
    if not path.is_file():
        return {}
    try:
        panels = fixed_panels()
    except (KeyError, ValueError, OSError, ImportError, BadZipFile):
        return {}
    results = {}
    for saved in read_json(path).values():
        decision = saved["decision"]
        for query, panel in panels.items():
            if query in results or decision["reaction_identity"] != panel["reaction"] or decision["k"] != panel["k"]:
                continue
            labels = {row["sequence_id"]: panel["labels"].get(row["accession"]) for row in panel["candidates"]}
            ids = decision["candidate_ids"]
            if set(ids) != labels.keys() or set(labels.values()) - {"detected", "not_detected"}:
                continue
            raw = columns(decision, "V3")["EzHit"]
            if set(raw) != set(ids):
                continue
            order = {"EzHit": sorted(ids, key=lambda key: (-raw[key], key))}
            for method in ("V3", "V6"):
                values = columns(decision, method)
                state = replay(ids, panel["k"], lambda model, _: values[model], adaptive=method == "V6")
                order[method] = state["robust" if method == "V6" else "fixed"]
                require(order[method] == decision["rankings"][method], "Fixed panel order mismatch")
            if all(set(ranking) == labels.keys() and len(ranking) == len(ids) for ranking in order.values()):
                results[query] = {"dataset": panel["dataset"], "k": panel["k"], "n": len(ids),
                                  "hits": [sum(labels[key] == "detected" for key in ranking[:panel["k"]])
                                           for ranking in order.values()]}
    return results


def slash(values):
    return "/".join(str(v) if v is not None else "未知" for v in values)


def family_text(summary):
    if not summary["confirmed_sequences"]:
        return f"未知 {summary['unknown']}，冲突 {summary['ambiguous']}"
    groups = summary.get("families_by_scheme", {"": summary["families"]})
    labels = {"CAZy GH": "CAZy", "Pfam catalytic family": "Pfam"}
    parts = [(labels.get(system, system) + " " if scheme else "") +
             "、".join(f"{key}×{n}" for key, n in sorted(counts.items()))
             for scheme, counts in groups.items() for system in [scheme.split(" / ")[0]]]
    if summary["unknown"] or summary["ambiguous"]:
        parts.append(f"未知 {summary['unknown']}，冲突 {summary['ambiguous']}")
    return "，".join(parts)


def positive_notes(shown):
    notes = []
    paths = [(s, p) for s in shown for p in s["methods"]["V6"]["positive_paths"].values()]
    capacity = [sum(p["library"] == status for _, p in paths) for status in ("在库", "库外", "未知")]
    inside = sum(p["outcome"] == "未进入检索结果" and p["library"] == "在库" for _, p in paths)
    lost = Counter(p["outcome"] for _, p in paths)
    notes.append(f"阳性 {len(paths)} 条，在库/库外/未知为 {slash(capacity)}。未进 U 有 {lost['未进入检索结果']} 条，"
                 f"其中在库 {inside} 条。筛选未保留 {lost['筛选未保留']} 条，未进 R7 短名单 {lost['未进 R7 短名单']} 条，"
                 f"缺排序依据 {lost['缺少可用排序依据']} 条，排在前五之外 {lost['已排名，未进前五']} 条。")
    for s in shown:
        missed = [p for case, p in paths if s is case and p["library"] == "在库" and p["outcome"] == "未进入检索结果"]
        if not missed:
            continue
        channels = s["methods"]["channels"]
        if all(p.get("ezhit_probability") is not None and p.get("ezhit_threshold") is not None and
               p["ezhit_probability"] < p["ezhit_threshold"] for p in missed) and len({p["ezhit_threshold"] for p in missed}) == 1:
            phrase = "、".join(f"{p['accession']} 的 EzHit 分数为 {p['ezhit_probability']:.8f}" for p in missed)
            phrase += f"，低于阈值 {missed[0]['ezhit_threshold']}"
        else:
            phrase = "、".join((p["accession"] or "编号未知") + " " + str(p["reason"]) for p in missed)
        if (not s["methods"]["reaction_context"]["rhea_direction"] and
                all(channels[c]["status"] == "unavailable" for c in ("annotation", "homology"))
                and channels["reaction_similarity"]["status"] == "no_hits"):
            phrase += "。缺有向 Rhea，注释和同源不可用，相似检索零命中"
        if all(p.get("mmseqs_output") is False for p in missed):
            recorded = {r["ec"] for p in missed for r in p["local_records"] if r.get("ec")}
            target = set(s["methods"]["reaction_context"]["ec"] or [])
            if recorded and target and recorded.isdisjoint(target):
                phrase += "。库内 EC 与目标不符"
            phrase += "，MMseqs 输出未命中"
        for p in missed:
            if p["identity"] == "全长相同，编号不同":
                phrase += f"，{p['accession']} 全长匹配库内 " + "、".join(p["local_accessions"])
        notes.append(f"{s['case']} " + phrase + "。")
    return notes


def write_summary(output, snapshots, current, record):
    panels = fixed_comparison()
    successful = [s["case"] for s in current if s["auto"] and s["n"][-1] == 5 and s["cross"] and s["verified"]]
    title = "工作台验收" if current else "仅旧池复算"
    lines = [f"# EnzyMind P0 4.1 · {title}", ""]
    if current:
        lines.append("**" + ("、".join(successful) + " 仅凭原句自动给出了可一致下载的跨家族前五。" if successful else
                      "已核验的请求中，没有仅凭中文原句自动给出跨家族前五并一致下载的案例。") + "**")
        for s in current:
            if s["cross"] and not s["auto"]:
                action = "确认反应" if "confirmed_reaction" in s["actions"] else "补充信息"
                lines.append(f"{s['case']} 需{action}后才能得到跨家族前五。")
    else:
        lines.append("只重放任务 6、4、3、5 的保存分数和顺序，不计作新推理或工作台自动通过。")
        if record.get("issues"):
            lines.append("工作台未通过的记录为 " + "、".join(f"{k} {v}" for k, v in record["issues"].items()) + "。")
    lines.extend(["默认看 **V6 联合推荐**，综合榜用于核对全部保留候选的反应证据、性质和结构。"
                  "开放任务实测过少，现有证据不足以判断哪种排序更好。", "",
                  "## 运行结果与覆盖情况", "",
                  "|案例与任务|完成方式及待补项|U / S / D / T|已确认序列 U / D / T|EZSpecificity 有效 / D|四模型共同覆盖 / D|V6 前五家族与下载|",
                  "|---|---|---|---|---|---|---|"])
    shown = current or snapshots
    for case in REQUESTS:
        s = next((item for item in shown if item["case"] == case), None)
        if s is None:
            attempt = record["attempts"].get(case, [case])[-1]
            lines.append(f"|{case}|{record.get('issues', {}).get(attempt,'未验收')}||||||")
            continue
        status = "仅复算" if not current else "原句自动" if s["auto"] else (
            "确认后" if s["actions"] == ["submitted_original_text_in_app", "confirmed_reaction"] else "补充或继续后")
        if current and s["attempt"] != case:
            status += "（重试）"
        status += "，结构待补" if s["state"] == "structure_pending" else "，步骤完成" if current and s["state"]=="completed" else ""
        if s["screening"] == "no_reference":
            status += "，无参考酶"
        if s["screening"] == "failed":
            status += "，筛选降级"
        d = s["n"][2]
        joined = "旧导出吻合" if not current else "一致" if s["verified"] else "未通过"
        ez = f"{s['valid']['effective']['EZSpecificity']}/{d}" if d else "不可评"
        common = f"{s['valid']['common']}/{d}" if d else "不可评"
        lines.append(f"|{case} #{s['task']}|{status}|{slash(s['n'])}|{slash(s['confirmed'])}|"
                     f"{ez}|{common}|{family_text(s['families'])} · {joined}|")
    pending = [s for s in shown if s["state"] == "structure_pending" and s["methods"]["screening"]]
    if pending:
        lines.extend(["", "结构比对未完成。按缺坐标/比对失败计，" + "、".join(
            f"{s['case']} {slash(s['methods']['structure_status'].get(k, 0) for k in ('no_structure', 'alignment_failed'))}"
            for s in pending) + "。"])
    lines.extend(["", "## 数据库与两榜对照", "",
                  "|案例|阳性总数 / 在库 / 库外 / 未知|阳性进入 U / D / V6 前五|综合前五进入 D|原榜重合 / 同池重合|Oᴅ / EzHit / V3 / V6 前五阳性数|V6 前五已测数|",
                  "|---|---|---|---|---|---|---|"])
    for s in shown:
        c = s["comparison"]
        n = s["stats"]["V6"]["returned"]
        hits = slash(item["positive"] for item in s["stats"].values()) if s["measured"] else "不可评"
        eligible = f"{c['eligible']}/{c['overall_returned']}" if c["overall_returned"] else "不可评"
        measured = f"{s['stats']['V6']['measured']}/{n}" if n and s["measured"] else "不可评"
        lines.append(f"|{s['case']}|{slash(s['p']) if s['measured'] else '不可评'}|{slash(s['progress']) if s['measured'] else '不可评'}|"
                     f"{eligible}|{c['overlap']} / {c['same_pool']}|{hits}|{measured}|")
    lines.append("")
    if current:
        lines.append("以上为工作台主结果。D 交集/新/旧为 " +
                     "、".join(f"{s['case']} {s['intersection']}/{s['n'][2]}/{s['methods']['same_pool']['D_prior']}"
                              for s in current) + "。")
    if any(s["comparison"]["common_rankable"] != s["n"][2] or s["n"][3] < 5 for s in shown):
        for s in shown:
            lines.append(f"{s['case']} 四种排序可排名数为 " + slash(m["rankable"] for m in s["stats"].values()) +
                         f"，共同可排 {s['comparison']['common_rankable']}，实际返回 " +
                         slash(m["returned"] for m in s["stats"].values()) + "。")
    else:
        lines.append("四种排序均可排各自的完整 D。")
    lines.append("旧池 3,169 个检索位置、39 个决策位置。综合前五 2/20 进入 D，与 V6 重合 1/20。"
                 "完整综合榜先过滤至 D 再取前五，重合 9/20。重合率不代表准确率。")
    old = {s["case"]: s for s in snapshots}
    c2 = old["C2"]["methods"]["family_reasons"]["U"]
    c3 = old["C3"]["methods"]["family_reasons"]["T"]
    lines.append("旧池新增可靠家族归属（U/D/T）为 " + "、".join(f"{s['case']} {slash(s['gains'])}" for s in snapshots) +
                 "。C3 原 Pfam 两族与 CAZy GH43 分计，前五 " +
                 f"{c3.get('conflicting_families', 0)} 条冲突、{c3.get('unmapped_domains', 0)} 条映射不足。"
                 f"C2 共有 {c2.get('unmapped_domains', 0)} 条映射不足、{c2.get('no_domain_hit', 0)} 条无域命中。")
    if any(s["gains"] != old[s["case"]]["gains"] for s in current):
        lines.append("工作台相同候选新增归属（U/D/T）为 " +
                     "、".join(f"{s['case']} {slash(s['gains'])}" for s in current) + "。")
    if current and not any(s["validated_cross"] for s in current):
        lines.append("没有一份默认前五能证明两个家族各有已测阳性。")

    lines.extend(["", "### 召回与评分", ""])
    library, metadata = local_library()
    source = f"本地库为 {metadata['version']}（{len(library):,} 条）。" if library else "本地库不可核对。"
    lines.append(source + ("两份旧库均为其子集。" if subset_check() else "旧库子集关系未复核。") +
                 "各例 U 中库外条数为 " + "、".join(f"{s['case']} {s['outside'] if s['outside'] is not None else '未知'}" for s in shown) +
                 "。外部来源的全集未知。")
    if all(s["measured"] for s in shown):
        lines.extend(positive_notes(shown))
    lines.append("模型顺序均为 EzHit、CatPred、EnzymeCAGE、EZSpecificity。V3 固定请求有效数 " +
                 slash(sum(s["valid"]["effective"][m] for s in shown) for m in MODELS) + "，V6 实际参与 " +
                 slash(sum(s["active"]["used"][m] for s in shown) for m in MODELS) + "，前五参与 " +
                 slash(sum(s["active"]["used_top"][m] for s in shown) for m in MODELS) + "。")
    if current:
        new_counts = slash(sum(s[t]["breakdown"][m]["actual"] for s in current
                               for t in ("valid", "active")) for m in MODELS)
        added, lost = (sum(s["methods"]["same_pool"][field] for s in current) for field in ("added_valid", "lost_valid"))
        lines.append(f"本轮联合评分新增实推 {new_counts}，其余有效分数复用。同池 EZSpecificity 新增 {added}、失去 {lost}。")
    cage = Counter()
    for s in shown:
        cage.update(s["methods"]["cage_missing"])
    if cage:
        lines.append("EnzymeCAGE 缺分原因包括" + "、".join(f"{reason_label(k)} {v} 条" for k, v in sorted(cage.items())) + "。")
    prior_gaps = None
    for title, batch in [("旧池", snapshots), ("工作台", current)]:
        if not batch:
            continue
        gaps = sum((Counter(s["methods"]["input_diagnostics"]) for s in batch), Counter())
        if title == "工作台" and gaps == prior_gaps and all(
                s["methods"]["input_diagnostics"] == old[s["case"]]["methods"]["input_diagnostics"] for s in batch):
            lines[-1] += "工作台缺项分布相同。"
            continue
        prior_gaps = gaps
        detail = "、".join(f"{'已有底物但缺对应全长序列' if k == 'substrate_only' else reason_label(k)} {n}"
                          for k,n in sorted(gaps.items()))
        lines.append(f"{title} EZSpecificity 缺 {sum(gaps.values())} 条" + (f"，其中{detail}。" if detail else "。"))
    if any("[NH3+]" in (s["methods"]["reaction"] or "") for s in shown):
        lines[-1] += "中性丙氨酸不能替代带电底物。"
    lines.extend(["", "### 同池效果", ""])
    case = old["C1"]
    hits = sorted(case["methods"]["V6"]["positive_paths"].values(), key=lambda row: row["family"])
    metrics = case["stats"]["V6"]
    v = next(iter(case["methods"]["omissions"].values()))
    lines.append("旧 C1 任务 6 的 " + "、".join(row["family"] for row in hits) + " 两条阳性在综合榜排 " +
                 slash(row["overall_rank"] for row in hits) + "，" +
                 "，".join(f"{m} " + slash(row["ranks"][m] for row in hits) for m in ("O_D", "EzHit", "V3", "V6")) +
                 f"。V6 阳性找回 {metrics['positive']}/{metrics['positive_in_d']}，前五已测 {metrics['measured']}/{metrics['returned']}。"
                 "未测不算阴性，D 无阳性时找回率不可评。四模型有效数为 " + slash(v["valid_counts"].values()) + "。")
    for item in snapshots[0]["methods"]["omissions"].values():
        lines.append(f"- {item['family']} 的 EZSpecificity 为 {item['logit']:.4f}，"
                     f"四列百分位 {slash(round(item['percentiles'][m],4) for m in MODELS)}，"
                     f"{item['columns']} 列均分 {item['mean']:.6f}，{item['votes']} 票，依次屏蔽单列后的 V6 名次 {slash(item['masked_rank'].values())}。")
    if panels:
        names = {"cellobiose_hydrolysis":"纤维二糖", "xylobiose_hydrolysis":"木二糖", "l_alanine_transamination":"丙氨酸"}
        lines.append(f"\n固定面板可评 {len(panels)} 项。按 EzHit/V3/V6 计，" +
                     "、".join(f"{p['dataset']} {names.get(name,name)}（K={p['k']}）命中 {slash(p['hits'])}"
                              for name,p in panels.items()) + "。仅复算保存分数，不能推断开放检索泛化。")
    else:
        lines.append("\n缺少完整可比的固定面板文件，固定面板不可评。")
    options = "--baseline-only" if record["baseline_only"] else ""
    lines.extend(["", f"复现命令为 `python -m tools.run_enzymind_p0 --suite open-v4 --output-root results/EnzyMind_P0 --run-id {output.name}{(' '+options) if options else ''}`。"])
    for case, attempts in record["attempts"].items():
        if len(attempts) > 1:
            first = output / "workbench" / attempts[0] / "workbench.json"
            if first.is_file():
                task_id = read_json(first)["task_id"]
                stages = output / "workbench" / "tasks" / str(task_id) / "stages"
                if any("mmseqs [WinError 145]" in str(read_json(p).get("error")) for p in
                       stages.glob("*/*/homology/*/status.json")):
                    lines.append(f"{case} 首次任务 #{task_id} 在 MMseqs 清理临时目录时报错，缩短临时路径后独立重试。")
            lines.append(f"{case} 的首次记录已保留，独立重试追加 `--resume --retry-case {case}`，常规接续追加 `--resume`。")
    (output / "SUMMARY.md").write_text("\n".join(lines)+"\n",encoding="utf8")
