"""Shared family evidence and current-method export for live workbench results."""

from collections import Counter
import csv
from functools import cache
import io
import json
from math import isfinite
from pathlib import Path
import re

from .mining_union import values


MODELS = ("EzHit", "CatPred", "EnzymeCAGE", "EZSpecificity")
METHODS = ("V3", "V4", "V5", "V6")
TRACK = {"V3": "fixed", "V4": "adaptive", "V5": "fixed", "V6": "adaptive"}
REASON_LABELS = {
    "not_requested": "此方法未请求", "no_prediction": "原版模型未返回此候选分数", "score_not_used": "分数未参与排序",
    "missing_exact_enzyme_substrate_complex": "缺少匹配序列与底物的复合物",
    "native_minimum_two_complexes": "原版入口至少需两个复合物",
    "native_job_pending_or_failed": "原版任务未返回结果", "native_runtime_not_configured": "原版环境未配置",
    "unsupported_sequence": "原版模型不支持该序列", "unsupported_sequence_length": "全长超过原版模型上限",
    "substrate_unconfirmed": "目标底物未确认", "missing_sequence_features": "缺少序列特征",
    "catpred_esm2_not_configured": "未配置 ESM‑2", "catpred_esm2_runtime_unavailable": "ESM‑2 环境不可用",
    "catpred_sequence_feature_generation_failed": "ESM‑2 特征生成失败",
    "missing_structure_or_protein_features": "缺少结构或蛋白特征", "missing_reaction_features": "缺少有向反应特征",
    "cage_missing_structure": "缺少全长结构", "cage_structure_sequence_mismatch": "结构与全长序列不一致",
    "cage_pocket_java_unavailable": "口袋工具使用的 Java 不可用", "cage_pocket_preparation_failed": "口袋预处理失败",
    "cage_pocket_not_found": "未找到可用口袋", "cage_protein_feature_preparation_failed": "蛋白特征生成失败",
    "cage_reaction_feature_preparation_failed": "有向反应特征生成失败", "cage_cached_bundle_failed": "既有特征包未能推理",
}


def reason_label(reason):
    return REASON_LABELS.get(reason, reason)

@cache
def family_profiles():
    resource = json.loads(Path(__file__).with_name("enzymind_family_profiles.json").read_text(encoding="utf-8"))
    return {profile: {**row, "version": resource["version"]} for row in resource["families"] for profile in row["profiles"]}


def candidate_family(candidate):
    profiles = family_profiles()
    observed = set()
    records = [candidate, *(record for rows in candidate.get("source_records", {}).values() for record in rows)]
    for record in records:
        for field in ("pfam", "interpro", "pfam_full_domains"):
            for item in values(record.get(field)):
                observed.update(re.findall(r"\b(?:PF\d{5}|IPR\d{6})\b", str(item)))
    groups = {}
    for profile in sorted(observed & profiles.keys()):
        record = profiles[profile]
        key = (record["scheme"], record["level"], record["id"])
        groups.setdefault(key, []).append(profile)
    single = profiles[next(iter(groups.values()))[0]] if len(groups) == 1 else {}
    scan = candidate.get("pfam_full_scan_status", "unavailable")
    reason = "confirmed" if single else "conflicting_families" if groups else "unmapped_domains" if observed or scan == "hit" else {
        "outside_frozen_library": "outside_frozen_library", "no_hits": "no_domain_hit"}.get(scan, "scan_unavailable")
    evidence = [f"{name} ({', '.join(ids)}) {profiles[ids[0]]['source']}" for (_, _, name), ids in sorted(groups.items())]
    return {"family_scheme": single.get("scheme", ""), "family_level": single.get("level", ""), "family_id": single.get("id", ""),
            "family_name": single.get("name", ""), "family_version": single.get("version", ""), "family_reason": reason,
            "family_source": "; ".join(evidence), "family_status": "confirmed" if single else "ambiguous" if groups else "unknown"}


def decision_sets(candidates, decision, method):
    union = list(candidates)
    retained = decision.get("candidate_ids", [])
    ranking = decision.get("rankings", {}).get(method, [])
    top = ranking[:decision.get("k", 5)]
    if (len(set(retained)) != len(retained) or len(set(ranking)) != len(ranking)
            or not set(ranking) <= set(retained) or not set(retained) <= set(union)):
        raise ValueError("Live decision IDs do not match the verified retrieval set")
    return {"U": union, "D": retained, "T": top}


def family_counts(candidates, ids):
    profiles = [candidate_family(candidates[key]) for key in dict.fromkeys(ids)]
    groups = {}
    for item in profiles:
        if item["family_status"] == "confirmed":
            groups.setdefault((item["family_scheme"], item["family_level"]), Counter())[item["family_id"]] += 1
    counts = next(iter(groups.values()), Counter()) if len(groups) <= 1 else Counter({f"{scheme} {family}": count
              for (scheme, _), group in groups.items() for family, count in group.items()})
    return {"sequences": len(profiles), "confirmed_sequences": sum(counts.values()), "family_count": len(counts) if len(groups) <= 1 else None,
            "families": dict(sorted(counts.items())), "unknown": sum(item["family_status"] == "unknown" for item in profiles),
            "ambiguous": sum(item["family_status"] == "ambiguous" for item in profiles),
            **({"families_by_scheme": {f"{scheme} / {level}": dict(group) for (scheme, level), group in groups.items()}} if len(groups) > 1 else {})}


def reference_family_groups(candidates, selection):
    groups = {}
    for reference in (selection or {}).get("proteins", ()):
        if candidate := candidates.get(reference.get("sequence_id")):
            family = candidate_family(candidate)
        elif reference.get("reference_sequence_check", {}).get("status") == "exact_sequence":
            family = candidate_family({"pfam": reference.get("reference_families", ())})
        else:
            continue
        if family["family_status"] == "confirmed":
            key = (family["family_scheme"], family["family_level"])
            groups.setdefault(key, set()).add(family["family_id"])
    return groups


def reference_family_relation(family, reference_groups):
    comparable = (reference_groups or {}).get((family["family_scheme"], family["family_level"]))
    if not comparable or family["family_status"] != "confirmed":
        return ""
    return "同参考家族" if family["family_id"] in comparable else "已确认的参考家族之外"


def candidate_scores(decision, method, key):
    observed = decision.get("trajectory_predictions", {}).get(TRACK[method], {})
    return {name: observed.get(name, {}).get(key, {}) for name in MODELS}


def scored(item):
    value = item.get("score")
    return type(value) in (int, float) and isfinite(value) and item.get("status", "ok") == "ok"


def ranking_evidence(decision, method, key):
    scores = candidate_scores(decision, method, key)
    active = set(decision.get("participating_models", {}).get(method, ()))
    return [name for name in MODELS if name in active and scored(scores[name])]


def decision_coverage(candidates, decision, method):
    sets = decision_sets(candidates, decision, method)
    columns = {name: set() for name in MODELS}
    for key in sets["D"]:
        for name, item in candidate_scores(decision, method, key).items():
            if scored(item):
                columns[name].add(key)
    top = [ranking_evidence(decision, method, key) for key in sets["T"]]
    return {"effective": {name: len(ids) for name, ids in columns.items()},
            "common": len(set.intersection(*columns.values())), "top": len(top),
            "only_ezhit": sum(models == ["EzHit"] for models in top),
            "two_or_more": sum(len(models) >= 2 for models in top), "all_four": sum(len(models) == len(MODELS) for models in top)}


def display_values(candidate):
    return {"accession": candidate.get("accession", ""),
            "accessions": "; ".join(values(candidate.get("accessions"))),
            "organism": "; ".join(str(item) for item in values(candidate.get("organism"))),
            "channels": "; ".join(values(candidate.get("channels")))}


def model_details(decision, method, key, *, eligible=True):
    requested = {row["model"]: row for row in decision.get("model_requests", {}).get(TRACK[method], ())}
    used = ranking_evidence(decision, method, key)
    for name, item in candidate_scores(decision, method, key).items():
        details = dict(item)
        if eligible:
            if not item:
                details["reason"] = "no_prediction" if name in requested else "not_requested"
            elif scored(item) and name not in used:
                details["reason"] = "score_not_used"
        details["unit"] = details.get("unit") or requested.get(name, {}).get("unit")
        yield name, details


def decision_rows(candidates, decision, method, *, reference_groups=None):
    sets = decision_sets(candidates, decision, method)
    track = decision.get(TRACK[method], {})
    rows = []
    for position, key in enumerate(sets["T"], 1):
        candidate = candidates[key]
        family = candidate_family(candidate)
        used = ranking_evidence(decision, method, key)
        row = {"method": method, "rank": position, "sequence_id": key, **display_values(candidate),
               **family, "reference_family_relation": reference_family_relation(family, reference_groups),
               "participating_models": "; ".join(used), "participating_count": len(used),
               "ranking_basis": "仅 EzHit" if used == ["EzHit"] else "、".join(used), "rank_score": track.get("score", {}).get(key),
               "votes": track.get("votes", {}).get(key) if method in {"V5", "V6"} else None}
        for name, item in model_details(decision, method, key):
            row[name] = item.get("score")
            row[f"{name}_unit"] = item.get("unit")
            row[f"{name}_source"] = item.get("source")
            row[f"{name}_reason"] = item.get("reason")
            row[f"{name}_status_label"] = reason_label(row[f"{name}_reason"])
        rows.append(row)
    return rows


def rows_csv(rows):
    if not rows:
        return ""
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, fieldnames=list(dict.fromkeys(key for row in rows for key in row)))
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue()
