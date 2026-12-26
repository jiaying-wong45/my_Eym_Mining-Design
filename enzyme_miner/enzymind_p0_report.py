"""Shared family evidence and current-method export for live workbench results."""

from collections import Counter
import csv
from functools import lru_cache
import io
import os
import json
from math import isfinite
from pathlib import Path
import re

from .mining_union import values
from .enzymind_decision import PRIMARY, AUX_POLICY


MODELS = ("EzHit", "CatPred", "EnzymeCAGE", "EZSpecificity")
METHODS = ("V3", "V4", "V5", "V6")
TRACK = {"V3": "fixed", "V4": "adaptive", "V5": "fixed", "V6": "adaptive"}
REASON_LABELS = {
    "ezspec_path_unreadable": "预处理资源路径不可读", "ezspec_manifest_invalid": "配对清单或索引不可解析",
    "ezspec_inputs_incomplete": "精确配对的文件缺失或校验失败", "ezspec_inputs_not_configured": "未配置复合物资源",
    "missing_native_ezspecificity_environment": "缺少原版准备程序",
    "native_ezspecificity_feature_or_model_failed": "原版特征准备或推理失败",
    "native_ezspecificity_feature_or_model_filtered": "原版未返回有效值",
    "native_ezspecificity_checkpoint_identity_mismatch": "模型版本不匹配",
    "missing_or_unverified_exact_complex": "复合物文件缺失或校验失败",
    "undetermined": "未确定",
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

FAMILY_REASONS = {
    "scan_unavailable": "未扫描或扫描结果不可用", "outside_frozen_library": "不在冻结扫描库",
    "no_domain_hit": "已扫描，无域命中", "unmapped_domains": "有域，催化家族证据不足",
    "conflicting_families": "同体系同层级证据冲突，待确定", "confirmed": "已确认",
}
FAMILY_FILES = tuple(Path(__file__).with_name(name) for name in
                     ("enzymind_family_profiles.json", "enzymind_interpro_families.json"))


@lru_cache(maxsize=2)
def _profiles(versions):
    index = {}
    for path, *_ in versions:
        resource = json.loads(path.read_text(encoding="utf-8"))
        for item in resource["families"]:
            row = {"version": resource["version"], **item}
            if resource.get("entry_type") == "Family":
                row.update(scheme="InterPro", level=resource["level"],
                           source="https://www.ebi.ac.uk/interpro/entry/InterPro/" + item["id"] + "/")
            for profile in row["profiles"]:
                index.setdefault(profile, []).append(row)
    return index


def family_profiles():
    files = FAMILY_FILES
    if os.environ.get("ENZYME_MINER_LONGSEQ_RUN") not in {"R00", "G00", "M00", "R10"}:
        files = (*files, Path(__file__).with_name("enzymind_interpro_extensions.json"))
    return _profiles(tuple((path, stat.st_mtime_ns, stat.st_size)
                           for path in files for stat in [path.stat()]))


def observed_profiles(candidate, *, direct=False):
    records = [candidate, *(record for rows in (candidate.get("source_records") or {}).values() for record in rows)]
    for record in records:
        for field in ("pfam", "interpro", "pfam_full_domains"):
            if direct and field == "pfam_full_domains":
                continue
            for item in values(record.get(field)):
                if isinstance(item, dict):
                    item = [item.get(key) for key in ("profile", "pfam_accession", "interpro",
                                                       "interpro_accessions", "accession", "id")]
                yield from re.findall(r"\b(?:PF\d{5}|IPR\d{6})\b", str(item))


@lru_cache(maxsize=2)
def _external_profiles(path, modified):
    return json.loads(path.read_bytes())


def scanned_candidate(candidate):
    """Use a pinned, sequence-specific external scan on reopen or after a retry."""
    base = os.environ.get("ENZYME_MINER_LONGSEQ_OUTPUT")
    run = os.environ.get("ENZYME_MINER_LONGSEQ_RUN")
    if not base or run not in {"R11","G11","M11","R01"} or candidate.get("pfam_full_scan_status")!="outside_frozen_library":
        return candidate
    from .mining_pfam_cache import PFAM_RELEASE
    from .benchmarks import fingerprint
    path=Path(base)/"library/external/index.json"
    if not path.is_file() or not candidate.get("sequence"):
        return candidate
    sid=fingerprint(candidate["sequence"])
    if sid!=candidate.get("sequence_id"):
        return candidate
    record=_external_profiles(path,path.stat().st_mtime_ns).get(sid)
    if not record or record.get("version")!=PFAM_RELEASE or not record.get("receipt"):
        return candidate
    return dict(candidate,pfam_full_scan_status="hit" if record["hits"] else "no_hits",
                pfam_full_domains=record["hits"],pfam_external_receipt=record["receipt"])


def candidate_family(candidate, profiles=None):
    candidate=scanned_candidate(candidate)
    profiles = family_profiles() if profiles is None else profiles
    observed = set(observed_profiles(candidate))
    direct = set(observed_profiles(candidate, direct=True))
    grouped = {}
    intervals = {}
    if os.environ.get("ENZYME_MINER_LONGSEQ_RUN") not in {"R00", "G00", "M00"}:
        for hit in candidate.get("pfam_full_domains", ()) or ():
            if not isinstance(hit, dict):
                continue
            a, b = hit.get("start"), hit.get("end")
            if not (isinstance(a, int) and isinstance(b, int) and 1 <= a <= b <= candidate.get("length", b)):
                continue
            for profile in observed_profiles({"pfam_full_domains": [hit]}):
                intervals.setdefault(profile, set()).add((a, b))
    for profile in sorted(observed):
        for record in profiles.get(profile, ()):
            if record["scheme"] == "InterPro" and profile not in direct:
                continue  # a local Pfam fragment alone is not a whole-protein family annotation
            group = grouped.setdefault((record["scheme"], record["level"]), {})
            entry = group.setdefault(record["id"], {"id": record["id"], "name": record["name"], "evidence": []})
            source = {name: record[name] for name in ("version", "source")}
            evidence = {"profile": profile, **source}
            if profile in intervals:
                evidence["domain_intervals_1based"] = sorted(intervals[profile])
            if evidence not in entry["evidence"]:
                entry["evidence"].append(evidence)
    groups, confirmed, sources = [], [], []
    for (scheme, level), mapping in sorted(grouped.items(), key=lambda x: x[0][0] == "InterPro"):
        status = "confirmed" if len(mapping) == 1 else "ambiguous"
        group = {"scheme": scheme, "level": level, "status": status, "families": list(mapping.values())}
        groups.append(group)
        if status == "confirmed":
            confirmed.append(group)
        for family in mapping.values():
            for item in family["evidence"]:
                spans = ",".join(f"{a}–{b}" for a, b in item.get("domain_intervals_1based", ()))
                sources.append(f"{scheme}/{level} {family['id']} ({item['profile']}, {item['version']}) {item['source']}"
                               + (" 域位置 " + spans if spans else "")
                               + (" 待确定" if status == "ambiguous" else ""))
    first = confirmed[0] if confirmed else {}
    single = first["families"][0] if first else {}
    scan = candidate.get("pfam_full_scan_status")
    reason = "confirmed" if confirmed else "conflicting_families" if groups else "unmapped_domains" if observed or scan == "hit" else {
        "outside_frozen_library": "outside_frozen_library", "no_hits": "no_domain_hit"}.get(scan, "scan_unavailable")
    return {"family_scheme": first.get("scheme", ""), "family_level": first.get("level", ""), "family_id": single.get("id", ""),
            "family_name": single.get("name", ""), "family_version": single["evidence"][0]["version"] if single else "",
            "family_reason": reason, "family_source": "; ".join(sources) or ", ".join(sorted(observed)),
            "family_status": "confirmed" if confirmed else "ambiguous" if groups else "unknown",
            "family_display": "、".join(g["families"][0]["id"] for g in confirmed) or FAMILY_REASONS[reason],
            "family_groups": json.dumps(groups, ensure_ascii=False, separators=(",", ":"))}


def confirmed_groups(item):
    for group in json.loads(item.get("family_groups", "[]")):
        if group["status"] == "confirmed":
            yield (group["scheme"], group["level"]), group["families"][0]["id"]
    if "family_groups" not in item and item["family_status"] == "confirmed":
        yield (item["family_scheme"], item["family_level"]), item["family_id"]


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
    index = family_profiles()
    profiles = [candidate_family(candidates[key], index) for key in dict.fromkeys(ids)]
    groups = {}
    for item in profiles:
        for key, family in confirmed_groups(item):
            groups.setdefault(key, Counter())[family] += 1
    counts = next(iter(groups.values()), Counter()) if len(groups) <= 1 else Counter({
        f"{scheme} / {level} {family}": count for (scheme, level), group in groups.items() for family, count in group.items()})
    return {"sequences": len(profiles), "confirmed_sequences": sum(item["family_status"] == "confirmed" for item in profiles),
            "family_count": len(counts) if len(groups) <= 1 else None,
            "families": dict(sorted(counts.items())), "unknown": sum(item["family_status"] == "unknown" for item in profiles),
            "ambiguous": sum(item["family_status"] == "ambiguous" for item in profiles),
            **({"families_by_scheme": {f"{scheme} / {level}": dict(group) for (scheme, level), group in groups.items()}} if len(groups) > 1 else {})}


def cross_family(summary):
    groups = summary.get("families_by_scheme", {"single": summary["families"]})
    return any(len(group) >= 2 for group in groups.values())


def reference_family_groups(candidates, selection):
    groups = {}
    for reference in (selection or {}).get("proteins", ()):
        if candidate := candidates.get(reference.get("sequence_id")):
            family = candidate_family(candidate)
        elif reference.get("reference_sequence_check", {}).get("status") == "exact_sequence":
            family = candidate_family({"pfam": reference.get("reference_families", ())})
        else:
            continue
        for key, family_id in confirmed_groups(family):
            groups.setdefault(key, set()).add(family_id)
    return groups


def reference_family_relation(family, reference_groups):
    matches = [(key, identifier in reference_groups[key]) for key, identifier in confirmed_groups(family)
               if key in (reference_groups or {})]
    return "、".join((f"{scheme}/{level} " if len(matches) > 1 else "")
                    + ("同参考家族" if same else "已确认的参考家族之外") for (scheme, level), same in matches)


def candidate_scores(decision, method, key):
    observed = decision.get("trajectory_predictions", {}).get(TRACK[method], {})
    return {name: observed.get(name, {}).get(key, {}) for name in MODELS}


def scored(item):
    value = item.get("score")
    return type(value) in (int, float) and isfinite(value) and item.get("status", "ok") == "ok"


def valid_auxiliary(row):
    return (isinstance(row, dict) and row.get("status") == "ok" and
            row.get("source") in ("live", "archive", "receipt", "same_run_reuse") and scored(row))


def auxiliary_scores(decision):
    if decision.get("policy") != AUX_POLICY:
        return {}
    selected = set(decision.get("candidate_ids", ()))
    return {key: row["score"] for key, row in decision.get("auxiliary_predictions", {}).get("EZSpecificity", {}).items()
            if key in selected and valid_auxiliary(row)}


def scoring_models(decision):
    return PRIMARY if decision.get("policy") == AUX_POLICY else MODELS


def ranking_evidence(decision, method, key):
    scores = candidate_scores(decision, method, key)
    active = set(decision.get("participating_models", {}).get(method, ()))
    return [name for name in scoring_models(decision) if name in active and scored(scores[name])]


def decision_coverage(candidates, decision, method):
    sets = decision_sets(candidates, decision, method)
    columns = {name: set() for name in MODELS}
    for key in sets["D"]:
        for name, item in candidate_scores(decision, method, key).items():
            if scored(item):
                columns[name].add(key)
    top = [ranking_evidence(decision, method, key) for key in sets["T"]]
    return {"effective": {name: len(ids) for name, ids in columns.items()},
            "used": {name: sum(name in ranking_evidence(decision, method, key) for key in sets["D"]) for name in MODELS},
            "used_top": {name: sum(name in models for models in top) for name in MODELS},
            "common": len(set.intersection(*(columns[m] for m in scoring_models(decision)))), "top": len(top),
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


def compare_orders(overall, ids, ranking, k):
    if any(len(values) != len(set(values)) for values in (overall, ids, ranking)):
        raise ValueError("Duplicate sequence in ranking or decision pool")
    pool = set(ids)
    if not set(ranking) <= pool <= set(overall):
        raise ValueError("Joint and overall scopes do not match")
    filtered = [key for key in overall if key in pool]
    top = set(ranking[:k])
    return {"overall_in_d": filtered, "eligible": len(set(overall[:k]) & pool),
            "overlap": len(set(overall[:k]) & top), "same_pool": len(set(filtered[:k]) & top),
            "returned": len(top), "overall_returned": len(overall[:k])}


def decision_rows(candidates, decision, method, *, reference_groups=None, overall=()):
    sets = decision_sets(candidates, decision, method)
    positions = {key: rank for rank, key in enumerate(overall, 1)}
    track = decision.get(TRACK[method], {})
    aux = auxiliary_scores(decision)
    rows = []
    for position, key in enumerate(sets["T"], 1):
        candidate = candidates[key]
        family = candidate_family(candidate)
        used = ranking_evidence(decision, method, key)
        row = {"method": method, "rank": position, "overall_rank": positions.get(key), "sequence_id": key, **display_values(candidate),
               **family, "reference_family_relation": reference_family_relation(family, reference_groups),
               "participating_models": "; ".join(used), "participating_count": len(used),
               "ranking_basis": "仅 EzHit" if used == ["EzHit"] else "、".join(used), "rank_score": track.get("score", {}).get(key),
               "votes": track.get("votes", {}).get(key) if method in {"V5", "V6"} else None}
        if key in aux:
            row["EZSpecificity_aux_logit"] = aux[key]
        for name, item in model_details(decision, method, key):
            if name == "EZSpecificity":
                if decision.get("policy") != AUX_POLICY and scored(item):
                    row[name] = item["score"]
                    row[name + "_unit"] = item.get("unit")
                    row[name + "_source"] = item.get("source")
                continue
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
