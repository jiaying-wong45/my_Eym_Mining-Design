"""Post-run evaluation. Never import historical panels in a search worker."""

import csv, hashlib, json, math, os
from collections import Counter
from enzyme_miner.sources import ROOT, write_json, digest
from enzyme_miner.enzymind_p0_report import (
    family_counts,
    cross_family,
    candidate_family,
    confirmed_groups,
    reference_family_groups,
    reference_family_relation,
    scanned_candidate,
)
from enzyme_miner.enzymind_p2 import MODELS, validated_coverage
from tools.enzymind_longseq_baseline import OUT
from tools.enzymind_longseq_controls import artifact
from tools.enzymind_longseq_scenarios import SCENARIOS
from tools.enzymind_p0_workbench import REQUESTS


def read(path):
    return json.loads(path.read_bytes())


def csvfile(path, rows):
    if not rows:
        return
    keys = list(dict.fromkeys(k for row in rows for k in row))
    tmp = path.with_suffix(".csv.tmp")
    with tmp.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        for row in rows:
            w.writerow(
                {
                    k: (
                        json.dumps(v, ensure_ascii=False, separators=(",", ":"))
                        if isinstance(v, (dict, list, tuple))
                        else "'" + v
                        if isinstance(v, str) and v.startswith(("=", "+", "-", "@", "\t", "\r"))
                        else v
                    )
                    for k, v in row.items()
                }
            )
    tmp.replace(path)


def requests(out):
    rows = []
    for model in MODELS:
        for case in REQUESTS:
            path = out / "A/fixed" / case / (model + ".json")
            if path.exists():
                saved = read(path)
                for sid, r in saved["predictions"].items():
                    rows.append(
                        {
                            **r,
                            "cohort": "fixed",
                            "case": case,
                            "repeat": saved["repeat"].get(sid, {}).get("source"),
                        }
                    )
        path = out / "assays" / (model + "_batch.json")
        if path.exists():
            rows.extend({**r, "cohort": "assay", "case": r["accession"]} for r in read(path).values())
    for case in REQUESTS:
        f = out / "R11/workbench" / case / "p2.json"
        if f.is_file():
            rows.extend({**r, "cohort": "workbench", "case": case} for r in read(f)["rows"])
    seen = set()
    for r in rows:
        key = tuple(r[k] for k in ("cohort", "case", "task_id", "sequence_id", "model", "substrate_smiles"))
        if key in seen:
            raise ValueError("Duplicate prediction")
        seen.add(key)
        if r["status"] == "ok":
            v = validated_coverage(r["model"], r["sequence_id"], r["original_length"], r["residue_proof"])
            if any(r.get(k) != x for k, x in v.items()):
                raise ValueError("Coverage differs from encoder return")
            physical = (2 if r["model"] == "DLKcat" else 10) ** r["raw"]
            if r["unit"] != "s^-1" or not math.isclose(physical, r["kcat"], rel_tol=1e-10):
                raise ValueError("Unit mismatch")
        elif r.get("kcat") is not None:
            raise ValueError("Failed model must not report an estimate")
        r["new_inference"] = r.get("source") == "live"
    csvfile(out / "longseq.csv", rows)
    return rows


def scope_state(organism, taxon, taxa, names):
    if not organism or organism.casefold() in ("unknown", "undetermined"):
        return "unknown"
    if (taxon and str(taxon) in taxa) or organism in names:
        return "missing"
    # A genus alone cannot resolve a strain in the search universe.
    if any(organism.split()[0] == name.split()[0] for name in names if name):
        return "unknown"
    return "outside"


def cohorts(case, positive, ids, metadata=None):
    # Evaluate source metadata after search. The web entry does not restrict species.
    from enzyme_miner.enzymind_p0_panels import LI_RESULTS, read_library

    origin = {}
    taxons = {}
    meta = metadata or {}
    taxa = {row[1] for rows in meta.values() for row in rows}
    names = {row[2] for rows in meta.values() for row in rows if row[2]}
    if case == "C3":
        from tools.phase3_assay_labels import esterase
        from tools.benchmark_data_completion import ASSAYS
        from zipfile import ZipFile

        with ZipFile(ASSAYS) as z:
            origin = {
                r["sequence_sha256"]: r["species"] for r in esterase(z, None) if r.get("rhea") == "58149"
            }
    if case == "C4":
        lib, _ = read_library(LI_RESULTS / "frozen_inputs/protein_library.json.gz")
        origin = {sid: p["records"][0].get("organism", "") for sid, p in lib["proteins"].items()}
        taxons = {sid: p["records"][0].get("taxonomy_id", "") for sid, p in lib["proteins"].items()}
    counts = Counter()
    aliases = {}
    for k, v in positive.items():
        organism = origin.get(k, "")
        if k in ids:
            status = "in_library"
            if not organism and meta.get(k):
                organism = meta[k][0][2]
        else:
            status = scope_state(organism, taxons.get(k), taxa, names) if meta else "unknown"
        counts[status] += 1
        aliases[v["historic_accession"]] = [k, status, organism]
    return dict(
        in_library=counts["in_library"],
        in_scope_missing=counts["missing"],
        outside_scope=counts["outside"],
        scope_unknown=counts["unknown"],
        mapping=aliases,
        exact_local_records={v["historic_accession"]: meta[k] for k, v in positive.items() if k in meta},
    )


def families(pool, ids):
    result = family_counts(pool, ids)
    schemes = {}
    conflicts = Counter()
    for sid in set(ids):
        f = candidate_family(pool[sid])
        for (scheme, level), family in confirmed_groups(f):
            schemes.setdefault(scheme + "/" + level, Counter())[family] += 1
        for g in json.loads(f["family_groups"]):
            if g["status"] == "ambiguous":
                conflicts[g["scheme"] + "/" + g["level"]] += 1
    return dict(
        n=len(set(ids)),
        confirmed=result["confirmed_sequences"],
        unknown=result["unknown"],
        conflict_only=result["ambiguous"],
        conflict_groups=dict(conflicts),
        groups=schemes,
        cross=cross_family(result),
    )


def structures(pool, screen):
    status = Counter()
    pairs = Counter()
    qualified = 0
    refs = screen.get("references", [])
    for r in pool.values():
        src = r.get("coordinate_source")
        if not src:
            status["missing"] += 1
            continue
        if "AlphaFold 3" in str(src):
            raise ValueError("AF3 must be excluded")
        if src.get("partial") or src.get("coordinate_coverage", 0) < 1:
            status["partial"] += 1
        else:
            status["full"] += 1
        if not refs:
            continue
        if "structure_pairs" in r:
            pairs.update(p["status"] for p in r["structure_pairs"])
            qualified += sum(p.get("eligible") is True for p in r["structure_pairs"])
        elif r.get("structure_alignment"):
            pairs["aligned"] += 1
            qualified += int(r["structure_alignment"].get("eligible") is True)
        elif r.get("structure_status") == "alignment_failed":
            pairs["alignment_failed"] += 1
        elif r.get("structure_status") != "reference":
            pairs["pending"] += len(refs)
    done = pairs["aligned"] + pairs["below_fragment_minimum"]
    return dict(
        full=status["full"],
        partial=status["partial"],
        missing=status["missing"],
        references=len(refs),
        no_reference=len(pool) if not refs else 0,
        expected=sum(pairs.values()) - pairs["insufficient_common_coordinates"],
        completed=done,
        usable=pairs["aligned"],
        passes_alignment_thresholds=qualified,
        failed=pairs["alignment_failed"],
        pending=pairs["pending"],
        short=pairs["below_fragment_minimum"],
        insufficient=pairs["insufficient_common_coordinates"],
        status=screen.get("status"),
        af3=screen.get("af3"),
        sources_unavailable=sum(
            any(x.get("status") == "source_unavailable" for x in gap.get("lookup", {}).get("attempts", []))
            for gap in screen.get("structure_gaps", [])
        ),
    )


def matched_channels(pool, p, root, key):
    result = {}
    for name in ("annotation", "reaction_similarity", "homology", "ezhit"):
        state = read(root / name / key / "status.json")
        hit = {s for s, r in pool.items() if name in r["channels"]}
        result[name] = dict(
            status=state["status"],
            raw=state["candidate_count"],
            hits=len(hit),
            exclusive=sum(len(pool[s]["channels"]) == 1 for s in hit),
            positive=len(hit & p) if p is not None else None,
            seconds=round(state.get("elapsed_seconds", 0), 2),
            version=(state.get("database") or {}).get("version"),
        )
        if name == "ezhit":
            result[name].update(
                {
                    k: state.get(k)
                    for k in (
                        "evaluated",
                        "unevaluated",
                        "minimum_probability",
                        "prediction_executed",
                        "prediction_reused",
                    )
                }
            )
        if name == "annotation":
            result[name]["public_lookup"] = state.get("lookup")
            result[name]["scope"] = state.get("scope")
        if name == "homology":
            for source in ("MMseqs2", "Pfam/HMMER"):
                targets = {
                    s
                    for s in hit
                    if any(i.get("type") == source for i in pool[s]["channel_evidence"].get(name, ()))
                }
                result[name][source] = [len(targets), len(targets & p) if p is not None else None]
    return result


def distance(out, p, case, pool, refs, shortlist):
    from enzyme_miner.seeds import global_alignment
    from enzyme_miner.checkpoints import input_signature

    rows = [r for r in refs if r.get("sequence")]
    if not rows or not pool:
        return {}
    scope = input_signature(
        [list(pool), [r["sequence"] for r in rows], digest(ROOT / "enzyme_miner/seeds.py")]
    )
    cache = p / "reference_distances.json"
    if cache.exists() and read(cache).get("scope") == scope:
        values = read(cache)["values"]
    else:
        values = {}
        for sid, r in pool.items():
            fits = [
                dict(global_alignment(ref["sequence"], r["sequence"]), reference=ref["accession"])
                for ref in rows
                if ref["sequence"] != r["sequence"]
            ]
            if fits:
                values[sid] = max(fits, key=lambda i: i["identity"])
        write_json(cache, dict(scope=scope, values=values))
    unique = {sid for sid, r in pool.items() if "homology" not in r["channels"]}
    return dict(
        comparable=len(values),
        non_homology=len(unique),
        retained=len(unique & shortlist),
        minimum_max_identity=min(values.values(), key=lambda i: i["identity"], default=None),
        maximum_max_identity=max(values.values(), key=lambda i: i["identity"], default=None),
    )


def evaluate(out, run, case, library, metadata=None):
    control = run in {"R01", "R10"}
    src = "R00" if control else run
    folder = out / src / "workbench" / case
    trace = read(folder / "workbench.json")
    progress = read(folder / "progress.json")
    data = dict(
        case=case,
        run=run,
        request=trace["request"],
        task=trace.get("task_id"),
        actions=trace["actions"],
        state=trace.get("state"),
        issue=trace.get("issue"),
        original_auto=trace["actions"] == ["submitted_original_text_in_app"],
        path=folder.relative_to(ROOT).as_posix(),
    )
    if control:
        data.update(
            path=(out / run / case).relative_to(ROOT).as_posix(), state="retrieval_only", original_auto=None
        )
    subthreshold = (
        case in SCENARIOS
        and (folder / "verified_rankings.json").exists()
        and not (folder / "longseq_before.json").exists()
    )
    if not subthreshold and not (folder / "longseq_before.json").exists():
        data["state"] = progress.get("status", data["state"])
        return data
    os.environ["ENZYME_MINER_LONGSEQ_RUN"] = run
    os.environ["ENZYME_MINER_LONGSEQ_OUTPUT"] = str(out)
    saved = artifact(folder)
    path = out / run / case if control else saved
    meta = read(path / "control.json") if control else read(out / run / "config.json")
    key = read(saved / "resolved_reaction.json")["target"][0]
    if run.startswith("M"):
        key = next(d.name for d in (path / "ezhit").iterdir() if d.is_dir())
    reaction = read(saved / "reaction.json")
    decision = read(saved / "decision_ranking.json")
    u = {r["sequence_id"]: scanned_candidate(r) for r in read(path / "union.json")}
    ranking = read(path / "r7_ranking.json")
    ids = set(u)
    if subthreshold:
        m = read(folder / "result.json")["multichannel"]
        old = {"ids": m["p0_decision_input"]["candidate_ids"]}
        post = dict(
            ranking=m["overall_ranking"]["ranking"],
            reference_selection=m["reference_selection"],
            screening=m["screening"],
            candidates=m["union"],
        )
        data["state"] = decision.get("status", "partial")
    else:
        old = read(folder / "longseq_before.json")
        post = read(folder / "exports/candidate_overall_ranking.json")
    compare = not control or (
        meta["same_shortlist"] and set(r["sequence_id"] for r in post["candidates"]) == ids
    )
    sets = {"U": list(u), "R7": [r["sequence_id"] for r in ranking["shortlist"]]}
    if compare:
        sets.update(
            S=[r["sequence_id"] for r in post["ranking"]],
            D=decision["candidate_ids"],
            V6=decision["rankings"].get("V6", [])[:5],
            O=[r["sequence_id"] for r in post["ranking"][:5]],
        )
        if set(sets["D"]) != set(sets["R7"]) & set(sets["S"]) or old["ids"] != sets["D"]:
            raise ValueError("D does not equal S intersect R7")
    data.update(
        database=meta["database"]["version"],
        sequences=len(library),
        species="工作台无限定，固定四菌株本地库及原公开通道",
        budget=ranking["requested_shortlist_k"],
        union_digest=hashlib.sha256("".join(sorted(ids)).encode()).hexdigest(),
        shortlist_digest=hashlib.sha256("".join(sets["R7"]).encode()).hexdigest(),
        equation=reaction.get("equation"),
        direction=reaction.get("direction"),
        rhea_direction=reaction.get("rhea_direction"),
        confirmation=trace.get("confirmed_reaction"),
        reaction_smiles=reaction.get("smiles"),
        substrate=reaction.get("substrate_smiles"),
        outside_U=len(ids - library),
        seconds=round(
            meta["elapsed"]
            if control
            else (
                read(folder / "timing.json").get("seconds")
                if (folder / "timing.json").exists()
                else progress.get("finished", progress["started"]) - progress["started"]
            ),
            2,
        ),
        downstream="R00 同池固定证据对照" if compare and control else "未计算" if control else "工作台",
        **{k: len(v) for k, v in sets.items()},
    )
    positive = None
    if case in REQUESTS:
        from tools.enzymind_p0_open import labels_for

        labels = labels_for(case, reaction)
        if not labels:
            raise ValueError("No matching historical task")
        positives = {k: r for k, r in labels.items() if r["historic_status"] == "detected"}
        positive = set(positives)
        data.update(
            cohorts(case, positives, library, metadata),
            positive=len(positive),
            recalled_local=len(positive & library & ids),
            recalled_external=len((positive & ids) - library),
            **{k + "_positive": len(positive & set(v)) for k, v in sets.items()},
        )
        ez = read(path / "ezhit" / key / "scores.json")
        data.update(
            excluded={
                positives[k]["historic_accession"]: dict(
                    first_loss=next(
                        (s for s in ("U", "S", "R7", "D", "V6") if s in sets and k not in sets[s]), None
                    ),
                    ezhit=ez.get(k, {}).get("probability"),
                )
                for k in sorted(positive & library)
            },
            cross_positive={s: families(u, set(v) & positive)["cross"] for s, v in sets.items()},
        )
    data["channels"] = matched_channels(u, positive, path, key)
    data["family"] = {k: families(u, v) for k, v in sets.items() if k != "S" and k != "R7"}
    data["scans"] = Counter(r.get("pfam_full_scan_status") for r in u.values())
    data["refs"] = len(post["reference_selection"].get("proteins", ()))
    if compare:
        refs = reference_family_groups(u, post["reference_selection"])
        data["top"] = {
            name: [
                dict(
                    accession=u[k]["accession"],
                    sequence_id=k,
                    family=(fam := candidate_family(u[k]))["family_display"],
                    reference=reference_family_relation(fam, refs),
                )
                for k in sets[name]
            ]
            for name in ("V6", "O")
        }
    if not control:
        data["structure"] = structures(u, post["screening"])
        data["source_retry"] = Counter(
            a.get("status")
            for gap in post["screening"].get("structure_gaps", [])
            for a in gap.get("lookup", {}).get("attempts", [])
            if a.get("previous_status") == "source_unavailable"
        )
        predictions = decision.get("model_predictions", {}).get("EnzymeCAGE", {})
        data["cage"] = Counter(item["status"] for item in predictions.values())
        data["cage_sources"] = Counter(
            item.get("source", "unknown") for item in predictions.values() if item["status"] == "ok"
        )
        data["exports"] = read(folder / "verified_rankings.json")["V6"]["check"]
        ui = read(folder / "p2.json") if (folder / "p2.json").exists() else {}
        data["kcat_reopened"] = (
            all(ui.get(k) for k in ("unchanged", "reopened", "export"))
            and ui.get("file_hashes") == old.get("files")
            and ui.get("rank_hash") == old.get("ranks")
        )
        if ui:
            substrates = {item["substrate_smiles"] for item in ui["rows"]}
            if len(substrates) != 1 or set(ui["ids"]) != set(sets["D"]) or ui["task"] != trace["task_id"]:
                raise ValueError("Mismatched workbench P2 task or substrate")
            data["substrate"] = substrates.pop()
            data["kcat_status"] = Counter(item["status"] for item in ui["rows"])
        if case in SCENARIOS:
            from tools.enzymind_p0_acceptance import same_directed_assay
            from enzyme_miner.multichannel import drfp_path, agent_options

            idx = read(drfp_path(agent_options(path, False)))
            (item,) = [r for r in idx["reactions"] if r["rhea"] == SCENARIOS[case][1]]
            data["directed_match"] = same_directed_assay(reaction.get("smiles"), item["reaction_smiles"])
            if case == "distance":
                data["distance"] = distance(
                    out, path, case, u, read(saved / "reference_evidence.json")[2], set(sets["S"])
                )
    return data


def cases(out):
    from enzyme_miner.mining_frozen import CURRENT_LIBRARY
    from enzyme_miner.ezhit_full_worker import read_library

    metadata = {
        sid: [
            (r["accession"], str(r.get("taxonomy_id", "")), r.get("organism", ""), r.get("ec", ""))
            for r in protein["records"]
        ]
        for sid, protein in read_library(CURRENT_LIBRARY)[0]["proteins"].items()
    }
    library = set(metadata)
    data = []
    for run in ("R00", "R01", "R10", "R11", "G00", "G11", "M00", "M11"):
        for case in REQUESTS if run.startswith("R") else SCENARIOS:
            check = (
                out / run / case / "control.json"
                if run in {"R01", "R10"}
                else out / run / "workbench" / case / "workbench.json"
            )
            if check.is_file():
                row = evaluate(out, run, case, library, metadata)
                data.append(row)
                print(
                    run,
                    case,
                    row.get("state"),
                    row.get("U"),
                    row.get("D_positive"),
                    str(row.get("structure", ""))[:100],
                    flush=True,
                )
    csvfile(out / "cases.csv", data)
    return data


def summary(out, results, data, stages):
    from tools.enzymind_longseq_assays import metrics

    by = {(r["run"], r["case"]): r for r in data}
    blocked = [k for k, v in stages.items() if v["status"] != "executed"]

    def group(run):
        return [r for r in data if r["run"] == run and r.get("U") is not None]

    old, new = group("R00"), group("R11")
    pre = read(out / "A/preflight.json") if (out / "A/preflight.json").exists() else {}
    lines = [
        "# EnzyMind 长序列与五项 P0 联调",
        "",
        "原反应工作台及按需预测。R00 为旧库基线，R11 为修复版。R01、R10 只重跑检索与 R7，U 和短名单一致时附上 R00 固定下游对照。原权重、阈值、排名预算不变。",
        "",
        "## 长序列",
        "",
        "按请求计数。固定回归、实测底物与工作台分开标注来源。分窗仅指所有必需分支的实际覆盖均已核验。",
        "",
        "|模型|真实请求|整链|全位置分窗|裁剪|长度未完成|缺结构|其他阻塞|工作台成功/请求|",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    total = Counter()
    details = []
    for model in MODELS:
        rows = [r for r in results if r["model"] == model]
        ui = [r for r in rows if r["cohort"] == "workbench"]
        counts = Counter((r["method"] if r["status"] == "ok" else r["status"]) for r in rows)
        length = sum(
            1
            for r in rows
            if r["status"] != "ok"
            and ("protein_length" in str(r.get("reason")) or r["status"] == "incomplete_input")
        )
        other = (
            len(rows)
            - sum(counts[x] for x in ("whole", "residue_windows", "truncated", "structure_missing"))
            - length
        )
        name = model + (" 项目复现版" if model == "DEKP" else "")
        lines.append(
            f"|{name}|{len(rows)}|{counts['whole']}|{counts['residue_windows']}|{counts['truncated']}|{length}|{counts['structure_missing']}|{other}|{sum(r['status'] == 'ok' for r in ui)}/{len(ui)}|"
        )
        fixed = [r for r in rows if r["cohort"] == "fixed"]
        assays = [r for r in rows if r["cohort"] == "assay"]
        short = [r for r in fixed if r.get("raw_abs") is not None]
        total.update(counts)
        if (
            len(fixed) != 39
            or not all(
                any(a < r["original_length"] <= b and r["status"] == "ok" for r in assays)
                for a, b in ((1000, 2510), (2510, 100000))
            )
            or length
            or other
            or counts["truncated"]
        ):
            blocked.append("longseq")
        if not ui or len(ui) != sum(r["D"] for r in new):
            blocked.append("workbench")
        if short:
            details.append(
                f"{model} 短链同版本 {len(short)} 条，最大原值绝对差 {max(r['raw_abs'] for r in short):.4g}，物理值绝对差 {max(r['physical_abs'] for r in short):.4g} s⁻¹。"
            )
    lines += [
        "",
        f"按本轮各任务首次提交计，新路径实推 {sum(r['new_inference'] for r in results)}，已有回执或缓存 {sum(r.get('source') in ('exact_cache', 'receipt') for r in results)}，固定池反序复用 {sum(r.get('repeat') == 'exact_cache' for r in results)}。"
        + " ".join(details),
    ]
    legacy_paths = [out / "assays" / (m + "_legacy.json") for m in MODELS]
    if all(p.exists() for p in legacy_paths):
        legacy = [v for p in legacy_paths for v in read(p).values()]
        lines.append(
            f"另有旧方法对照 {len(legacy)} 个请求，其中本轮实推 {sum(v.get('source') == 'live' for v in legacy)} 个。仅用于误差比较，不计入上表。"
        )
    if pre:
        lines += [
            "",
            f"四个长度区间 ≤1000、1001–1022、1023–2510、>2510 的条数依次为 {pre['distribution']}。全库 {sum(pre['distribution'][1:])} 条长链通过坐标预检，共 {pre['windows']} 窗。",
        ]
    probe = out / "A/encoder_probe.json"
    if probe.exists():
        d = read(probe)
        lines.append(
            f"实测 3-mer 与 ProtT5 编码长度 {d['lengths']}。单窗差 {d['single_window_delta']:.4g}，中段差 {d['hidden_middle_delta']:.5g}。无配对底物仅验编码。"
        )
    f4 = next(
        (
            r
            for r in results
            if r["cohort"] == "fixed"
            and r["model"] == "UniKP"
            and r["accession"] == "F4GY55"
            and r["status"] == "ok"
        ),
        None,
    )
    if f4:
        b = f4["residue_proof"]["branches"]
        lines.append(
            f"F4GY55 原版只读 1000 位，整链读入 {f4['encoded_length']} 位。对照窗 {b['control']['spans']}，最大表示差 {b['ProtT5']['max_embedding_abs']:.5g}，分窗减整链 log₁₀ 差 {b['control']['raw_difference']:.5g}。"
        )
    missing = sorted(set(r["accession"] for r in results if r["status"] == "structure_missing"))
    lines += [
        "",
        f"缺精确全链的 DEKP 候选为 {', '.join(missing) or '无'}。超过 2510 位时保留完整结构图，在固定位置嵌入上分窗后恢复全长特征，属实验扩展，跨窗序列上下文受限。",
        "",
        "同一实测记录上比较 log₁₀(kcat / s⁻¹)。来自 DEKP 训练资料，存在重叠，仅做工程对照。旧版 DEKP 无法处理 2511 位的 P49327，其 6 条分窗结果没有旧版配对，不进入误差比较。",
        "",
        "|模型|记录数|旧 MAE / RMSE / ρ|新 MAE / RMSE / ρ|",
        "|---|---:|---|---|",
    ]
    for m in MODELS:
        try:
            result = metrics(out, m)
        except FileNotFoundError:
            result = None
        if result:
            n, a, b = result
            fmt = lambda v: " / ".join(f"{x:.4f}" for x in v)
            lines.append(f"|{m}|{n}|{fmt(a)}|{fmt(b)}|")
        else:
            blocked.append("longseq")
    lines += [
        "",
        "## 同条件对照",
        "",
        "|项目|修复前|修复后|分母或范围|结论与剩余问题|",
        "|---|---|---|---|---|",
    ]

    def stats(rows):
        if len(rows) != 4:
            return [""] * 4
        total = lambda k: sum(r[k] for r in rows)
        st = lambda k: sum(r["structure"][k] for r in rows)
        fam = lambda k: sum(r["family"]["U"][k] for r in rows)
        return [
            f"{total('in_library')}/{total('positive')}，可判范围内 {total('in_library')}/{total('in_library') + total('in_scope_missing')}，可查 {rows[0]['sequences']}",
            f"{total('recalled_local')}/{total('in_library')}，{total('U_positive')}/{total('positive')}，D {total('D_positive')}",
            f"全坐标 {st('full')}/{total('U')}，局部 {st('partial')}，缺 {st('missing')}，完成 {st('completed')}/{st('expected')}，有效 {st('usable')}",
            f"{fam('confirmed')} / {fam('unknown')} / {fam('conflict_only')}，跨家族阳性 {sum(r['cross_positive']['U'] for r in rows)} 例",
        ]

    before, after = stats(old), stats(new)
    fixed = [r for r in results if r["cohort"] == "fixed"]
    full = sum(r["status"] == "ok" for r in fixed)
    rescued = sum(
        r["status"] == "ok" and r["model"] == "DEKP" and r["accession"] in ("F4GY55", "WP_011265937.1")
        for r in fixed
    )
    lines.append(
        f"|A 全长 / 裁剪 / 长度未完成|114 / 1 / 0|{full} / {sum(r['status'] == 'truncated' for r in fixed)} / {sum(r['status'] == 'incomplete_input' for r in fixed)}|固定 {len(fixed)}/117|覆盖不代表精度改善|"
    )
    notes = [
        "范围外和信息不足见 cases.csv。映射或索引修复完成，覆盖增益未证实",
        "仅比较两库共同阳性，不降低 EzHit 0.5 阈值",
        f"DEKP 补回 {rescued}/2。全坐标按质量筛选后覆盖 100% 计，完成含低于最小片段长度，未计自身",
        "不同体系分组计数。冲突列仅列没有其他已确认归属的序列",
    ]
    for i, name in enumerate(("范围内在库", "库内 / 总召回 / D", "结构与配对", "已确认 / 未知 / 冲突")):
        lines.append(f"|P0-{i + 1} {name}|{before[i]}|{after[i]}|C1–C4|{notes[i]}|")

    def g(run):
        return "、".join(
            ("自动" if r.get("original_auto") else "确认") if r.get("directed_match") else "未核验"
            for r in (by.get((run, c), {}) for c in SCENARIOS)
        )

    lines += [
        f"|P0-5 反应 / 远缘 / 无参考|{g('G00')}|{g('G11')}|3 条原句|开发样本，见下表。屏蔽对照 M00/M11 单列在 CSV，不能据此宣称泛化提高|",
        "",
        "## 工作台",
        "",
        "|案例|原句或确认|在库阳性/全部|U / S / D|U / D 阳性|V6 前五阳性|综合前五阳性|完成/应比对|V6 / 综合前五家族|重开与下载|",
        "|---|---|---|---|---|---|---|---|---|---|",
    ]
    for c in (*REQUESTS, *SCENARIOS):
        label = {
            "new": "新反应 · 棉子糖",
            "distance": "远缘 · 乳糖",
            "no_reference": "无参考测试 · 蔗糖",
        }.get(c, c)
        r = by.get(("R11" if c in REQUESTS else "G11", c), {})
        if not r.get("U"):
            blocked.append("retrieval" if c in REQUESTS else "generalization")
            lines.append(f"|{c}|{r.get('state', '待运行')}|||||||||")
            continue
        if c in SCENARIOS and not r.get("directed_match"):
            blocked.append("generalization")
        s = r["structure"]
        sets = lambda t: (
            "、".join(
                f"{k} " + ",".join(f"{id}×{n}" for id, n in v.items())
                for k, v in r["family"][t]["groups"].items()
            )
            or "未确认"
        )
        flag = "原句自动" if r["original_auto"] else "补充或确认"
        if not r["refs"]:
            flag += "，无参考"
        elif c in SCENARIOS:
            flag += f"，取得 {r['refs']} 条参考"
        if r["state"] == "insufficient_candidates":
            flag += "，联合榜不足"
            blocked.append("generalization")
        if r["state"] == "structure_pending":
            flag += "，结构待补"
            blocked.append("structure")
        hits = lambda a, b: f"{r[a]}/{r[b]}" if a in r else ""
        exports = (
            "三项通过"
            if r["kcat_reopened"]
            else "两榜导出"
            if r["exports"].get("download") and r["exports"].get("original_download")
            else "仅综合榜通过"
            if r["exports"].get("original_download")
            else "待核对"
        )
        lines.append(
            f"|{label}|{flag}|{hits('in_library', 'positive')}|{r['U']}/{r['S']}/{r['D']}|{hits('U_positive', 'D_positive')}|{r.get('V6_positive', '')}|{r.get('O_positive', '')}|{s['completed']}/{s['expected']} |{sets('V6')} / {sets('O')}|{exports}|"
        )
    if len(new) == 4:
        lines += [
            "",
            f"范围外 {sum(r['outside_scope'] for r in new)}，物种不明 {sum(r['scope_unknown'] for r in new)}。EnzymeCAGE 有效输出 {sum(r['cage']['ok'] for r in new)}/{sum(r['D'] for r in new)}。不据结构命中推断口袋可用。",
        ]
        sources = sum((r["cage_sources"] for r in new), Counter())
        native = 0
        for receipt in (out / "R11/workbench/models").glob("*/native/EnzymeCAGE/*/result/receipt.json"):
            obj = read(receipt)
            if obj["response_sha256"] != digest(receipt.with_name("response.json")) or not obj[
                "request_id"
            ].startswith(receipt.parent.parent.name):
                raise ValueError("Unverified EnzymeCAGE result")
            native += sum(v.get("native_protein_features", 0) for v in obj["inputs"])
        lines.append(
            f"EnzymeCAGE 本轮工作台实推成功 {sources['live']} 条，其他已核验来源 {sum(sources.values()) - sources['live']} 条，原生口袋特征新生成 {native} 份。"
        )
        for r in new:
            misses = ", ".join(
                f"{a} {v['ezhit']:.6g}"
                for a, v in r["excluded"].items()
                if v["first_loss"] == "U" and v["ezhit"] is not None
            )
            if misses:
                lines.append(f"{r['case']} 在库未召回 {misses}。")
    if by.get(("G11", "no_reference"), {}).get("refs", 1) > 0 or not by.get(("G11", "distance"), {}).get(
        "distance"
    ):
        blocked.append("generalization")
    if missing:
        blocked.append("structure")
    tests = out / "tests.json"
    if tests.exists():
        lines += ["", f"回归测试通过 {read(tests)['passed']} 项。"]
    if len(new) == len(old) == 4:
        paired = sum(
            all(
                by.get((run, c), {}).get("union_digest") == by[("R00", c)]["union_digest"]
                for run in ("R01", "R10", "R11")
            )
            for c in REQUESTS
        )
        lines.extend(
            ["", f"四组检索候选完全一致 {paired}/4 例。工作台未指定物种，范围外按本地四菌株库统计。"]
        )
        failed = sum(r["structure"]["failed"] for r in new)
        unavailable = sum(r["structure"]["sources_unavailable"] for r in new)
        short = sum(r["structure"]["short"] for r in new)
        qualified = sum(r["structure"]["passes_alignment_thresholds"] for r in new)
        insufficient = sum(r["structure"]["insufficient"] for r in new)
        lines.append(
            f"比对执行失败 {failed} 对，片段过短 {short} 对，共有坐标不足 {insufficient} 对，达到原比对阈值 {qualified} 对。缺项中 {unavailable} 条至少有一个来源访问失败。禁止使用 AF3。"
        )
        responses = sum((r["source_retry"] for r in new), Counter())
        if responses:
            lines.append(
                f"对临时访问失败的来源定向复查 {sum(responses.values())} 次，确认为无记录 {responses['no_records']} 次。缺坐标含现有模型不符合质量要求的情况。"
            )
        if failed or unavailable or any(r["structure"]["pending"] for r in new):
            blocked.append("structure")
        for row in new:
            if not row["kcat_reopened"]:
                blocked.append("workbench")
            if sum(row["scans"].get(k, 0) for k in ("hit", "no_hits")) != row["U"]:
                blocked.append("family")
        auto = [r["case"] for r in new if r["original_auto"] and r["family"]["V6"]["cross"]]
        checked = [r["case"] for r in new if not r["original_auto"] and r["family"]["V6"]["cross"]]
        lines.append(
            f"C1–C4 的 V6 前五跨家族，原句自动 {', '.join(auto) or '无'}，确认后 {', '.join(checked) or '无'}。前五命中不同家族阳性的案例 {sum(r['cross_positive']['V6'] for r in new)}/4。"
        )
        for r in new:
            omitted = [k for k, entry in r["excluded"].items() if entry["first_loss"] == "V6"]
            if omitted:
                lines.append(f"{r['case']} 的 {', '.join(omitted)} 已进入 D，在排序阶段未进入 V6 前五。")
        if not by["R11", "C2"]["refs"]:
            lines.append("C2 无可用参考。独立检索继续执行，未用其他候选代替参考。")
        rows = by["R11", "C4"].get("exact_local_records", {})
        if any(rec[0] == "Q79VE5" and rec[3] == "2.6.1.42" for rec in rows.get("H7C6A4", ())):
            lines.append(
                "C4 的 H7C6A4 与 Q79VE5 对应同一全长序列，本地注释 EC 2.6.1.42 与目标 EC 2.6.1.2 不同。"
            )
        lines.append("工作台的多底物请求只在原句声明、反应物身份与本地 Rhea–ChEBI 结构一致时自动确定目标。")
    library_path = out / "library/snapshot.json"
    if library_path.is_file():
        lib = read(library_path)
        lines.extend(
            [
                "",
                f"UniProt {lib['receipts'][0]['release']} 共 {sum(p['pages'] for p in lib['receipts'])} 页、{len(lib['records'])} 条主记录和 {sum(len(p['secondary']) for p in lib['records'].values())} 条次级号关联。快照 {digest(library_path)[:12]}。",
            ]
        )
    if (out / "library/external/index.json").is_file():
        lines.append(
            f"按全长序列补扫库外蛋白 {len(read(out / 'library/external/index.json'))} 条。家族依据保留体系、层级、版本和区间，冲突不强行归属。"
        )
    if any(k[0] == "G11" for k in by):
        lines.extend(
            [
                "",
                "三个公开反应均参与本轮开发，无独立泛化样本或命中标签。旧版经界面补入结构式的记录计为人工补充。",
            ]
        )
        blocked.append("generalization")
        distance_info = by.get(("G11", "distance"), {}).get("distance") or {}
        if distance_info.get("minimum_max_identity"):
            low = distance_info["minimum_max_identity"]
            lines.append(
                f"远缘场景可比 {distance_info['comparable']} 条，非同源通道独有 {distance_info['non_homology']} 条，筛选保留 {distance_info['retained']} 条。对全部参考的最大一致率取最小值为 {low['identity']:.4f}，参考和候选覆盖率分别为 {low['seed_coverage']:.2%} 和 {low['candidate_coverage']:.2%}。未另设远缘阈值。"
            )
        else:
            lines.append("远缘场景缺少可比参考或候选，一致率留空。")
        ref = by.get(("G11", "no_reference"), {}).get("refs")
        if ref:
            lines.append(f"蔗糖原句自动取得 {ref} 个参考，不能算真正无参考。")
        elif ref == 0:
            lines.append("蔗糖原句在全部允许来源均未取得可用参考。")
        masks = [by.get((run, "new"), {}) for run in ("M00", "M11")]
        if all("U" in item for item in masks):
            lines.append(
                f"屏蔽直接映射与参考后的候选数为 {masks[0]['U']} → {masks[1]['U']}，状态为 {masks[0]['state']} → {masks[1]['state']}。"
            )
    steps = sorted(set(blocked))
    lines += [
        "",
        "## 复跑",
        "",
        "阶段仍有缺口 " + ", ".join(steps) if steps else "所有执行阶段通过。",
        "保留原模型、四菌株库与评分规则。补入精确全链坐标后复跑结构和工作台，缺少独立验证集时，重复运行相同案例不能证明泛化。",
        "",
        "```powershell",
        f"python -m tools.run_enzymind_longseq_p0 --stage all --output {out.relative_to(ROOT).as_posix()} --resume",
        *[
            f"python -m tools.run_enzymind_longseq_p0 --stage {stage} --output {out.relative_to(ROOT).as_posix()} --resume"
            for stage in steps
        ],
        "```",
    ]
    (out / "SUMMARY.md").write_text("\n".join(lines) + "\n", encoding="utf8")
    return steps


if __name__ == "__main__":
    requests(OUT)
    cases(OUT)
