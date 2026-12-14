"""Compare user-selected positions using the structures already cited by a result."""

from concurrent.futures import ThreadPoolExecutor, as_completed
from functools import lru_cache
from pathlib import Path
import re
from tempfile import TemporaryDirectory
from threading import Lock

from . import structure_cache
from .checkpoints import Checkpoints
from .sources import QUERY_ONLY, RAW, ROOT, digest
from .structures import (
    EXPERIMENTAL_PDB, Coordinates, af3_coordinates, aligner_path, alphafold_model, compare_fragments, compare_pair,
    coordinate_mapping, find_coordinates, match_chain, parse_pdb_chains, pdb_model, protein_ids, public_payload,
    read_pdb_chains, swiss_repository, write_chain,
)

AMINO_ACID_NAMES = dict(zip(
    "ACDEFGHIKLMNPQRSTVWY",
    ("丙氨酸", "半胱氨酸", "天冬氨酸", "谷氨酸", "苯丙氨酸", "甘氨酸", "组氨酸", "异亮氨酸", "赖氨酸",
     "亮氨酸", "甲硫氨酸", "天冬酰胺", "脯氨酸", "谷氨酰胺", "精氨酸", "丝氨酸", "苏氨酸", "缬氨酸",
     "色氨酸", "酪氨酸"), strict=True,
))


def chinese_site_evidence(site):
    """Explain supported experimental outcomes while keeping the original text available."""
    evidence = site["evidence"]
    original = site.get("evidence_text") or evidence
    text = original.casefold()
    source = AMINO_ACID_NAMES.get(site.get("reference"))
    target = AMINO_ACID_NAMES.get(site.get("reported_residue") or site.get("adverse"))
    change = f"第 {site['position']} 位由{source}换成{target}后" if source and target else "该位点被替换后"
    if re.search(r"\bno loss of (?:catalytic )?activity|\bnot abolish\w* (?:catalytic )?activity", text):
        return f"{change}，实验未观察到活性丧失。"
    if re.search(r"loss of (?:catalytic )?activity|abolish\w* (?:catalytic )?activity|\bno detectable activity\b", text):
        return f"{change}，实验记录活性丧失。"
    if "inhibition by product" in text or "product inhibition" in text:
        percentage = re.search(r"(\d+(?:\.\d+)?)%", text)
        change = f"约 {percentage[1]}%" if percentage else ""
        if "increas" in text:
            result = f"替换后产物抑制增强{change}。"
        elif "decreas" in text:
            result = f"替换后产物抑制减弱{change}。"
        else:
            result = "实验报告替换后产物抑制发生改变。"
        return result + ("底物亲和力未见变化。" if "no effect on substrate affinity" in text else "")
    if decrease := re.search(r"(\d+(?:\.\d+)?)-fold decrease in (?:catalytic )?activity", text):
        return f"替换后催化活性降至原来的约 1/{decrease[1]}。"
    for patterns, summary in (
        (("thermal stability", "thermostability", "melting temperature"), "实验考察了该位点替换对热稳定性的影响。"),
        (("solubility", "soluble expression"), "实验考察了该位点替换对可溶表达的影响。"),
        (("catalytic activity", "enzyme activity", "kinetic"), "实验报告该位点与酶活性或动力学有关。"),
        (("substrate affinity", "substrate binding"), "实验报告该位点与底物结合有关。"),
    ):
        if any(term in text for term in patterns):
            return summary
    if re.search(r"[\u4e00-\u9fff]", evidence):
        return evidence.split("。")[0] + "。"
    return "已记录该位点的文献依据，具体实验条件和结论见原文。"


def saved_references(mining):
    submitted = (mining.get("submitted_reference_review") or {}).get("examples", ())
    references = {row["accession"]: row for row in [*submitted, *mining.get("site_inspection_references", ())]}
    if folder := mining.get("artifact_directory"):
        path = (ROOT / folder).resolve()
        if path.is_relative_to(ROOT):
            from .multichannel import REFERENCE_EVIDENCE_VERSION

            checkpoint = Checkpoints(path)
            cached = (checkpoint.load("reference_evidence", identity=REFERENCE_EVIDENCE_VERSION)
                      or checkpoint.load("reference_evidence"))
            if cached:
                references.update({row["accession"]: row for row in cached[2]})
    return references


def recorded_chain(chains, source):
    return {key: atoms for key, atoms in chains.items() if (key.strip() or "空白链") == source.get("chain")}


def original_alphafold(sequence, source):
    name = source.get("file") or ""
    if not re.fullmatch(rf"{re.escape(source['id'])}-model_v\d+\.pdb", name):
        return None
    urls = [f"https://{domain}/files/{name}" for domain in ("alphafold.ebi.ac.uk", "www.alphafold.ebi.ac.uk")]
    stored = public_payload(name, urls, "AlphaFold DB CC BY 4.0", QUERY_ONLY, "text/plain", checksum=source["sha256"])
    if stored:
        chains = parse_pdb_chains(stored[0].decode("ascii", errors="replace").splitlines())
        return match_chain(recorded_chain(chains, source), sequence, source, predicted=True, allow_partial=True)
    return None


def original_local_model(sequence, source):
    path = (RAW / (source.get("file") or "")).resolve()
    if not path.is_relative_to(RAW.resolve()) or not path.is_file() or digest(path) != source["sha256"]:
        return None
    start, stop = (source["residue_start"], source["residue_end"]) if source.get("partial") else (1, len(sequence))
    predicted = source["type"].startswith("ESMFold")
    model = match_chain(recorded_chain(read_pdb_chains(path), source), sequence[start - 1:stop], source, predicted)
    if model and len(model.positions) / len(sequence) == source.get("coordinate_coverage"):
        return Coordinates(model.residues, source, tuple(start + position - 1 for position in model.positions))
    return None


def recorded_model(protein, source):
    """Return authenticated original coordinates, or a separately labelled current version."""
    if not source.get("sha256"):
        return None, False
    kind, identifier, sequence = source.get("type") or "", source.get("id") or "", protein["sequence"]
    if model := structure_cache.load_model(sequence, source):
        return model, False

    def use_original(model):
        fields = ("sha256", "chain", "residue_mapping", "coordinate_coverage", "residue_start", "residue_end")
        if model and all(key not in source or model.source.get(key) == source[key] for key in fields):
            return Coordinates(model.residues, source, model.positions)
        return None

    def use_revision(model):
        if (model and model.source.get("sha256") != source["sha256"]
                and model.source.get("chain") == source.get("chain")
                and model.source.get("id") == source.get("id")):
            return model, True
        return None, False

    if kind == EXPERIMENTAL_PDB and re.fullmatch(r"[0-9][A-Z0-9]{3}", identifier.upper()):
        mapped = (source.get("residue_mapping") or {}).get("method") == "PDBe SIFTS"
        xrefs = {"accessions": protein_ids(protein)} if mapped else {}
        if model := use_original(pdb_model(identifier.upper(), sequence, QUERY_ONLY, recorded_source=source, **xrefs)):
            return model, False
        return use_revision(pdb_model(identifier.upper(), sequence, QUERY_ONLY, **xrefs))
    if kind == "AlphaFold DB 预测结构" and (match := re.fullmatch(r"AF-([A-Z0-9]+)-F\d+", identifier)):
        if model := use_original(original_alphafold(sequence, source)):
            return model, False
        current = alphafold_model(match[1], sequence, QUERY_ONLY, prefer_online=True)
        if current:
            previous = re.search(r"_v(\d+)\.pdb$", source.get("file") or "")
            latest = re.search(r"_v(\d+)\.pdb$", current.source["file"])
            if previous and latest and int(latest[1]) < int(previous[1]):
                return None, False
        return use_revision(current)
    if kind == "AlphaFold 3 本地预测":
        current = af3_coordinates(sequence)
        return (model, False) if (model := use_original(current)) else use_revision(current)
    if kind.startswith(("ESMFold", "PDBFixer/OpenMM", "SWISS-MODEL")):
        model = original_local_model(sequence, source)
        if not model and kind == "SWISS-MODEL 仓库同源模型":
            model = swiss_repository(protein, False)
        return use_original(model), False
    return None, False


def align_sites(engine, reference, candidate, ref_model, cand_model):
    available_ref = set(ref_model.positions)
    with TemporaryDirectory() as folder:
        path = Path(folder) / "pair"
        if ref_model.source.get("partial") or cand_model.source.get("partial"):
            alignment, ref_model, cand_model = compare_fragments(
                engine, path, ref_model, cand_model, reference["sequence"], candidate["sequence"], detailed=True,
            )
        else:
            ref_path, cand_path = path.with_suffix(".ref.pdb"), path.with_suffix(".candidate.pdb")
            write_chain(ref_path, ref_model)
            write_chain(cand_path, cand_model)
            alignment = compare_pair(engine, ref_path, cand_path, len(reference["sequence"]), len(candidate["sequence"]),
                                     detailed=True)
    mapping = coordinate_mapping(alignment.get("alignment_columns"), ref_model, cand_model) if alignment else {}
    return available_ref, mapping


def site_observations(reference, candidate, sites, available_ref, mapping):
    result = []
    for site in sites:
        position = site["position"]
        item = {"site": site}
        if not 1 <= position <= len(reference["sequence"]) or reference["sequence"][position - 1] != site["reference"]:
            item["status"] = "位点与保存的参考序列不一致"
        elif position not in available_ref:
            item["status"] = "示例酶此位点缺可用坐标"
        elif not mapping:
            item["status"] = "比对未返回可核验的残基对应"
        elif not (pair := mapping.get(position)):
            item["status"] = "选定位点未对齐，候选对应位置待确认"
        else:
            equivalent = pair["candidate_position"]
            nearby = sum(bool(mapping.get(i, {}).get("close"))
                         for i in range(position - 3, position + 4) if i != position)
            item.update(candidate_position=equivalent, candidate_residue=candidate["sequence"][equivalent - 1],
                        close=pair["close"], close_neighbors=nearby)
            item["status"] = ("局部重合" if pair["close"] and nearby >= 2
                              else "已对齐，邻近支撑不足" if pair["close"] else "已对齐，局部距离偏大")
        result.append(item)
    return result


def compare_site_pair(engine, reference, candidate, ref_model, cand_model, sites):
    if not ref_model or not cand_model:
        reason = "未能复用示例酶的原结构坐标" if not ref_model else "未能复用候选酶的原结构坐标"
        return [{"site": site, "status": reason} for site in sites]
    return site_observations(reference, candidate, sites, *align_sites(engine, reference, candidate, ref_model, cand_model))


def version_label(source):
    name = source.get("file") or source.get("id") or source.get("type") or "缺少版本记录"
    checksum = source.get("sha256")
    return f"{name}（SHA-256 {checksum[:12]}）" if checksum else name


def inspect_selected_sites(mining, candidates, selected, *, progress=None):
    references = saved_references(mining)
    sources = {row["accession"]: row["structure"] for row in (mining.get("screening") or {}).get("references", ())}
    groups = {}
    for site in selected:
        groups.setdefault(site["accession"], []).append(site)

    current_engine = lru_cache(maxsize=1)(aligner_path)

    reference_lock = Lock()
    reference_models = {}

    def reference_model(reference, source):
        key = reference["accession"], structure_cache.model_key(reference["sequence"], source)
        with reference_lock:
            if key not in reference_models:
                if source:
                    reference_models[key] = recorded_model(reference, source)
                else:
                    model = find_coordinates(reference, False) or find_coordinates(reference, QUERY_ONLY, reference_sources={})
                    reference_models[key] = model, False
            return reference_models[key]

    def inspect_pair(reference, ref_source, protein, source, sites, saved_key, candidate_model):
        if ref_source:
            keys = (structure_cache.model_key(reference["sequence"], ref_source),
                    structure_cache.model_key(protein["sequence"], source))
            if saved_key and (saved := structure_cache.load_correspondence(saved_key, keys)) is not None:
                return [{**row, "basis": "原始结构比对记录"} for row in site_observations(reference, protein, sites, *saved)]
            if (saved := structure_cache.load_manual(keys)) is not None:
                return [{**row, "basis": "原版结构复查"} for row in site_observations(reference, protein, sites, *saved)]
        if not (engine := current_engine()):
            return [{"site": site, "status": "缺少可复用的残基对应记录，且结构比对程序不可用"} for site in sites]
        ref_model, ref_revised = reference_model(reference, ref_source)
        if not ref_model:
            reason = "示例酶原版坐标未找回，也未取得可核验的新版" if ref_source else "未取得所选示例酶的可用结构"
            return [{"site": site, "status": reason} for site in sites]
        cand_model, cand_revised = candidate_model()
        if not cand_model:
            return [{"site": site, "status": "候选酶原版坐标未找回，也未取得可核验的新版"} for site in sites]

        keys = (structure_cache.save_model(reference["sequence"], ref_model),
                structure_cache.save_model(protein["sequence"], cand_model))
        saved = structure_cache.load_manual(keys)
        if saved is None:
            saved = align_sites(engine, reference, protein, ref_model, cand_model)
            if saved[1]:
                structure_cache.save_manual(keys, sorted(saved[0]), saved[1])
        revised = ref_revised or cand_revised
        details = {"basis": "新版结构复查" if revised else "原版结构复查" if ref_source else "所选示例酶结构复查"}
        if revised:
            details["revised"] = True
            changes = []
            if ref_revised:
                changes.append(f"示例酶 {version_label(ref_source)} → {version_label(ref_model.source)}")
            if cand_revised:
                changes.append(f"候选酶 {version_label(source)} → {version_label(cand_model.source)}")
            details["version_change"] = " · ".join(changes)
        return [{**row, **details} for row in site_observations(reference, protein, sites, *saved)]

    def inspect(candidate):
        ids = (candidate.get("identifiers") or {}).get("UniProtKB", ())
        protein = {**candidate, "alphafold": candidate.get("alphafold") or ids}
        alignment = candidate.get("structure_alignment") or {}
        source = candidate.get("coordinate_source") or alignment.get("candidate_structure")

        @lru_cache(maxsize=1)
        def candidate_model():
            return recorded_model(protein, source)

        observations = []
        for key, sites in groups.items():
            if not (reference := references.get(key)):
                observations.extend({"site": site, "status": "缺少可核验的参考酶序列"} for site in sites)
            elif not source:
                observations.extend({"site": site, "status": "本次候选结果缺少结构坐标"} for site in sites)
            else:
                ref_source = sources.get(key)
                if not ref_source and alignment.get("reference_accession") == key:
                    ref_source = alignment.get("reference_structure")
                saved_key = alignment.get("site_correspondences", {}).get(key)
                observations.extend(inspect_pair(reference, ref_source, protein, source, sites, saved_key, candidate_model))
        return [{"accession": candidate["accession"], **row} for row in observations]

    output = {}
    with ThreadPoolExecutor(max_workers=4) as pool:
        tasks = {pool.submit(inspect, row): index for index, row in enumerate(candidates)}
        for completed, task in enumerate(as_completed(tasks), 1):
            output[tasks[task]] = task.result()
            if progress:
                progress(completed, len(tasks))
    return [row for i in range(len(candidates)) for row in output[i]]
