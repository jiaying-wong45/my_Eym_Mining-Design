"""Compare user-selected positions using the structures already cited by a result."""

from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from .checkpoints import Checkpoints
from .sources import QUERY_ONLY, ROOT
from .structures import (
    EXPERIMENTAL_PDB, af3_coordinates, aligner_path, alphafold_model, compare_fragments, compare_pair,
    coordinate_mapping, pdb_model, protein_ids, write_chain,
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


def recorded_model(protein, source):
    """Reuse only the coordinate version and chain recorded in the result."""
    if not source or not source.get("sha256"):
        return None
    kind, identifier, sequence = source.get("type"), source.get("id") or "", protein["sequence"]
    if kind == EXPERIMENTAL_PDB and re.fullmatch(r"[0-9][A-Z0-9]{3}", identifier.upper()):
        mapped = (source.get("residue_mapping") or {}).get("method") == "PDBe SIFTS"
        xrefs = {"accessions": protein_ids(protein)} if mapped else {}
        model = pdb_model(identifier.upper(), sequence, QUERY_ONLY, **xrefs)
    elif kind == "AlphaFold DB 预测结构" and (match := re.fullmatch(r"AF-([A-Z0-9]+)-F\d+", identifier)):
        model = alphafold_model(match[1], sequence, QUERY_ONLY)
    elif kind == "AlphaFold 3 本地预测":
        model = af3_coordinates(sequence)
    else:
        return None
    if model and all(model.source.get(key) == source.get(key) for key in ("sha256", "chain")):
        saved_mapping = source.get("residue_mapping") or {}
        if not saved_mapping.get("sha256") or saved_mapping == model.source.get("residue_mapping"):
            return model
    return None


def compare_site_pair(engine, reference, candidate, ref_model, cand_model, sites):
    if not ref_model or not cand_model:
        reason = "未能复用示例酶的原结构坐标" if not ref_model else "未能复用候选酶的原结构坐标"
        return [{"site": site, "status": reason} for site in sites]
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


def inspect_selected_sites(mining, candidates, selected, *, progress=None):
    references = saved_references(mining)
    sources = {row["accession"]: row["structure"] for row in (mining.get("screening") or {}).get("references", ())}
    groups = {}
    for site in selected:
        groups.setdefault(site["accession"], []).append(site)
    engine = aligner_path()
    reference_models = {key: recorded_model(ref, sources.get(key)) for key in groups
                        if engine and (ref := references.get(key))}

    def inspect(candidate):
        ids = (candidate.get("identifiers") or {}).get("UniProtKB", ())
        protein = {**candidate, "alphafold": ids}
        source = candidate.get("coordinate_source") or (candidate.get("structure_alignment") or {}).get("candidate_structure")
        model = recorded_model(protein, source) if engine and any(reference_models.values()) else None
        observations = []
        for key, sites in groups.items():
            if not engine:
                observations.extend({"site": site, "status": "结构比对程序不可用"} for site in sites)
            elif not (reference := references.get(key)):
                observations.extend({"site": site, "status": "缺少可核验的参考酶序列"} for site in sites)
            elif not source:
                observations.extend({"site": site, "status": "本次候选结果缺少结构坐标"} for site in sites)
            else:
                observations.extend(compare_site_pair(engine, reference, protein, reference_models.get(key), model, sites))
        return [{"accession": candidate["accession"], **row} for row in observations]

    output = {}
    with ThreadPoolExecutor(max_workers=4) as pool:
        tasks = {pool.submit(inspect, row): index for index, row in enumerate(candidates)}
        for completed, task in enumerate(as_completed(tasks), 1):
            output[tasks[task]] = task.result()
            if progress:
                progress(completed, len(tasks))
    return [row for i in range(len(candidates)) for row in output[i]]
