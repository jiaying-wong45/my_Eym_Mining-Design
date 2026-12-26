"""Run or audit independent candidate retrieval channels through the managed agent."""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from contextlib import contextmanager, ExitStack
from copy import copy
import errno
import gzip
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import re
import shutil
import sqlite3
import subprocess
import sys
from time import perf_counter, sleep
from uuid import uuid4

from .benchmarks import fingerprint
from .checkpoints import input_signature
from .compatibility.inputs import CHEBI_SDF, provenance, pull, read_json, restore_chebi
from .enzymind_p0 import workbench_p0_decision
from .mining_frozen import (
    COMPLETE_EC, CURRENT_LIBRARY, CURRENT_SHA256, retrieval_revision, link_exact, annotation_index, annotation_links, in_library, library_context,
)
from .mining_library import freeze_uniprot_library, manifest_receipt
from .mining_ranking import DEFAULT_R7_RERANKER, RERANKERS, rank_mined_union
from .mining_structure_review import review_structure
from .mining_union import candidate_union
from .sources import QUERY_ONLY, RAW, ROOT, digest, write_json


CHANNELS = ("annotation", "reaction_similarity", "homology", "ezhit")
FULL_SINGLE = ROOT / "results" / "ezhit_full_library"
FULL_MULTI = ROOT / "results" / "ezhit_full_multispecies"
MULTI_LIBRARY = ROOT / "experiments" / "phase3_multispecies_protein_library.json.gz"
DRFP_INDEX = ROOT / "results" / "phase3_closeout" / "drfp" / "reaction_index.json"
AGENT_CONFIG = ROOT / "experiments" / "phase3_multispecies_hydrolysis.json"
AGENT_WORK = ROOT / "data" / "agent_multichannel"
REFERENCE_EVIDENCE_VERSION = 2
REACTION_NAMES = {"纤维二糖水解": "30680", "cellobiose hydrolysis": "30680", "乙酸乙酯水解": "58149",
                  "乙酸甲酯水解": "60441", "d-来苏糖异构化": "14202", "来苏糖异构化": "14202",
                  "d-葡糖酸-1,5-内酯水解": "10441", "d-glucono-1,5-lactone hydrolysis": "10441"}
CHANNEL_ERRORS = (ImportError, OSError, ValueError, KeyError, MemoryError, sqlite3.Error, subprocess.SubprocessError)


def drfp_path(args):
    return args.drfp_index or (DRFP_INDEX if DRFP_INDEX.is_file() else
                              ROOT / "results" / "phase3_integration" / "drfp" / "reaction_index.json")


def structure_inventory(legacy_path):
    from .drfp_catalogue import DEFAULT

    full = DEFAULT.with_name("dispositions.json")
    path = full if full.is_file() else legacy_path.with_name("inventory.json")
    return read_json(path) if path.is_file() else {}


def agent_options(output, online):
    """Share the managed tools and frozen source scope across the user entry points."""
    win = os.name == "nt"
    tools = ROOT / "data" / "tools"
    mmseqs = tools / "compatibility_mmseqs2_20" / "mmseqs" / "bin" / "mmseqs.exe"
    packaged_mmseqs = ROOT / "benchmark/table2/tools/mmseqs2-20-ae60e/mmseqs"
    if not win and packaged_mmseqs.is_file():
        mmseqs = packaged_mmseqs
    else:
        mmseqs = shutil.which("mmseqs") or mmseqs
    packaged_ezhit = ROOT / "benchmark/table2/models/EzHit/benchmark_runtime"
    ezhit = tools / "ezhit" if (tools / "ezhit").is_dir() else packaged_ezhit
    return argparse.Namespace(
        output=output, channel="all", sources=ROOT / "data" / "phase3_multispecies", online=online, refresh=False,
        drfp_index=None, library=None, legacy_drfp=False, strict_library=True, ezhit_mode="verified-full", search_only=True,
        infer_missing_ezhit=True,
        ezhit_results=None, ezhit_inputs=None, prepare_declared_references=True, rebuild_index=False,
        mmseqs=Path(os.environ.get("ENZYME_MINER_MMSEQS", mmseqs)),
        hmmer_deps=tools / "sequence_audit_sources" / "deps",
        ezhit=Path(os.environ.get("ENZYME_MINER_EZHIT_MODEL", ezhit)),
        ezhit_python=Path(os.environ.get("ENZYME_MINER_EZHIT_PYTHON", tools / "compatibility_env" /
                                ("Scripts/python.exe" if win else "bin/python"))),
        device=os.environ.get("ENZYME_MINER_EZHIT_DEVICE", "cpu"), score_cache=AGENT_WORK / "ezhit_checkpoints",
    )


def catalogue_name(index, text):
    term = " ".join(text.casefold().split())
    if term in REACTION_NAMES:
        return REACTION_NAMES[term]
    matches = set()
    for row in index["reactions"]:
        sides = row["equation"].casefold().split(" = ", 1)
        if len(sides) != 2:
            continue
        left = sides[0 if row["direction"] == "LR" else 1]
        substrates = [name.strip() for name in left.split(" + ") if name.strip() != "h2o"]
        if len(substrates) != 1:
            continue
        substrate = substrates[0]
        process = "isomerization" if row["family"] == "commodity_sugar_isomerization" else "hydrolysis"
        if term in {f"{substrate} {process}", f"{process} of {substrate}"}:
            matches.add(str(row["rhea"]))
    if len(matches) > 1:
        raise ValueError("反应名称对应多个方向或反应，请填写底物和产物，或使用有向 Rhea 编号。")
    return next(iter(matches), None)


def hydrolysis_expression(text):
    """Read a substrate/product pair from a Chinese hydrolysis request."""
    value = re.sub(r"^.*?(?:把|将|催化)\s*", "", text.strip())
    match = re.fullmatch(r"([^，。！？；,!?\n]{1,75}?)\s*水解(?:生成|产生|得到|转化成|转化为|成|为)\s*"
                         r"([^，。！？；,!?\n]{1,75}?)(?:的酶|的候选酶)?(?:[，。！？；,!?].*)?", value)
    if not match:
        return None
    left, right = (re.sub(r"\s*(?:和|及|与|、|＋)\s*", " + ", side.strip()) for side in match.groups())
    return f"{left} + H2O -> {right}"


def reaction_expression(text):
    if hydrolysis := hydrolysis_expression(text):
        return hydrolysis
    value = re.sub(r"^(?:请(?:帮我)?找(?:出)?|我想找|寻找)(?:一种|能|可以)?(?:催化)?\s*", "", text.strip())
    value = re.sub(r"[，,]\s*以[^，。！？；,!?]+?为目标底物[。！？!?]?$", "", value)
    value = re.sub(r"(?:的(?:候选)?酶)?(?:[。！？!?]|[，,]\s*请.*)?$", "", value).strip()
    if not re.search(r"(?:->|→|＝|=|转化(?:为|成)|反应(?:生成|得到)|生成|变成|转为|到)", value):
        return text
    if any(mark in value for mark in ("；", ";", "\n")) or value.count("→") + value.count("->") > 1:
        return text
    parts = re.split(r"\s*(?:->|→|＝|=|转化(?:为|成)|反应(?:生成|得到)|生成|变成|转为|到)\s*", value, maxsplit=1)
    return " -> ".join(re.sub(r"\s*(?:和|及|与|、|＋)\s*", " + ", side) for side in parts)


def plan_agent_target(request, species, index, inventory, config, resolver, *, strict, confirm_reaction=False,
                      supplied_structure=None, reaction_lookup_online=False, original_request=None):
    """Prepare an exact reaction identity independently of fingerprint and model availability."""
    from .drfp_catalogue import resolve_catalogued_query
    from .drfp_index import resolve_query
    from .reactions import (NO_REACTION_CONFIRMATION, ReactionAmbiguous, ReactionCatalogUnavailable,
                            ReactionDetailsRequired, ReactionNotFound)

    text = request.strip()
    if not text:
        raise ValueError("请输入反应名称、底物与产物或完整反应 SMILES。")
    is_smiles = bool(re.fullmatch(r"[^\s>]*>[^\s>]*>[^\s>]*", text))
    hydrolysis = hydrolysis_expression(text) if not is_smiles else None
    expression = reaction_expression(text) if not is_smiles else text
    alias = catalogue_name(index, text) if not is_smiles else None
    rhea = re.fullmatch(r"(?:RHEA:)?(\d+)", alias or text, re.I)
    annotation_plan, chemistry, structure_issue, annotation_issue = None, None, None, None
    identifier = rhea[1] if rhea else None
    if not is_smiles and not identifier:
        try:
            plan = resolver(expression)
        except (ReactionNotFound, ReactionCatalogUnavailable, ValueError) as error:
            if confirm_reaction and isinstance(error, ReactionAmbiguous) and error.choices:
                raise
            annotation_issue = str(error) or "Rhea 中未找到该反应。"
        else:
            if len(plan[1]) == 1 and plan[1][0].get("rhea"):
                step = plan[1][0]
                identifier = (step.get("rhea_url") or str(step["rhea"][0])).rsplit("/", 1)[-1]
                if confirm_reaction and step.get("rhea_match") == "partial_equation":
                    raise ReactionAmbiguous("请核对完整反应中补充的参与物。", [{
                        "rhea_id": int(identifier), "record": step,
                    }])
                annotation_plan = plan
            else:
                annotation_issue = "请输入一条具有唯一 Rhea 映射的反应。"
        if confirm_reaction and not identifier and not supplied_structure and hydrolysis:
            from .mcsa_reactions import resolve_verified_hydrolysis

            try:
                chemistry = resolve_verified_hydrolysis(hydrolysis)
            except (OSError, ValueError, RuntimeError, KeyError, TypeError):
                chemistry = None
        if confirm_reaction and not identifier and not supplied_structure and hydrolysis and not chemistry:
            issue = f"{NO_REACTION_CONFIRMATION} {annotation_issue}"
            raise ReactionDetailsRequired(issue, [{"step": "reaction", "scope": "structure", "issue": issue,
                                                   "preserve_request": True, "equation": hydrolysis,
                                                   "channels": ["reaction_similarity", "ezhit"]}])
        if confirm_reaction and not identifier and strict and not supplied_structure and not chemistry:
            raise ReactionNotFound(f"{NO_REACTION_CONFIRMATION} {annotation_issue}")
    if supplied_structure:
        chemistry = resolve_catalogued_query(supplied_structure)
        if chemistry is None:
            raise ReactionNotFound("请提交完整的反应 SMILES，格式为 底物>>产物。")
        chemistry["record"] = None
    elif is_smiles or identifier:
        query = text if is_smiles else f"RHEA:{identifier}"
        try:
            try:
                chemistry = resolve_query(index, query)
            except ValueError:
                chemistry = resolve_catalogued_query(query)
                if chemistry is None:
                    raise
        except ValueError as error:
            master = (annotation_plan[1][0]["rhea"][0] if annotation_plan else identifier)
            if master is not None and str(master) not in inventory and not is_smiles:
                try:
                    annotation_plan = annotation_plan or resolver(f"RHEA:{identifier}")
                    master = annotation_plan[1][0]["rhea"][0]
                except (KeyError, ValueError, IndexError):
                    pass
            disposition = inventory.get(str(master), {})
            reasons = {"missing_or_generic_structure": "部分反应物或产物缺少可解析的具体 ChEBI 结构。",
                       "missing_unique_chebi_or_stoichiometry": "缺少唯一的 ChEBI 对应项或可重建的化学计量。",
                       "missing_parsed_reaction_or_directions": "Rhea 快照缺少完整反应或反应方向。",
                       "missing_complete_reaction": "需要同时提供底物和产物 SMILES。",
                       "invalid_or_generic_reaction_component": "部分 SMILES 无效或表示通用结构。"}
            structure_issue = reasons.get(disposition.get("reason") or str(error), "该反应超出当前已验证的化学检索范围。")
            if participants := disposition.get("participants"):
                structure_issue += " " + "、".join(participants)
    row = chemistry["record"] if chemistry else None
    if (row and identifier in {str(row["master"]), str(row["bidirectional"])}
            and any(candidate["rhea"] == row["opposite"] for candidate in index["reactions"])):
        structure_issue = "该 Rhea 记录包含两个方向，请提供有向编号或按顺序填写底物和产物。"
        chemistry = row = None
    if chemistry and ((is_smiles and chemistry["hydrolysis_orientation_applied"])
                      or (row and identifier == str(row["opposite"]))):
        if row:
            identifier = str(row["opposite"])
        structure_issue = "当前索引仅提供该反应的相反方向，无法验证所请求方向的模型输入。"
        chemistry = row = None
    if not chemistry and identifier and reaction_lookup_online:
        from .online_reactions import reaction_structure

        try:
            annotation_plan = annotation_plan or resolver(f"RHEA:{identifier}")
            chemistry = reaction_structure(annotation_plan[1][0])
            row = chemistry["record"]
            structure_issue = None
        except (OSError, ValueError, TypeError, KeyError, RuntimeError) as error:
            structure_issue = str(error) or structure_issue
    resolved_rhea = confirm_reaction and annotation_plan and annotation_plan[2] == "rhea_match"
    if not chemistry and not (strict or rhea or is_smiles or resolved_rhea):
        return None
    if row:
        exact = str(row["rhea"])
        if not annotation_plan or not annotation_plan[1][0].get("rhea_url", "").endswith("/" + exact):
            annotation_plan = None
        identifier = exact
    if identifier and annotation_plan is None:
        try:
            annotation_plan = resolver(f"RHEA:{identifier}")
        except (ReactionNotFound, ReactionCatalogUnavailable, ValueError) as error:
            annotation_issue = str(error)
    if confirm_reaction and identifier and not annotation_plan and not is_smiles:
        raise ReactionNotFound(annotation_issue or "无法验证该 Rhea 反应编号。")
    if not annotation_plan:
        annotation_issue = annotation_issue or "未获得唯一的 Rhea 反应记录。"
    key = identifier or "smiles_" + fingerprint((chemistry or {}).get("reaction_smiles", text))[:24]
    blocked = {}
    if not chemistry:
        for name in ("reaction_similarity", "homology", "ezhit"):
            blocked[name] = structure_issue or "缺少可核验的完整反应结构。"
    elif not row:
        blocked["homology"] = "未找到具有明确方向的 Rhea 记录，无法选择独立参考酶。"
    if (chemistry and not identifier and not row and retrieval_revision()[0] != "original"
            and chemistry.get("reaction_smiles")):
        # A verified directed structure can be searched without an accession.
        supplied_structure = chemistry["reaction_smiles"]
    if annotation_issue:
        blocked["annotation"] = annotation_issue
    step = annotation_plan[1][0] if annotation_plan else {}
    declared = config["targets"].get(key, {})
    structures = None
    if chemistry:
        from .chemistry import structure_evidence

        reactants, products = chemistry["source_reaction_smiles"].split(">>", 1)
        structures = {"substrates": [structure_evidence(component) for component in reactants.split(".")],
                      "products": [structure_evidence(component) for component in products.split(".")]}
    target_substrate = None
    if chemistry and annotation_plan and (declared_name := re.search(r"以([^，。！？；,!?]+?)为目标底物", original_request or text)):
        from .activity import chemical_record
        from .chemistry import canonical_molecule
        from .reactions import normalize
        from .sources import QUERY_ONLY

        requested_name = normalize(declared_name[1])
        sides = step.get("rhea_participants") or [()]
        matching = [part for part in sides[0] if part.get("chebi") and
                    any(normalize(str(part.get(field, ""))) == requested_name for field in ("name", "label"))]
        if len(matching) == 1:
            try:
                compound = chemical_record(matching[0]["chebi"], QUERY_ONLY if reaction_lookup_online else False)
            except (OSError, ValueError, KeyError):
                compound = None
            if compound and (parsed := canonical_molecule(compound.get("smiles"))):
                reactant_blocks = [canonical_molecule(part) for part in chemistry["source_reaction_smiles"].split(">>")[0].split(".")]
                if parsed in reactant_blocks:
                    target_substrate = parsed[0]
    return key, {**declared, "dynamic": not declared,
                 "requested_input": text, "reaction_record": row, "annotation_plan": annotation_plan,
                 "supplied_structure": bool(supplied_structure),
                 "annotation_species": species, "blocked_channels": blocked,
                 "similarity_protein_scope": declared.get("similarity_protein_scope", config["protein_library_query"]),
                 "index_query": supplied_structure or (text if is_smiles else
                     chemistry["reaction_smiles"] if chemistry and chemistry.get("structure_source") else f"RHEA:{identifier}"),
                 "reaction_smiles": (chemistry or {}).get("source_reaction_smiles"),
                 "reaction": {"input": text, "equation": step.get("equation") or (chemistry or {}).get("equation") or (expression if expression != text else None), "rhea_direction": identifier,
                              "rhea_masters": step.get("rhea", []), "ec": step.get("ec", []),
                              "smiles": (chemistry or {}).get("source_reaction_smiles"),
                              **({"substrate_smiles": target_substrate} if target_substrate else {}),
                              "normalized_smiles": (chemistry or {}).get("reaction_smiles"),
                              "direction": row.get("direction") if row else (chemistry or {}).get("direction"), "structures": structures,
                              "structure_issue": structure_issue, "source": step.get("rhea_url") or (chemistry or {}).get("source"),
                              "structure_source": ("user_supplied" if supplied_structure or is_smiles else
                                                   chemistry.get("structure_source", "rhea") if chemistry else None),
                              "structure_sources": chemistry.get("sources", []) if chemistry else []}}


def matching_taxon(record, species):
    name = record.get("organism", "").casefold().strip()
    return name == species or name.startswith(species + " ") or str(record.get("taxonomy_id")) == species


def structural_retrieval(target, threshold):
    from .drfp_catalogue import DEFAULT, read_catalogue, search_catalogue

    if not DEFAULT.is_file():
        return
    missing = "reaction_similarity" in target["blocked_channels"]
    raw = target["requested_input"]
    is_smiles = raw.count(">") == 2
    if not missing and not (is_smiles and target["reaction_record"] is None):
        return
    query = raw if is_smiles else target["index_query"]
    try:
        lookup = search_catalogue(read_catalogue(DEFAULT), query, threshold)
    except ValueError:
        return
    target["structural_lookup"] = lookup
    if missing:
        target["blocked_channels"].pop("reaction_similarity")
        target["structure_only"] = True
        target["blocked_channels"].setdefault("annotation", "该反应当前只有结构相似记录。")
        target["reaction"].update(smiles=lookup["query_smiles"], normalized_smiles=lookup["query_smiles"],
                                  structure_issue=None, direction=lookup["query_direction"])


def full_similarity(target, key, threshold, library, metadata, legacy_index):
    from .drfp_catalogue import DEFAULT, read_catalogue, search_catalogue
    from .mining_frozen import annotation_index, similarity_candidates

    catalogue = read_catalogue(DEFAULT)
    lookup = target.get("structural_lookup") or search_catalogue(
        catalogue, target.get("index_query", f"RHEA:{key}"), threshold)
    structure_only = target.get("structure_only") or key.startswith("smiles_") and not target.get("reaction_record")
    if (structure_only and retrieval_revision()[0] != "original" and target.get("reaction_smiles")
            and (target.get("supplied_structure") or target.get("requested_input", "").count(">") == 2)):
        structure_only = False
    curated = set() if structure_only else {row["rhea"] for row in legacy_index["reactions"]}
    if target.get("mask_direct"):
        curated -= {r["rhea"] for r in lookup["matched_reactions"] if r.get("drfp_tanimoto")==1}
    hits, queries = similarity_candidates(lookup["matched_reactions"], library,
        annotation_index(CURRENT_LIBRARY, metadata["sha256"]), curated)
    return {"complete": True, "status": "complete" if lookup["matched_reactions"] else "no_hits",
            "candidates": hits, "query_smiles": lookup["query_smiles"], "matched_reactions": lookup["matched_reactions"],
            "queries": queries, "minimum_drfp_tanimoto": threshold, "index_sha256": digest(DEFAULT),
            "index_reactions": catalogue["coverage"]["directional_records"], "source_coverage": catalogue["coverage"],
            "sources": catalogue["sources"], "versions": catalogue["tools"], "database": metadata,
            "association_scope": "archived_industrial_in_frozen_library" if curated else "structure_only"}


def execute_multichannel(request, species, online, resolver, emit, *, strict=False, reranker=DEFAULT_R7_RERANKER,
                         shortlist_limit=None, confirm_reaction=False, review_references=None,
                         structure_review_required=False, supplied_structure=None, confirmation=None,
                         evaluate_properties=False, expression_host=None, weights=None, submitted_literature=None,
                         candidate_lookup_online=False, literature_lookup_online=False, reaction_lookup_online=False,
                         checkpoints=None, step_references=(), original_request=None):
    """Return the evidence and R7 shortlist from the retrieval path used by `mine all`."""
    if reranker not in RERANKERS:
        raise ValueError("未知 R7 重排策略。")
    config = read_json(AGENT_CONFIG)
    if checkpoints is not None:
        checkpoints = checkpoints.section("mining_" + input_signature([config, CURRENT_SHA256, retrieval_revision()])[:16])
    run_id = input_signature(str(checkpoints.directory))[:32] if checkpoints is not None else uuid4().hex
    output = checkpoints.directory if checkpoints is not None else AGENT_WORK / "runs" / run_id
    options = agent_options(output, online)
    options.resume_channels = checkpoints is not None
    options.candidate_lookup_online = candidate_lookup_online
    options.report = emit
    if emit:
        emit("run_progress", "working", progress=3, message="核对目标反应和本地结构索引")
    index_path = drfp_path(options)
    if not index_path.is_file() and not strict:
        return None
    index = read_json(index_path) if index_path.is_file() else {"schema": 0, "reactions": []}
    inventory = structure_inventory(index_path)
    from .reactions import ReactionDetailsRequired

    if supplied_structure and not re.fullmatch(r"[^\s>]*>[^\s>]*>[^\s>]*", supplied_structure):
        issue = "请填写完整反应 SMILES，且在箭头两侧填写具体分子。"
        raise ReactionDetailsRequired(issue, [{"step": "reaction", "scope": "structure", "issue": issue}])
    try:
        def resolve_input():
            return {"target": plan_agent_target(request, species, index, inventory, config, resolver, strict=strict,
                                                confirm_reaction=confirm_reaction, supplied_structure=supplied_structure,
                                                reaction_lookup_online=reaction_lookup_online, original_request=original_request)}

        planned = (checkpoints.reuse("resolved_reaction", resolve_input) if checkpoints is not None else resolve_input())["target"]
    except ValueError as error:
        if not supplied_structure:
            raise
        issue = "无法解析提交的反应 SMILES。请核对立体构型、分隔符及箭头两侧的分子。"
        raise ReactionDetailsRequired(issue, [{"step": "reaction", "scope": "structure", "issue": issue}]) from error
    if planned is None:
        return None
    key, target = planned
    if (os.environ.get("ENZYME_MINER_LONGSEQ_RUN") in {"M00","M11"}
            and os.environ.get("ENZYME_MINER_MASK_DIRECT") == "1"):
        if not target.get("reaction_smiles"):
            raise ValueError("No directional reaction to mask")
        chemistry = target["reaction_smiles"]
        key = "smiles_" + fingerprint(chemistry)[:24]
        target = {**target, "dynamic": True, "reaction_record": None, "annotation_plan": None,
                  "index_query": chemistry, "supplied_structure": True, "mask_direct": True,
                  "blocked_channels": {"homology": "屏蔽参考对照", "annotation": "屏蔽直接注释对照"}}
        target["reaction"] = {**target["reaction"], "rhea_direction": None, "rhea_masters": [], "ec": []}
        step_references = ()
        review_references = None
        target.pop("seeds", None)
    public_result = None
    if candidate_lookup_online and target.get("annotation_plan"):
        from threading import Lock

        from .online_proteins import reaction_candidates

        lookup_lock = Lock()

        def public_lookup():
            nonlocal public_result
            with lookup_lock:
                if public_result is None:
                    try:
                        public_result = reaction_candidates(target["annotation_plan"][1][0], species)
                    except CHANNEL_ERRORS as error:
                        public_result = [], {"status": "incomplete", "reason": str(error)}
                return public_result

        options.public_reaction_lookup = public_lookup
    if emit:
        emit("run_progress", "working", progress=8, message="读取本地蛋白库及反应证据")
    structural_retrieval(target, config["minimum_drfp_tanimoto"])
    reaction = target["reaction"]
    if confirmation:
        reaction["confirmation"] = {name: value for name, value in confirmation.items() if name != "record"}
    if (structure_review_required and reaction.get("structure_issue")
            and (target["annotation_plan"] or request.count(">") == 2)):
        issue = reaction["structure_issue"]
        raise ReactionDetailsRequired(issue, [{"step": "reaction", "scope": "structure", "issue": issue,
                                               "channels": ["reaction_similarity", "ezhit"],
                                               "can_continue_partial": bool(target["annotation_plan"]),
                                               "equation": reaction["equation"], "rhea_direction": reaction["rhea_direction"]}])
    from .mining_evaluation import (
        PROPERTIES, STRUCTURE_FIELDS, STRUCTURE_POLICY_VERSION, integrated_rank, prediction_rows,
        save_reference_predictions, screen_candidates, structure_pending,
    )

    def select_examples():
        references = None
        if review_references or candidate_lookup_online and target.get("annotation_plan"):
            try:
                local, db = library_context(CURRENT_LIBRARY)
                options.frozen_context = local, db
                if review_references:
                    references = review_references(target["annotation_plan"], local, annotation_index(CURRENT_LIBRARY, db["sha256"]))
            except CHANNEL_ERRORS as error:
                references = {"status": "unavailable", "reason": str(error), "matched_accessions": []}
        from .online_proteins import curated_reference_examples, reference_examples, verify_reference_entry
        from .residues import prepare_sites, sites_by_reference

        plan = target.get("annotation_plan")
        annotation_step = plan[1][0] if plan else None
        examples = list((references or {}).get("examples", ()))
        reference_basis = "provided" if examples else "database"
        verified = {fingerprint(row["sequence"]): row for row in step_references
                    if row.get("evidence") == "A" and row.get("literature_source")}
        if verified:
            by_sequence = {row["sequence_id"]: row for row in examples}
            for sequence_id, row in verified.items():
                by_sequence[sequence_id] = {**by_sequence.get(sequence_id, {}), **row,
                                            "sequence_id": sequence_id, "sequence_sha256": sequence_id}
            examples = list(by_sequence.values())
            if reference_basis == "database":
                reference_basis = "case"
        if emit:
            emit("run_progress", "working", progress=12, message="先查找示例酶并核验文献关键位点")
        if not examples and annotation_step and candidate_lookup_online:
            if target.get("reaction_record") and (context := getattr(options, "frozen_context", None)):
                try:
                    seeds, _ = frozen_reference_seeds(target["reaction_record"], *context, CURRENT_LIBRARY)
                    examples = reference_examples(seeds.values())
                except CHANNEL_ERRORS:
                    pass
            if not examples and (lookup := getattr(options, "public_reaction_lookup", None)):
                records, _ = lookup()
                examples = reference_examples(records)
                target["merge_public_candidates"] = True
        if examples and candidate_lookup_online:
            from concurrent.futures import ThreadPoolExecutor

            with ThreadPoolExecutor(max_workers=4) as pool:
                examples = list(pool.map(verify_reference_entry, examples))
        literature = None
        literature_mode = QUERY_ONLY if literature_lookup_online else False
        if annotation_step and (examples or candidate_lookup_online):
            try:
                if examples:
                    literature = prepare_sites({**annotation_step, "seed_records": examples}, PROPERTIES,
                                               literature_mode, reference_basis=reference_basis,
                                               submitted_literature=submitted_literature)
                if reference_basis == "database" and candidate_lookup_online and not sites_by_reference(literature):
                    if curated := curated_reference_examples(annotation_step, literature_mode, examples):
                        families = {row["reference_families"] for row in curated}
                        retained = [row for row in examples if row.get("reference_families") not in families]
                        extra = prepare_sites({**annotation_step, "seed_records": curated}, PROPERTIES,
                                              literature_mode, reference_basis=reference_basis,
                                              submitted_literature=submitted_literature)
                        examples = [*curated, *retained]
                        retained_ids = {row["accession"] for row in retained}
                        for field in ("references", "paper_review"):
                            extra[field].extend(row for row in (literature or {}).get(field, ())
                                                if row["accession"] in retained_ids)
                        literature = extra
            except CHANNEL_ERRORS as error:
                literature = {}
                if emit:
                    emit("literature_sites", "unavailable", reason=str(error))
        return [references, annotation_step, examples, reference_basis, literature, bool(target.get("merge_public_candidates"))]

    reference_identity = (input_signature([REFERENCE_EVIDENCE_VERSION, step_references])
                          if step_references else REFERENCE_EVIDENCE_VERSION)
    examples_and_sites = (checkpoints.reuse("reference_evidence", select_examples, identity=reference_identity)
                          if checkpoints is not None else select_examples())
    references, annotation_step, examples, reference_basis, literature, merge_public = examples_and_sites
    if merge_public:
        target["merge_public_candidates"] = True
    if examples:
        target["interactive_references"] = examples
        if target.get("reaction_smiles"):
            target["blocked_channels"].pop("homology", None)
    manifest = dispatch(options, config, {key: target}, options.output, emit=emit)
    if checkpoints is not None:
        for channel, summary in manifest["channels"].items():
            receipt = summary["targets"][key]
            details = read_json(options.output / receipt["status_file"]) if "status_file" in receipt else receipt
            if details.get("publication_pending") or (not receipt["complete"] and details.get("prediction_attempted")):
                raise OSError(details.get("error") or "EzHit 任务尚未完成，恢复时会继续使用原任务和已有分数。")
            if receipt["status"] == "failed":
                raise OSError(f"{channel} 检索中断，已保存其余通道。{receipt.get('error') or ''}")
    if emit:
        emit("run_progress", "working", progress=82, message="合并候选并执行 R7 排序")
    requested_species = species.casefold().strip()
    taxon_ids = set()
    if requested_species:
        from .ezhit_full_worker import read_library

        try:
            library, _ = read_library(default_library(options, config, options.sources))
        except CHANNEL_ERRORS:
            pass
        else:
            taxon_ids = {str(alias["taxonomy_id"]) for row in library["proteins"].values() for alias in row["records"]
                         if alias.get("taxonomy_id") and matching_taxon(alias, requested_species)}
    results = {}
    for channel, summary in manifest["channels"].items():
        detail = summary["targets"][key]
        rows = read_json(options.output / detail["candidate_file"]) if "candidate_file" in detail else []
        receipt = read_json(options.output / detail["status_file"]) if "status_file" in detail else {}
        initial_count = len(rows)
        if channel == "annotation" and retrieval_revision()[0] != "original" and getattr(options, "frozen_context", None):
            def allowed(record):
                return (not requested_species or matching_taxon(record, requested_species)
                        or str(record.get("taxonomy_id")) in taxon_ids)
            rows = [link_exact(row, options.frozen_context[0], allowed) for row in rows]
        if requested_species and channel != "annotation":
            rows = [row for row in rows if any(matching_taxon(record, requested_species) or
                                               str(record.get("taxonomy_id")) in taxon_ids
                                               for record in row.get("records", ()))]
            path = options.output / channel / key / "species_candidates.json"
            write_json(path, rows)
            detail = {**detail, "unfiltered_candidate_file": detail.get("candidate_file"),
                      "candidate_file": path.relative_to(options.output).as_posix(), "candidate_sha256": digest(path)}
        results[channel] = {**receipt, **detail, "candidate_count": len(rows),
                            "candidates": rows, "seconds": summary["seconds"], "unfiltered_candidate_count": initial_count}
    if requested_species:
        sequence_sets = {name: {row["sequence_id"] for row in result["candidates"]}
                         for name, result in results.items()}
        for name, found in sequence_sets.items():
            others = set().union(*(rows for channel, rows in sequence_sets.items() if channel != name))
            results[name]["exclusive_candidates"] = len(found - others)
            results[name]["additional_vs_annotation"] = len(found - sequence_sets["annotation"])
    if ec := results["annotation"].get("step", {}).get("ec_retrieval"):
        reaction["ec_retrieval"] = ec
        reaction["ec"] = ec["used_ec"]
    union = with_full_domains(candidate_union(results), options.sources, default_library(options, config, options.sources))
    score_file = options.output / "ezhit" / key / "scores.json"
    evidence_signature = input_signature([{name: row.get("candidate_sha256") for name, row in results.items()},
                                          digest(score_file) if score_file.is_file() else None]) if checkpoints is not None else None

    def rank_candidates():
        ranked = rank_mined_union(results, union, score_file, reranker=reranker, limit=shortlist_limit)
        return {"ranking": ranked, "structure": review_structure(target.get("reaction_smiles"), ranked)}

    ranked = checkpoints.reuse("candidate_ranking", rank_candidates, identity=evidence_signature) \
        if checkpoints is not None else rank_candidates()
    ranking, structure = ranked["ranking"], ranked["structure"]
    if emit:
        emit("structure_review", structure["action"], candidate_count=structure["scored_count"], reason=structure["reason"])
    mining = {"run_id": run_id, "artifact_directory": str(options.output.relative_to(ROOT)), "complete": manifest["complete"],
              "reaction": reaction, "channels": results, "union": union, "union_count": len(union),
              "species_filter": species, "r7_ranking": ranking, "structure_review": structure,
              "reference_selection": {"basis": reference_basis, "status": "found" if examples else "unavailable"},
              "channel_execution": manifest.get("execution", "sequential")}
    def report_candidate_progress(phase, completed, total, progress):
        emit("run_progress", "working", progress=progress, message=phase, completed=completed, total=total)

    if emit:
        emit("run_progress", "working", progress=86, message="核查候选酶结构并与示例酶整体比对")
    screening_signature = (input_signature([evidence_signature, examples, literature, STRUCTURE_POLICY_VERSION,
                                            candidate_lookup_online])
                           if checkpoints is not None else None)
    screened = checkpoints.load("candidate_screening", identity=screening_signature) if checkpoints is not None else None
    if screened is not None and not structure_pending(screened["screening"]):
        screening = screened["screening"]
        selected = set(screened["retained"])
        for row in union:
            row.update(screened["rows"].get(row["sequence_id"], {}))
        retained = [row for row in union if row["sequence_id"] in selected]
    else:
        try:
            retained, screening = screen_candidates(union, examples, annotation_step, PROPERTIES,
                                                    submitted_literature=submitted_literature,
                                                    structure_lookup_online=candidate_lookup_online,
                                                    literature_lookup_online=literature_lookup_online,
                                                    reference_basis=reference_basis, literature=literature,
                                                    progress=(lambda phase, done, total: report_candidate_progress(
                                                        phase, done, total, 86)) if emit else None,
                                                    **({"checkpoints": checkpoints.section("alignment_batches")}
                                                       if checkpoints is not None else {}))
        except CHANNEL_ERRORS as error:
            retained, screening = union, {"status": "failed", "reason": str(error), "excluded": [], "retained_count": len(union)}
        if checkpoints is not None and not structure_pending(screening):
            fields = ("evidence", "screening_status", *STRUCTURE_FIELDS)
            checkpoints.save("candidate_screening", {"screening": screening, "retained": [row["sequence_id"] for row in retained],
                             "rows": {row["sequence_id"]: {field: row[field] for field in fields if field in row} for row in union}},
                             identity=screening_signature)
    mining["screening"] = screening
    write_json(options.output / "screening.json", screening)
    evaluation = None
    if evaluate_properties:
        if emit:
            emit("run_progress", "working", progress=92, message="对筛选保留的候选预测活性、稳定性和可溶性")
        try:
            prediction_options = {}
            if checkpoints is not None:
                prediction_options["checkpoints"] = checkpoints.section("property_batches")
            if emit:
                labels = {"kcat": "活性预测", "tm": "热稳定性预测", "solubility": "可溶性预测"}
                prediction_options["candidate_report"] = lambda kind, done, total: report_candidate_progress(
                    labels[kind], done, total, 92)
            evaluation = prediction_rows(retained, examples, reaction, expression_host, **prediction_options)
        except CHANNEL_ERRORS as error:
            if checkpoints is not None:
                raise
            evaluation = {"status": "failed", "reason": str(error), "candidate_count": len(retained)}
        mining["property_prediction"] = evaluation
        write_json(options.output / "property_prediction.json", evaluation)
    if emit:
        emit("run_progress", "working", progress=97, message="生成综合排名")
    overall = integrated_rank(retained, ranking, weights, evaluation)
    mining["overall_ranking"] = overall
    write_json(options.output / "overall_ranking.json", overall)
    try:
        retained_ids = {row["sequence_id"] for row in retained}
        shortlist_ids = {row["sequence_id"] for row in ranking["shortlist"]}
        mining["p0_decision_input"] = {
            "candidate_ids": [row["sequence_id"] for row in union if row["sequence_id"] in retained_ids & shortlist_ids],
            "score_file": score_file.relative_to(ROOT).as_posix(),
            "excluded": {row["sequence_id"]: "filtered" if row["sequence_id"] not in retained_ids else "outside_r7_shortlist"
                         for row in union if row["sequence_id"] not in retained_ids & shortlist_ids},
        }
        decision = workbench_p0_decision(mining, "V6", emit=emit)
    except (OSError, ValueError) as error:
        decision = {"status": "unavailable", "reason": str(error)}
    mining["decision_ranking"] = decision
    write_json(options.output / "decision_ranking.json", decision)
    if references is not None:
        mining["submitted_reference_review"] = references
    save_reference_predictions(mining, examples)
    if references is not None:
        write_json(options.output / "submitted_reference_review.json", references)
    write_json(options.output / "union.json", union)
    write_json(options.output / "reaction.json", reaction)
    write_json(options.output / "r7_ranking.json", ranking)
    write_json(options.output / "structure_review.json", structure)
    return {"workflow": "multichannel", "case": f"mining_{key}", "target_reaction": request,
            "steps": [{"id": "reaction", "label": reaction.get("equation") or request, "candidates": union}],
            "candidate_pool": {"reaction": union}, "combination_ranking": {"count": 0}, "multichannel": mining}


def select_targets(args, config):
    declared = config["targets"]
    if not args.target:
        return declared
    chosen = {}
    index = None
    for value in args.target:
        value = value.strip()
        number = re.fullmatch(r"(?:RHEA:)?(\d+)", value, re.I)
        if number and number[1] in declared:
            chosen[number[1]] = declared[number[1]]
            continue
        from .drfp_index import resolve_query
        from .pipeline import resolve

        if index is None:
            index = read_json(drfp_path(args))
        query = value
        if not number and value.count(">") != 2:
            _, steps, _ = resolve(value)
            ids = steps[0].get("rhea", ()) if len(steps) == 1 else ()
            if len(ids) != 1:
                raise ValueError("Use one unambiguous Rhea reaction identifier or a complete reaction SMILES")
            query = steps[0].get("rhea_url", str(ids[0])).rsplit("/", 1)[-1]
        try:
            resolved = resolve_query(index, query)
        except ValueError:
            if not config.get("enriched_proteome") or getattr(args, "legacy_drfp", False):
                raise
            inventory = structure_inventory(drfp_path(args))
            key, target = plan_agent_target(value, "", index, inventory, config, resolve, strict=True)
            structural_retrieval(target, config["minimum_drfp_tanimoto"])
            target["blocked_channels"].setdefault("annotation", "该反应缺少当前检索范围内可核验的蛋白关联。")
            chosen[key] = target
            continue
        row = resolved["record"]
        key = str(row["rhea"]) if row else "smiles_" + fingerprint(resolved["reaction_smiles"])[:24]
        chosen[key] = declared.get(key, {
            "dynamic": True, "requested_input": value, "index_query": query, "reaction_record": row,
            "reaction_smiles": resolved["source_reaction_smiles"], "annotation_species": "",
            "similarity_protein_scope": config["protein_library_query"],
        })
    return chosen


def independently_cited_seeds(record, source, *, refresh, online=True):
    """Use citations attached to this exact Rhea match, independently of assay data."""
    from .mining_similarity import catalytic_annotation
    from .screening_retrieval import fetch_channel

    if record is None:
        raise ValueError("No unique Rhea record with independently cited reference sequences")
    directions = {record["rhea"], record["bidirectional"]}
    expression = " OR ".join(f"rhea:{identifier}" for identifier in sorted(directions | {record['master']}))
    response = fetch_channel(expression, source / "reference_pages", refresh=refresh, online=online)
    if not response["complete"]:
        raise ValueError(f"Independent UniProt reference search is incomplete: {response.get('error')}")
    references = []
    for row in response["records"]:
        ids = {int(part) for part in re.findall(r"\d+", row["Rhea ID"])}
        if ids.isdisjoint(directions) and record["opposite"] in ids:
            continue
        supports = catalytic_annotation(row["Catalytic activity"], record)
        pmids = sorted({pmid for support in supports for pmid in support["experimental_pubmed_for_source_reaction"]})
        if pmids:
            references.append({"accession": row["Entry"], "publication": f"https://pubmed.ncbi.nlm.nih.gov/{pmids[0]}/",
                               "publications": [f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/" for pmid in pmids],
                               "reference_reaction": f"RHEA:{record['rhea']}", "catalytic_annotations": supports})
    return references, {key: value for key, value in response.items() if key != "records"}


@contextmanager
def wait_for_ezhit_request(bundle, report):
    from tools.cci_job import JobStopped, workbench_stop_requested
    from .ezhit_full_worker import exclusive

    notified, monitor_url = False, None
    with ExitStack() as acquired:
        while True:
            if workbench_stop_requested():
                raise JobStopped
            try:
                acquired.enter_context(exclusive(bundle / "request.lock"))
                break
            except OSError as error:
                if error.errno not in {errno.EACCES, errno.EAGAIN, errno.EDEADLK} or getattr(error, "winerror", None) == 5:
                    raise
                if report:
                    if not notified:
                        report("ezhit", "queued", message="同一反应的 EzHit 任务正在运行，本次将复用它的结果。")
                        notified = True
                    metadata = bundle / "live_monitor.json"
                    try:
                        url = read_json(metadata).get("url") or ""
                    except FileNotFoundError:
                        url = ""
                    if url != monitor_url and re.fullmatch(r"http://127\.0\.0\.1:\d+/", url):
                        report("ezhit", "monitor", url=url)
                        monitor_url = url
                sleep(2)
        yield


def score_new_reaction(args, library, library_path, library_hash, query, output, minimum):
    """Use the full-length scorer only for a new input with no verified run."""
    from .ezhit_remote import configured_profile, run_cci
    from .mining_ezhit_cache import reuse_full_scores
    from .mining_ezhit_expansion import SCORE_FILES, exact_reaction_archives, locate_archive
    from .sources import readable_archive
    from .screening_assets import ASSETS, REVISIONS

    signature = fingerprint(json.dumps([library_hash, query, REVISIONS, {asset.name: asset.sha256 for asset in ASSETS},
                                        "native_full_fp32_author_reaction_v1"], sort_keys=True))
    base = getattr(args, "score_cache", AGENT_WORK / "ezhit_checkpoints")
    bundle = Path(os.environ.get("ENZYME_MINER_EZHIT_WRITE_ROOT", base)) / signature
    remote_result = bundle / "cci_result"
    marker = "resume_validation.json"
    manifest = bundle / "cci_job.json"
    launch_receipt = bundle / "launch_status.json"
    log = bundle / "inference.log"
    report = getattr(args, "report", None)
    managed = getattr(args, "infer_missing_ezhit", False)
    cache_only = (os.environ.get("ENZYME_MINER_EZHIT_CACHE_ONLY") == "1"
                  or getattr(args, "search_only", False) and not managed)

    def complete_archive():
        previous = base / signature / "cci_result"
        path = readable_archive([remote_result, previous], SCORE_FILES) or locate_archive(signature)
        if path and read_json(path / "status.json")["complete"]:
            return path
        if path == remote_result:
            published = locate_archive(signature)
            if published and read_json(published / "status.json")["complete"]:
                return published
        if readable_archive([bundle], SCORE_FILES) and read_json(bundle / "status.json")["complete"]:
            return bundle
        return None

    def receipt():
        return read_json(launch_receipt) if launch_receipt.is_file() else {}

    def needs_publication(path):
        state = receipt().get("status")
        return state == "publication_pending" or (path == remote_result and manifest.is_file() and state != "published")

    def reuse(path):
        result = reuse_full_scores(library, query, output, path, {}, minimum,
                                   expected_library_hash=library_hash, require_feature_versions=True)
        return {**result, "device": read_json(path / "status.json")["config"]["device"],
                "publication_url": receipt().get("publication_url")}

    if (archive := complete_archive()) and (cache_only or not needs_publication(archive)):
        return reuse(archive)
    if not (manifest.is_file() or (bundle / "status.json").is_file() or remote_result.is_dir()):
        for path, archived_query in exact_reaction_archives(query, library_hash):
            try:
                result = reuse_full_scores(library, archived_query, output, path, {}, minimum,
                                           expected_library_hash=library_hash, require_feature_versions=True)
            except (OSError, ValueError, KeyError):
                continue
            return {**result, "reaction_input": query, "archived_reaction_input": archived_query,
                    "device": read_json(path / "status.json")["config"]["device"]}
    if cache_only:
        return unavailable("缓存验收模式下未找到该反应与蛋白库的完整 EzHit 评分。")
    bundle.mkdir(parents=True, exist_ok=True)
    profile = configured_profile() if managed or getattr(args, "strict_library", False) else None
    with wait_for_ezhit_request(bundle, report):
        if (archive := complete_archive()) and not needs_publication(archive):
            return reuse(archive)
        query_path = bundle / "queries.json"
        if not query_path.is_file():
            write_json(query_path, [query])
        use_launcher = bool(managed or profile or manifest.is_file())
        result_dir = remote_result if use_launcher else bundle
        status_path = result_dir / "status.json"
        before = read_json(status_path)["full_length_scored"] if status_path.is_file() else 0
        monitor = None
        if use_launcher:
            cpu = local_ezhit_command(args, library_path, query_path, remote_result, device="cpu") if managed else None
            returncode, result_dir, monitor = run_cci(profile, bundle, library_path, query_path, log, report,
                                                       local_command=cpu)
            status_path = result_dir / "status.json"
        else:
            monitor = bundle / "monitor.html"
            returncode = run_local_ezhit(args, library_path, query_path, result_dir, log)
        launch = receipt()
        if not (result_dir / marker).is_file():
            reason = launch.get("reason") or f"EzHit 运行未完成（退出码 {returncode}）。"
            return {**unavailable(f"{reason} 日志：{log}"), "status": "incomplete", "prediction_attempted": True,
                    "library_sequences": len(library["proteins"]), "monitor": str(monitor) if monitor else None}
        result = reuse_full_scores(library, query, output, result_dir, {}, minimum, allow_incomplete=True,
                                   expected_library_hash=library_hash, require_feature_versions=True)
        final = read_json(status_path)
    new = max(0, final["full_length_scored"] - before)
    return {**result, "prediction_executed": new > 0, "prediction_reused": result["evaluated"] - new,
            "predictions_computed_this_run": new, "worker_status": str(status_path),
            "inference_log": str(log), "monitor": str(monitor) if monitor else None,
            "worker_terminal_failures": final["failed"], "device": final["config"]["device"],
            "publication_url": launch.get("publication_url"),
            "publication_pending": launch.get("status") == "publication_pending",
            "error": launch.get("reason") if returncode else None}


def local_ezhit_command(args, library_path, query_path, bundle, *, device):
    command = [str(args.ezhit_python.resolve()), "-u", "-m", "enzyme_miner.ezhit_full_worker",
               "--library", str(library_path.resolve()), "--query-file", str(query_path),
               "--model", str(args.ezhit.resolve()), "--output", str(bundle), "--dependencies",
               str(ROOT / "data" / "tools" / "sequence_audit_sources" / "deps"), "--device", device, "--seal",
               "--agent-contract"]
    weight_cache = args.ezhit / "prott5_cpu_float32"
    if weight_cache.is_dir():
        command.extend(("--weight-cache", str(weight_cache.resolve())))
    return command


def run_local_ezhit(args, library_path, query_path, bundle, log):
    from tools.cci_job import monitor_local_command, render_monitor

    if not args.ezhit_python.is_file():
        raise ValueError("本机缺少项目管理的 EzHit 模型环境，也没有配置 CCI 模型环境。")
    command = local_ezhit_command(args, library_path, query_path, bundle, device=args.device)
    environment = {"HF_HUB_OFFLINE": "1", "TRANSFORMERS_OFFLINE": "1"}
    monitor = bundle / "monitor.html"
    live = bundle / "live_monitor.json"
    live.unlink(missing_ok=True)
    report = getattr(args, "report", None)

    def report_url(url):
        write_json(live, {"url": url})
        if report:
            report("ezhit", "monitor", url=url)

    with monitor_local_command(command, cwd=ROOT, page=monitor, progress=bundle / "progress.json", log=log,
                               device=args.device, environment=environment, report_url=report_url,
                               memory_retry_output=bundle if args.device == "cpu" else None) as (code, view):
        status = bundle / "status.json"
        if code:
            state, detail = "本机 EzHit 任务中断", f"退出码 {code}"
        elif status.is_file() and read_json(status).get("complete") and (bundle / "resume_validation.json").is_file():
            state, detail = "本机 EzHit 计算已完成", str(bundle)
        else:
            state, detail = "本机 EzHit 输出待核验", str(bundle)
        render_monitor(monitor, state, detail=detail, finished=True, **view)
        return code


def keep_best_unconfirmed_ezhit(result, library, output, species):
    """Keep an exploratory lead when the scored target pool has no hit above the cutoff."""
    species = species.casefold().strip()

    def eligible(protein):
        return not species or any(matching_taxon(record, species) for record in protein.get("records", ()))

    if not result.get("evaluated") or any(eligible(row) for row in result["candidates"]):
        return result
    scores = read_json(output / "scores.json")
    best = min((key for key in scores if eligible(library["proteins"][key])),
               key=lambda key: (-scores[key]["probability"], key), default=None)
    if best is None:
        return {**result, "no_candidates_reason": "no_scored_sequences_for_requested_species"}
    lead = {**library["proteins"][best], "evidence": {**scores[best], "below_minimum_probability": True}}
    return {**result, "candidates": [*result["candidates"], lead], "exploratory_candidate_count": 1}


def default_library(args, config, source):
    if getattr(args, "library", None) is not None:
        return args.library
    if config.get("enriched_proteome"):
        return CURRENT_LIBRARY
    if args.channel == "ezhit" and getattr(args, "ezhit_mode", "verified-full") == "verified-full":
        return ROOT / "experiments" / "ezhit_full_protein_library.json.gz"
    return source / "protein_library.json"


def with_full_domains(union, sources, library_path):
    from .mining_pfam_cache import domain_evidence, interpro_crosswalk, load_scan

    if library_path.resolve() != CURRENT_LIBRARY.resolve():
        return union
    try:
        library, metadata = library_context(library_path)
        domains, _ = load_scan(library, metadata["sha256"])
        links = interpro_crosswalk(sources)
    except CHANNEL_ERRORS as error:
        for candidate in union:
            candidate["pfam_full_scan_status"] = "unavailable"
            candidate["pfam_full_scan_error"] = str(error)
        return union
    for candidate in union:
        if candidate["sequence_id"] not in library["proteins"]:
            candidate["pfam_full_scan_status"] = "outside_frozen_library"
            candidate["pfam_full_domains"] = []
            from .enzymind_p0_report import scanned_candidate
            candidate.update(scanned_candidate(candidate))
            continue
        rows = domain_evidence(domains.get(candidate["sequence_id"], ()), candidate["length"], links)
        candidate["pfam_full_scan_status"] = "hit" if rows else "no_hits"
        candidate["pfam_full_domains"] = rows
    return union


def annotation_retrieval(reaction, species, *, refresh=False, online=True, resolved=None):
    from .ncbi_candidates import sync_ncbi
    from .pipeline import ec_retrieval_plan, load_directions, resolve, retrieve, snapshot_key
    from .sources import candidate_catalogue_job, fetch

    key, (original,), _ = resolved or resolve(reaction)
    step = dict(original)
    cache_key = snapshot_key(key, species)
    catalogue_cached = (RAW / f"{cache_key}_{step['id']}_catalogue.json").is_file()
    step["ec_retrieval"] = ec_retrieval_plan(step, sync=online and (refresh or not catalogue_cached))
    used = {ec for ec in step["ec_retrieval"]["used_ec"] if all(field.isdigit() for field in ec.split("."))}
    directions = load_directions()
    provider_runs = {}
    rows, coverage = retrieve(key, step, directions, species)
    fetch_uniprot = refresh or not coverage.get("retrieval_complete")
    fetch_ncbi = refresh or not coverage.get("ncbi_search_complete")
    if online and fetch_uniprot:
        if job := candidate_catalogue_job(cache_key, step, species=species):
            provider_runs["uniprot"] = fetch(*job, refresh=refresh)
    if online and (fetch_uniprot or fetch_ncbi):
        sync_ncbi(cache_key, step, species, refresh_search=refresh)
        rows, coverage = retrieve(key, step, directions, species)
    for row in rows:
        row["sequence_id"] = fingerprint(row["sequence"])
        for evidence in row["retrieval_evidence"]:
            types = []
            if evidence.get("matched_annotations", {}).get("exact_reaction"):
                types.append("exact_reaction_annotation")
            if used.intersection(evidence.get("ec", ())):
                types.append("full_ec_annotation")
            for route in evidence.get("channels", ()):
                types.append({"ec": "protein_index_ec_match", "reaction": "reaction_text_query_match",
                              "name": "protein_name_query_match", "related_function": "related_function_query_match"
                              }.get(route, "protein_index_query_match"))
            if evidence.get("ncbi_mappings"):
                types.append("sequence_cross_reference")
            evidence["match_types"] = types or ["related_annotation_query_match"]
    complete = coverage.get("retrieval_complete") is True and coverage.get("ncbi_search_complete") is True
    explanation = None if complete else ("候选快照尚未完整下载。" if online else "本地快照未覆盖本次完整检索。")
    return {"complete": complete, "status": "complete" if complete else "incomplete", "error": explanation,
            "step": step, "species": species, "provider_runs": provider_runs, "coverage": coverage,
            "candidates": rows, "independent_seed_count": 0}


def frozen_annotation_retrieval(target, library, database, path, *, online=False, public_lookup=None):
    from .pipeline import ec_retrieval_plan

    _, (verified,), _ = target["annotation_plan"]
    step = dict(verified)
    step["ec_retrieval"] = ec_retrieval_plan(step, sync=False)
    codes = [code for code in step["ec_retrieval"]["used_ec"] if COMPLETE_EC.fullmatch(code)]
    identifiers = tuple(step.get("required_rhea_directions") or ()) + tuple(step["rhea"])
    aliases = annotation_index(path, database["sha256"])
    species = target["annotation_species"].casefold().strip()
    rows = {}
    for key, record, exact in annotation_links(aliases, identifiers, codes, opposite=step.get("opposite_rhea_id")):
        if species and not matching_taxon(record, species):
            continue
        row = rows.setdefault(key, {**library["proteins"][key], "retrieval_evidence": [], "exact_reaction_annotation": False})
        row["exact_reaction_annotation"] |= exact
        row["retrieval_evidence"].append({"accession": record["accession"], "source": record.get("source"),
                                          "match_types": ["exact_reaction_annotation" if exact else "full_ec_annotation"]})
    lookup = None
    experimental = []
    if public_lookup and (target.get("merge_public_candidates")
                          or not any(row["exact_reaction_annotation"] for row in rows.values())):
        public, lookup = public_lookup()
        for record in public:
            key = record["sequence_sha256"]
            candidate = rows.setdefault(key, {**record, "sequence_id": key, "length": len(record["sequence"]),
                                              "records": [], "retrieval_evidence": [],
                                              "exact_reaction_annotation": False})
            candidate["records"] = [*candidate.get("records", ()), record]
            candidate["exact_reaction_annotation"] |= record["exact_reaction_annotation"]
            candidate["retrieval_evidence"].extend(record["retrieval_evidence"])
            if record["evidence"] == "A" and record["pubmed"]:
                experimental.append({**record, "sequence_id": key})
    elif online and not any(row["exact_reaction_annotation"] for row in rows.values()):
        from .online_proteins import query_frozen_annotations

        records = [(key, record) for key, protein in library["proteins"].items() for record in protein["records"]
                   if record.get("database") == "UniProtKB" and (not species or matching_taxon(record, species))]
        lookup, updates = query_frozen_annotations(records, identifiers, codes, step.get("opposite_rhea_id"))
        for key, accession, exact in updates:
            row = rows.setdefault(key, {**library["proteins"][key], "retrieval_evidence": [], "exact_reaction_annotation": False})
            row["exact_reaction_annotation"] |= exact
            row["retrieval_evidence"].append({"accession": accession, "source": "UniProtKB",
                                              "scope": "live_annotation_same_sequence_version",
                                              "match_types": ["exact_reaction_annotation" if exact else "full_ec_annotation"]})
    complete = lookup is None or lookup["status"] in {"complete", "not_applicable"}
    return {"complete": complete, "status": ("complete" if rows else "no_hits") if complete else "incomplete",
            "error": lookup.get("reason") if lookup else None, "step": step, "candidates": list(rows.values()),
            "scope": "frozen_library", "database": database, "species": target["annotation_species"],
            "lookup": lookup, "experimental_references": experimental,
            "interactive_sequences_outside_frozen_library": sum(key not in library["proteins"] for key in rows)}


def frozen_reference_seeds(record, library, database, path):
    from .mining_similarity import catalytic_annotation

    identifiers = (record["rhea"], record["bidirectional"], record["master"])
    links = annotation_links(annotation_index(path, database["sha256"]), identifiers, opposite=record["opposite"])
    seeds, profiles = {}, {}
    for key, source, _ in links:
        evidence = catalytic_annotation(source.get("catalytic_activity") or "", record)
        pmids = sorted({pmid for entry in evidence for pmid in entry["experimental_pubmed_for_source_reaction"]})
        if not pmids:
            continue
        seeds.setdefault(key, {"accession": source["accession"], "sequence": library["proteins"][key]["sequence"],
                               "name": source.get("protein_name") or source["accession"],
                               "organism": source.get("organism", ""), "pdb": source.get("pdb", ()),
                               "pfam": source.get("pfam"), "interpro": source.get("interpro"), "evidence": "A",
                               "sequence_id": key, "pubmed": pmids,
                               "sequence_sha256": key, "publication": f"https://pubmed.ncbi.nlm.nih.gov/{pmids[0]}/",
                               "provider": database, "catalytic_annotations": evidence})
        for pfam in re.findall(r"PF\d{5}", str(source.get("pfam") or "")):
            if key not in profiles.setdefault(pfam, []):
                profiles[pfam].append(key)
    return seeds, profiles


def store_channel(work, channel, query, run, *, database=None):
    started, elapsed = datetime.now(timezone.utc).isoformat(), perf_counter()
    try:
        result = run()
    except CHANNEL_ERRORS as error:
        result = {"status": "failed", "complete": False, "error": str(error) or type(error).__name__, "candidates": []}
    output = work / channel / query
    output.mkdir(parents=True, exist_ok=True)
    hits = result.pop("candidates")
    write_json(output / "candidates.json", hits)
    write_json(output / "status.json", {
        "channel": channel, "started_at_utc": started, "elapsed_seconds": perf_counter() - elapsed,
        "candidate_count": len(hits), "candidate_sha256": digest(output / "candidates.json"), "query": query,
        **({"database": database} if database else {}), **result})
    print(channel, query, result["status"], len(hits), flush=True)


def unavailable(reason):
    return {"status": "unavailable", "complete": False, "error": reason, "candidates": []}


def audit(work, cases, library_path=None):
    """Load positives only after recording the digest of every completed retrieval output."""
    frozen = {}
    for query in cases:
        frozen[query] = {}
        for channel in CHANNELS:
            folder = work / channel / query
            candidate_path, status_path = folder / "candidates.json", folder / "status.json"
            if not candidate_path.is_file() or not status_path.is_file():
                continue
            status = read_json(status_path)
            snapshot = digest(candidate_path)
            if status.get("candidate_sha256", snapshot) != snapshot:
                raise ValueError(f"{channel} {query} candidates disagree with the frozen digest")
            frozen[query][channel] = (status, snapshot, read_json(candidate_path))
    from .retrieval_acceptance import positives_for

    from .ezhit_full_worker import read_library

    library = read_library(library_path)[0] if library_path is not None else None
    report = {}
    for query, items in frozen.items():
        if not cases[query].get("audit_case"):
            report[query] = {"status": "no_frozen_assay_labels"}
            continue
        positives = positives_for(cases[query]["audit_case"])
        channels = {}
        positive_sets = {}
        for channel, (status, sha, proteins) in items.items():
            by_hash = {row["sequence_id"]: row["accession"] for row in proteins}
            resolved = {accession: by_hash.get(fingerprint(row["sequence"])) for accession, row in positives.items()}
            positive_sets[channel] = {accession for accession, hit in resolved.items() if hit}
            channels[channel] = {"candidate_sha256": sha, "status": status["status"],
                                 "complete": status["complete"], "candidate_count": len(proteins),
                                 "known_positives": len(positives), "known_positive_hits": len(positive_sets[channel]),
                                 "recall_lower_bound": len(positive_sets[channel]) / len(positives),
                                 "positive_accession_matches": resolved}
            if channel == "homology":
                seeds = {row.get("sequence_sha256") for row in status.get("seeds", {}).values()}
                channels[channel]["seed_positive_exact_sequence_overlap"] = sorted(
                    accession for accession, row in positives.items() if fingerprint(row["sequence"]) in seeds)
        if "annotation" in positive_sets:
            seen = positive_sets["annotation"]
            annotation_complete = channels["annotation"]["complete"]
            baseline_candidates = {row["sequence_id"] for row in items["annotation"][2]}
            for channel, row in channels.items():
                if channel != "annotation":
                    difference = {protein["sequence_id"] for protein in items[channel][2]} - baseline_candidates
                    row["candidate_sequences_absent_from_annotation_output"] = len(difference)
                    row["positives_absent_from_annotation_output"] = sorted(positive_sets[channel] - seen)
                    row["annotation_baseline_complete"] = annotation_complete
        report[query] = {"channels": {channel: channels.get(channel, {"status": "not_run"}) for channel in CHANNELS}}
        if library is not None:
            report[query]["shared_homology_ezhit_library"] = {
                "manifest_sha256": digest(library_path), "complete": library["complete"],
                "assay_positives_present": sorted(accession for accession, row in positives.items()
                                                  if fingerprint(row["sequence"]) in library["proteins"]),
                "assay_positives": len(positives)}
            presence = set(report[query]["shared_homology_ezhit_library"]["assay_positives_present"])
            for channel, item in channels.items():
                item["known_positives_in_frozen_library"] = len(presence)
                item["positives_recalled_within_frozen_library"] = sorted(positive_sets[channel] & presence)
    write_json(work / "recall_audit.json", report)


def download(path, url, *, online=True):
    if not path.exists():
        if not online:
            raise ValueError(f"本地缺少可核验的参考酶或家族文件 {path.name}")
        try:
            raw, headers = pull(url)
        except OSError as error:
            raise ValueError(f"Cannot download {path.name} from {url}: {error}") from error
        if path.suffix == ".hmm" and raw.startswith(b"\x1f\x8b"):
            raw = gzip.decompress(raw)
        path.write_bytes(raw)
        write_json(path.with_suffix(path.suffix + ".meta.json"),
                   {"url": url, "sha256": digest(path),
                    "release": headers.get("interpro-version") or headers.get("x-uniprot-release")
                    or headers.get("Last-Modified")})
    return provenance(path)


def prepare_references(entries, source, *, online=True, fetch_profiles=True):
    from .mining_homology import read_seeds

    source.mkdir(parents=True, exist_ok=True)
    for entry in entries:
        accession = entry["accession"]
        download(source / f"{accession}.json", f"https://rest.uniprot.org/uniprotkb/{accession}.json", online=online)
    seeds, profiles = read_seeds(entries, source)
    for name in profiles:
        api = f"https://www.ebi.ac.uk/interpro/api/entry/pfam/{name}/"
        if fetch_profiles or online:
            download(source / f"{name}.json", api, online=online)
        if fetch_profiles:
            download(source / f"{name}.hmm", api + "?annotation=hmm", online=online)
    return seeds, profiles


def prepare(source, chebi, cases):
    """Acquire the documented public reaction and seed resources for a fresh checkout."""
    from .sources import fetch, rhea_search_job, rhea_table_job

    source.mkdir(parents=True, exist_ok=True)
    chebi.parent.mkdir(parents=True, exist_ok=True)
    for job in (rhea_search_job("rhea-reactions.tsv"), rhea_table_job("rhea-directions.tsv")):
        if not (RAW / job[0]).is_file():
            fetch(*job)
        provenance(RAW / job[0])
    restore_chebi(chebi.parent, online=True)
    provenance(chebi)
    download(source / "rhea2uniprot_sprot.tsv",
             "https://ftp.expasy.org/databases/rhea/tsv/rhea2uniprot_sprot.tsv")
    for target in cases.values():
        entries = target.get("seeds")
        if target.get("dynamic"):
            entries, _ = independently_cited_seeds(target["reaction_record"], source, refresh=False)
        prepare_references(entries, source)


def run_channel(args, config, cases=None):
    work, source = args.output.resolve(), args.sources.resolve()
    online = getattr(args, "online", True)
    search_only = getattr(args, "search_only", False)
    if cases is None:
        cases = select_targets(args, config)
    work.mkdir(parents=True, exist_ok=True)
    if args.channel == "all":
        manifest = dispatch(args, config, cases, work)
        receipts = {}
        for key in cases:
            channels = {}
            for channel, run in manifest["channels"].items():
                detail = run["targets"][key]
                status = read_json(work / detail["status_file"]) if "status_file" in detail else detail
                rows = read_json(work / detail["candidate_file"]) if "candidate_file" in detail else []
                channels[channel] = {**status, "candidates": rows}
            dest = work / "unions" / f"{key}.json"
            union = with_full_domains(candidate_union(channels), source, default_library(args, config, source))
            write_json(dest, union)
            rank_file = work / "r7_ranking" / f"{key}.json"
            ranking = rank_mined_union(channels, union, work / "ezhit" / key / "scores.json",
                                       reranker=getattr(args, "r7_reranker", None) or DEFAULT_R7_RERANKER)
            write_json(rank_file, ranking)
            receipts[key] = {"candidate_count": len(union), "file": dest.relative_to(work).as_posix(),
                             "sha256": digest(dest), "r7_ranking_file": rank_file.relative_to(work).as_posix(),
                             "r7_ranking_sha256": digest(rank_file)}
        write_json(work / "union_manifest.json", receipts)
        return
    if args.channel == "audit":
        library = default_library(args, config, source) if args.library or config.get("enriched_proteome") else None
        audit(work, cases, library)
        return
    if args.channel == "prepare":
        prepare(source, args.chebi, cases)
        return
    if args.channel == "library":
        if config.get("enriched_proteome"):
            from .mining_multispecies import freeze_multispecies

            library = freeze_multispecies(config, source, refresh=args.refresh)
        else:
            library = freeze_uniprot_library(config["protein_library_query"], source / "proteome_pages",
                                             refresh=args.refresh)
        source.mkdir(parents=True, exist_ok=True)
        write_json(source / "protein_library.json", library)
        write_json(work / "library_receipt.json", manifest_receipt(source / "protein_library.json", library))
        return
    active = {}
    lib_path = default_library(args, config, source)
    current = lib_path.resolve() == CURRENT_LIBRARY.resolve()
    if current:
        library, database = getattr(args, "frozen_context", None) or library_context(lib_path)
        if database["sha256"] != CURRENT_SHA256 or not database["complete"]:
            raise ValueError("The current protein library does not match its frozen version")
        args.strict_library = True
    else:
        database = None
    for key, target in cases.items():
        if reason := target.get("blocked_channels", {}).get(args.channel):
            store_channel(work, args.channel, key, lambda: unavailable(reason), database=database)
        else:
            active[key] = target
    cases = active
    if not cases:
        return
    if args.channel == "annotation":
        for key, target in cases.items():
            def search():
                if target.get("dynamic") and target["reaction_record"] is None and not target.get("annotation_plan"):
                    return {"status": "unresolved_rhea", "complete": False, "candidates": [],
                            "error": "No unique Rhea match for the input structures"}
                if current and search_only:
                    return frozen_annotation_retrieval(target, library, database, lib_path,
                                                       online=getattr(args, "candidate_lookup_online", False),
                                                       public_lookup=getattr(args, "public_reaction_lookup", None))
                result = annotation_retrieval(f"RHEA:{key}", target["annotation_species"], refresh=args.refresh,
                                              online=online, resolved=target.get("annotation_plan"))
                return in_library(result, library, database) if current else result

            store_channel(work, args.channel, key, search, database=database)
        return
    if args.channel == "ezhit" and args.ezhit_mode == "verified-full":
        from .ezhit_full_worker import read_library
        from .mining_ezhit_cache import reuse_full_scores
        from .mining_ezhit_expansion import EXPANDED_TARGETS, expanded_scores

        lib_path = default_library(args, config, source)
        if current:
            library_hash = database["sha256"]
        else:
            library, library_hash = read_library(lib_path)
        receipt = manifest_receipt(lib_path, library)
        write_json(work / "ezhit_library_receipt.json", {**receipt, "library_content_sha256": library_hash})
        bundle = args.ezhit_results or (FULL_MULTI if config.get("enriched_proteome") or
                                       lib_path.resolve() == MULTI_LIBRARY.resolve() else FULL_SINGLE)
        inputs = args.ezhit_inputs or ROOT / "experiments" / "ezhit_full_hydrolysis_inputs.json"
        input_queries = {row["id"]: row for row in read_json(inputs)}
        cache = {}
        for key, target in cases.items():
            def search():
                output = work / "ezhit" / key
                minimum = config["minimum_ezhit_probability"]
                if current and key in EXPANDED_TARGETS and not args.ezhit_results and not target.get("supplied_structure"):
                    query = input_queries.get(key) or {"id": key, "reaction_smiles": target["reaction_smiles"]}
                    return expanded_scores(library, query, output, minimum)
                if key in input_queries and not target.get("dynamic") and not target.get("supplied_structure"):
                    return reuse_full_scores(library, input_queries[key], output, bundle, cache, minimum,
                                             expected_library_hash=library_hash if getattr(args, "strict_library", False) else None)
                query = {"id": key, "reaction_smiles": target["reaction_smiles"]}
                if args.ezhit_results:
                    return reuse_full_scores(library, query, output, bundle, cache, minimum)
                scores = score_new_reaction(args, library, lib_path, library_hash, query, output, minimum)
                if getattr(args, "infer_missing_ezhit", False):
                    scores = keep_best_unconfirmed_ezhit(scores, library, output, target["annotation_species"])
                return scores

            store_channel(work, "ezhit", key, search, database=database)
        return
    if args.channel == "reaction_similarity" and not args.legacy_drfp:
        from .drfp_index import query_index
        from .mining_similarity import reaction_retrieval

        index_path = drfp_path(args)
        index = read_json(index_path)
        index_sha = digest(index_path)
        for key, target in cases.items():
            def search():
                if current and not args.drfp_index:
                    return full_similarity(target, key, config["minimum_drfp_tanimoto"], library, database, index)
                if target.get("structure_only"):
                    return {"complete": True, "status": "complete", "candidates": [],
                            "structural_lookup": target["structural_lookup"],
                            "association_status": "structural_similarity_only"}
                matched = query_index(index, target.get("index_query", f"RHEA:{key}"), config["minimum_drfp_tanimoto"])
                inputs = {"master": matched["query_rhea_master"], "reaction_smiles": matched["query_smiles"]}
                adapted = {**index, "complete": True, "excluded": [], "versions": index["tools"]}
                result = reaction_retrieval(inputs, adapted, config["minimum_drfp_tanimoto"], source / "reaction_pages",
                                            protein_scope=target["similarity_protein_scope"], refresh=args.refresh, online=online)
                reasons = sorted({row["error"]["reason"] for row in result.get("queries", ()) if row.get("error")})
                if "structural_lookup" in target:
                    result["structural_lookup"] = target["structural_lookup"]
                return {**result, "index_sha256": index_sha, "index_reactions": len(index["reactions"]),
                        "source_coverage": index["coverage"], "sources": index["source_files"],
                        "error": "；".join(reasons) if reasons else None}

            store_channel(work, "reaction_similarity", key, search, database=database)
        return
    if args.channel in {"reaction_similarity", "ezhit"}:
        from .mining_similarity import build_reaction_index, reaction_retrieval

        index_path = source / "reaction_index.json"
        index = read_json(index_path) if index_path.exists() and not args.rebuild_index else {}
        if index.get("schema") != 1:
            index = build_reaction_index(config["reaction_index"], RAW / "rhea-reactions.tsv",
                                         RAW / "rhea-directions.tsv", args.chebi,
                                         source / "rhea2uniprot_sprot.tsv" if
                                         (source / "rhea2uniprot_sprot.tsv").is_file() else None)
            write_json(index_path, index)
        if index["scope"] != config["reaction_index"]:
            raise ValueError("Rebuild the local DRFP index for the configured reaction scope")
        indexed = {str(row["rhea"]): row for row in index["reactions"]}
        if args.channel == "reaction_similarity":
            for key, target in cases.items():
                query = indexed.get(key, {"rhea": key})
                store_channel(work, args.channel, key, lambda: reaction_retrieval(
                    query, index, config["minimum_drfp_tanimoto"], source / "reaction_pages",
                    protein_scope=target["similarity_protein_scope"], refresh=args.refresh))
            return
        if missing := cases.keys() - indexed.keys():
            raise ValueError(f"Missing full Rhea structures for EzHit: {', '.join(sorted(missing))}")
    from .ezhit_full_worker import read_library

    lib_path = default_library(args, config, source)
    if current:
        library_hash = database["sha256"]
    else:
        library, library_hash = read_library(lib_path)
    write_json(work / f"{args.channel}_library_receipt.json",
               {**manifest_receipt(lib_path, library), "library_content_sha256": library_hash})
    if args.channel == "homology":
        from .mining_homology import homology_retrieval, read_seeds
        from .mining_pfam_cache import load_scan

        scan_loader = (lambda: load_scan(library, library_hash)) if current else None

        for key, target in cases.items():
            def search():
                reference_query = None
                if current and search_only and (examples := target.get("interactive_references")):
                    seeds = {row["sequence_id"]: row for row in examples}
                    profiles = {}
                    for checksum, row in seeds.items():
                        for profile in set(re.findall(r"PF\d{5}", str(row.get("pfam") or ""))):
                            profiles.setdefault(profile, []).append(checksum)
                    reference_query = {"scope": "references_selected_before_retrieval", "seeds": len(seeds)}
                elif (current and search_only and not target.get("reaction_record")
                      and retrieval_revision()[0] != "original"):
                    return unavailable("无可核验参考，独立检索通道照常执行。")
                elif target.get("dynamic") and current and search_only:
                    seeds, profiles = frozen_reference_seeds(target["reaction_record"], library, database, lib_path)
                    reference_query = {"scope": "frozen_library", "cited_seeds": len(seeds)}
                    if not seeds and (lookup := getattr(args, "public_reaction_lookup", None)):
                        records, receipt = lookup()
                        seeds = {row["sequence_sha256"]: row for row in records
                                 if row["evidence"] == "A" and row["pubmed"]}
                        for checksum, row in seeds.items():
                            for profile in row["pfam"]:
                                profiles.setdefault(profile, []).append(checksum)
                        reference_query.update(public=receipt, public_cited_seeds=len(seeds))
                    if not seeds:
                        return {**unavailable("本地蛋白库中没有与目标反应匹配且带实验文献的参考酶。"),
                                "status": "no_cited_reference", "reference_query": reference_query}
                elif target.get("dynamic"):
                    entries, reference_query = independently_cited_seeds(target["reaction_record"], source,
                                                                         refresh=args.refresh, online=online)
                    if not entries:
                        return {"status": "no_cited_reference", "complete": False, "candidates": [],
                                "reference_query": reference_query}
                    seeds, profiles = prepare_references(entries, source, online=online, fetch_profiles=not current)
                else:
                    seeds, profiles = (prepare_references(target["seeds"], source, online=online and not search_only,
                                                         fetch_profiles=not current)
                                       if getattr(args, "prepare_declared_references", False)
                                       else read_seeds(target["seeds"], source))
                result = homology_retrieval(seeds, profiles, library, args.mmseqs, source, work / args.channel / key,
                                            hmmer_deps=args.hmmer_deps, indexed=current or getattr(args, "mmseqs_index", False),
                                            scan_loader=scan_loader,
                                            database_folder=ROOT / "results/phase3_final/expanded_homology/mmseqs_databases" if current else None,
                                            **config["sequence_thresholds"])
                return {**result, "reference_query": reference_query,
                        "error": "；".join(f"{tool} {error}" for tool, error in result["errors"].items()) or None}

            store_channel(work, args.channel, key, search, database=database)
    else:
        from .mining_ezhit import model_retrieval

        queries = [{"id": key, "reaction_smiles": indexed[key]["reaction_smiles"]} for key in cases]
        model_retrieval(library, queries, work / "ezhit", args.ezhit, args.ezhit_python,
                        minimum=config["minimum_ezhit_probability"], batch_size=args.batch_size, device=args.device)


def dispatch(args, config, cases, output, emit=None):
    """Persist each channel independently, including when other channels fail."""
    started = datetime.now(timezone.utc).isoformat()
    summaries, sequences = {}, {}
    parallel = getattr(args, "search_only", False)
    if parallel and not getattr(args, "frozen_context", None):
        try:
            args.frozen_context = library_context(CURRENT_LIBRARY)
        except CHANNEL_ERRORS:
            pass

    def inspect(channel, before, error=None):
        targets, found = {}, {}
        for key in cases:
            folder = output / channel / key
            status_path, candidates = folder / "status.json", folder / "candidates.json"
            try:
                if error:
                    raise ValueError(error)
                if not status_path.is_file():
                    raise ValueError("missing channel result")
                receipt = read_json(status_path)
                if receipt["channel"] != channel or receipt["query"] != key:
                    raise ValueError("Channel checkpoint belongs to a different request")
                candidate_hash = digest(candidates) if candidates.is_file() else None
                if candidate_hash is None or candidate_hash != receipt.get("candidate_sha256"):
                    raise ValueError("Candidate file checksum mismatch")
                if channel == "ezhit" and receipt.get("scores_sha256"):
                    if digest(folder / "scores.json") != receipt["scores_sha256"]:
                        raise ValueError("EzHit score file checksum mismatch")
                targets[key] = {"status": receipt["status"], "complete": receipt["complete"],
                                "candidate_count": receipt["candidate_count"],
                                "candidate_file": candidates.relative_to(output).as_posix(),
                                "candidate_sha256": candidate_hash, "error": receipt.get("error"),
                                "status_file": status_path.relative_to(output).as_posix()}
                if database := receipt.get("database"):
                    found[channel, key] = {row["sequence_id"] for row in read_json(candidates)}
                    targets[key]["database"] = database
                if receipt.get("publication_pending"):
                    targets[key]["publication_pending"] = True
            except (*CHANNEL_ERRORS, TypeError, AttributeError) as caught:
                targets[key] = {"status": "failed", "complete": False, "error": str(caught) or type(caught).__name__}
        return {"seconds": perf_counter() - before, "targets": targets}, found

    def invoke(channel):
        before = perf_counter()
        if getattr(args, "resume_channels", False):
            summary, found = inspect(channel, before)
            if all(row["complete"] and not row.get("publication_pending") for row in summary["targets"].values()):
                for row in summary["targets"].values():
                    row["reused_checkpoint"] = True
                return summary, found
        child = copy(args)
        child.channel = channel
        error = None
        try:
            run_channel(child, config, cases)
        except CHANNEL_ERRORS as caught:
            error = str(caught) or type(caught).__name__
        return inspect(channel, before, error)

    def snapshot():
        return {"started_at_utc": started, "execution": "parallel" if parallel else "sequential",
                "complete": len(summaries) == len(CHANNELS) and all(
                    detail["complete"] for result in summaries.values() for detail in result["targets"].values()),
                "targets": {key: target.get("requested_input", f"RHEA:{key}") for key, target in cases.items()},
                "channels": {channel: summaries[channel] for channel in CHANNELS if channel in summaries}}

    def collect(channel, result):
        summary, found = result
        summaries[channel] = summary
        sequences.update(found)
        write_json(output / "run_manifest.json", snapshot())
        if emit:
            for key, detail in summary["targets"].items():
                emit(channel, detail["status"], target=key, complete=detail["complete"],
                     candidate_count=detail.get("candidate_count", 0),
                     elapsed_seconds=summary["seconds"], reason=detail.get("error"),
                     candidate_file=(output / detail["candidate_file"]).relative_to(ROOT).as_posix()
                     if detail.get("candidate_file") and output.is_relative_to(ROOT) else None)

    if parallel:
        with ThreadPoolExecutor(max_workers=len(CHANNELS)) as executor:
            futures = {}
            for channel in CHANNELS:
                if emit:
                    emit(channel, "running", candidate_count=0)
                futures[executor.submit(invoke, channel)] = channel
            for future in as_completed(futures):
                channel = futures[future]
                collect(channel, future.result())
    else:
        for channel in CHANNELS:
            if emit:
                emit(channel, "running", candidate_count=0)
            collect(channel, invoke(channel))
    for (channel, key), found in sequences.items():
        others = set().union(*(items for (other, target), items in sequences.items() if other != channel and target == key))
        summary = summaries[channel]["targets"][key]
        summary["exclusive_candidates"] = len(found - others)
        if ("annotation", key) in sequences:
            summary["additional_vs_annotation"] = len(found - sequences["annotation", key])
        summary["overlap_comparison_complete"] = all(result["targets"][key]["complete"] for result in summaries.values())
    manifest = snapshot()
    write_json(output / "run_manifest.json", manifest)
    return manifest


def main():
    if sys.argv[1:] == ["--check-runtime"]:
        from importlib.metadata import version
        from .ezhit_remote import configured_profile

        options = agent_options(AGENT_WORK, False)
        from importlib.util import find_spec

        print(json.dumps({"rdkit": version("rdkit"), "drfp": version("drfp"), "r7_reranker": DEFAULT_R7_RERANKER,
                          "mmseqs_available": options.mmseqs.is_file(),
                          "hmmer_bundle_available": options.hmmer_deps.is_dir() or find_spec("pyhmmer") is not None,
                          "ezhit_archive": FULL_MULTI.is_dir(),
                          "ezhit_runtime_available": options.ezhit_python.is_file(),
                          "ezhit_cci_configured": configured_profile() is not None}, indent=2))
        return
    parser = argparse.ArgumentParser(description=__doc__)
    runtime = agent_options(AGENT_WORK, False)
    parser.add_argument("channel", choices=("prepare", "library", *CHANNELS, "all", "audit"))
    parser.add_argument("--config", required=True, type=Path)
    parser.add_argument("--target", action="append", help="Rhea number, resolved reaction equation, or complete reaction SMILES.")
    parser.add_argument("--sources", type=Path, default=ROOT / "data" / "phase3")
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--library", type=Path)
    parser.add_argument("--mmseqs-index", action="store_true", help="Build the persistent prefilter index for the selected library.")
    parser.add_argument("--chebi", type=Path, default=ROOT / "data" / "compatibility_stage2" / "sources" / CHEBI_SDF)
    parser.add_argument("--mmseqs", type=Path, default=runtime.mmseqs)
    hmmer_deps = runtime.hmmer_deps
    parser.add_argument("--hmmer-deps", type=Path, default=hmmer_deps if hmmer_deps.is_dir() else None)
    parser.add_argument("--ezhit", type=Path, default=runtime.ezhit)
    parser.add_argument("--ezhit-mode", choices=("verified-full", "author"), default="verified-full")
    parser.add_argument("--ezhit-results", type=Path, help="Override the verified score bundle for the selected library.")
    parser.add_argument("--ezhit-inputs", type=Path)
    parser.add_argument("--ezhit-python", type=Path, default=runtime.ezhit_python)
    parser.add_argument("--batch-size", type=int, default=32)
    parser.add_argument("--device", default="cpu")
    parser.add_argument("--refresh", action="store_true")
    parser.add_argument("--rebuild-index", action="store_true")
    parser.add_argument("--legacy-drfp", action="store_true", help="Use the original six-reaction pilot index.")
    parser.add_argument("--drfp-index", type=Path, help="Query a specific verified expanded DRFP index.")
    parser.add_argument("--r7-reranker", choices=RERANKERS,
                        help=f"Reranking for the all workflow. Default: {DEFAULT_R7_RERANKER}.")
    args = parser.parse_args()
    if args.r7_reranker not in {None, "r7"} and args.channel != "all":
        parser.error("--r7-reranker requires the all workflow")
    try:
        run_channel(args, read_json(args.config))
    except (OSError, ValueError, KeyError, json.JSONDecodeError) as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
