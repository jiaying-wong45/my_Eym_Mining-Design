"""Plan and execute the enzyme-mining tools for a supported research request."""

import hashlib
from io import StringIO
import re
from concurrent.futures import ThreadPoolExecutor
from copy import deepcopy

from .compound_names import CHINESE, identity_snapshot, matching_compound_aliases, normalize_reaction_names, reaction_form_options
from .deepseek import summarize
from .discovery import expand_analogy, publication_leads
from .kegg import reaction_confirmation, recover_reactions
from .literature_review import pending_literature
from .long_sequence import valid_protein_sequence
from .ncbi_candidates import sync_ncbi
from .pipeline import (
    ec_retrieval_plan, literature_proteins, load_directions, ncbi_fasta_description, read_candidate, read_json, resolve,
    resolve_curated, run, snapshot_key, step_source, unmatched_step, verified_fasta, verified_snapshot,
)
from .prediction_materials import apply_prediction_materials, prediction_material_requests
from .reactions import (
    LITERATURE, NO_REACTION_CONFIRMATION, RHEA_ID, ReactionAmbiguous, ReactionCatalogUnavailable,
    ReactionChainMismatch, ReactionDetailsRequired, ReactionNotFound, chain_equations, equation_parts, find_reaction, lookup_filename,
    lookup_query, match_catalog, parse_catalog, reviewed_direction_accessions, separate_equations, suggest_reactions,
)
from .review import METRICS, prepare_ranking
from .seeds import (
    NCBI_ID, NUCLEOTIDE_ID, UNIPROT_ID, accession_job, annotated_proteins, examples, normalize_ebi_protein,
    normalize_seed_identifier, nucleotide_feature_job, protein_crossref_job, protein_prefix_job, sequence_checksum_job,
    submitted_sequence, uniref_members, uniref_seed_job,
)
from .sources import (
    CASES, QUERY_ONLY, RAW, candidate_catalogue_job, digest, fetch, literature_sequence_jobs, queries, report_download, rhea_search_job,
    rhea_table_job, uniprot_search,
)
from .structures import StructureSearch

GOALS = {
    "kcat": ("kcat", "活性", "周转数"),
    "km": ("km", "米氏常数"),
    "tm": ("tm", "稳定性", "耐热", "熔解温度"),
    "solubility": ("solubility", "可溶性", "可溶表达"),
    "specificity": ("specificity", "特异性", "选择性"),
}
UNVERIFIED_COMPOUND_NAME = {"no_exact_name", "no_chebi_identifier", "not_cached", "source_unavailable",
                            "unverified_chebi_identifier"}


class ReactionChoicesRequired(ValueError):
    def __init__(self, steps):
        super().__init__("请确认可能的反应路径后继续。")
        self.steps = steps

    @classmethod
    def for_multichannel(cls, request, choices):
        return cls([{"step": "reaction", "label": request, "equation": request,
                     "choices": choices, "resume_multichannel": True}])


def reaction_detail(step, equation, message, events):
    try:
        left, _, right = equation_parts(equation)
    except ValueError:
        left = right = []
    names = {name for _, name in left + right}
    name_events = [event for event in events if event["tool"] in {"resolve_compound_name", "lookup_chebi_forms"}
                   and event.get("input_name") in names]
    uncertain = {event["input_name"] for event in name_events
                 if event["status"] in UNVERIFIED_COMPOUND_NAME | {"ambiguous", "too_broad"}}
    name_states = {event["status"] for event in name_events}
    alias_review_names = sorted({event["input_name"] for event in name_events
                                 if event["status"] in UNVERIFIED_COMPOUND_NAME and CHINESE.search(event["input_name"])}
                                - {event["input_name"] for event in name_events if event["status"] == "ambiguous"})
    alias_suggestions = {event["input_name"]: event["options"] for event in events
                         if event["tool"] == "suggest_compound_name" and event["input_name"] in alias_review_names}
    if "too_broad" in name_states:
        message += " 部分名称涵盖的化合物较多，请提供具体形态或 ChEBI 编号。"
    if "source_unavailable" in name_states or "unverified_chebi_identifier" in name_states:
        message += " 部分化合物名称或 ChEBI 结构关系暂时无法联网核验。"
    lookup_states = {event["status"] for event in events if event["tool"] == "lookup_rhea_reaction"}
    if "source_unavailable" in lookup_states:
        message += " Rhea 这次未能完成联网核对，可暂用有向编号或完整反应 SMILES。"
    elif "no_match" in lookup_states:
        message += " Rhea 联网查询也没有找到能核实该反应式的记录。"
    return {"step": step, "label": equation, "equation": equation, "choices": [], "issue": message,
            "names_to_check": sorted(uncertain), "scope": "reaction",
            "alias_review_names": alias_review_names, "alias_suggestions": alias_suggestions,
            "has_reaction_identifier_or_equation": bool(names or RHEA_ID.fullmatch(equation.strip()))}


class LiteratureTextsRequired(ValueError):
    def __init__(self, papers):
        super().__init__("请补充文献材料，或选择直接继续筛选。")
        self.papers = papers


class PredictionMaterialsRequired(ValueError):
    def __init__(self, requests, checkpoint):
        super().__init__("请确认如何处理缺失的预测值后继续筛选。")
        self.requests = requests
        self.checkpoint = checkpoint


def finish_prediction_review(checkpoint, *, structures=None, emit=None):
    result = deepcopy(checkpoint["result"]) if structures is not None else checkpoint["result"]

    def record(tool, status, **details):
        event = {"tool": tool, "status": status, **details}
        result["tool_trace"].append(event)
        if emit:
            emit(event)

    if structures is not None:
        if structures:
            record("run_progress", "working", progress=93, message="根据补充结构重算活性")
            applied = apply_prediction_materials(result, structures)
            record("supplement_prediction", "applied", structures=applied,
                   remaining_gaps=len(prediction_material_requests(result)))
        else:
            record("supplement_prediction", "skipped", remaining_gaps=len(prediction_material_requests(result)))
    record("run_progress", "working", progress=96, message="汇总组合分数并生成排序")
    result["combination_ranking"] = prepare_ranking(result, checkpoint["requested_weights"])
    record("rank_combinations", "ok", count=result["combination_ranking"]["count"])
    record("benchmark", "ok", eligible=result["benchmark"]["eligible"])
    if checkpoint.get("online_summary") and (summary := summarize(result)):
        result["llm_summary"] = summary
        record("summarize_with_deepseek", summary["status"], model=summary["model"],
               reason=summary.get("reason"))
    record("run_progress", "working", progress=100, message="分析完成")
    return result


def apply_reaction_choices(steps, choices, record):
    for step_id, rhea_id in choices.items():
        step = next((item for item in steps if item["id"] == step_id), None)
        selected = next((candidate for candidate in (step or {}).get("reaction_choices", ())
                         if candidate["rhea_id"] == rhea_id), None)
        if not selected:
            raise ValueError(f"{step_id} 的 RHEA:{rhea_id} 已不在当前匹配选项中，请重新确认反应。")
        match = selected["record"]
        prefix, separator, _ = step["label"].partition(" · ")
        label = prefix + separator + match["label"] if separator else match["label"]
        step.setdefault("input_equation", step["equation"])
        step.update({field: value for field, value in match.items() if field not in {"id", "label", "stage"}})
        step.update(label=label, source_case=f"rhea_{rhea_id}", source_step=match["id"],
                    selected_reaction=rhea_id, reaction_ambiguous=False, seed_recoverable=False)
        step.pop("resolution_error")
        step.pop("reaction_choices")
        if evidence := selected.get("direction_evidence"):
            step["direction_evidence"] = evidence
        record("select_reaction", "ok", step=step_id, rhea_id=rhea_id, equation=step["equation"])


def review_reaction_choices(steps, choices, sync, record):
    selections = dict(choices)
    candidates = [step for step in steps if step.get("reaction_choices")]
    identifiers = set()
    for step in candidates:
        for option in step["reaction_choices"]:
            reaction = option["record"]
            identifiers.update(reaction["required_rhea_directions"] or ())
            if opposite := reaction.get("opposite_rhea_id"):
                identifiers.add(opposite)
    if not identifiers:
        return selections

    filename = "rhea2uniprot_sprot.tsv"
    if sync and sync != QUERY_ONLY:
        fetch(*rhea_table_job(filename), timeout=20)
    try:
        checksum = read_json(RAW / f"{filename}.meta.json", {}).get("sha256")
        annotations = (reviewed_direction_accessions(RAW / filename, checksum, tuple(sorted(identifiers)))
                       if checksum else None)
    except (OSError, ValueError, KeyError):
        annotations = None
    if sync == QUERY_ONLY and any(not (annotations or {}).get(value) for value in identifiers):
        from .online_proteins import reviewed_direction_lookup

        try:
            missing = sorted(value for value in identifiers if not (annotations or {}).get(value))
            annotations = {**(annotations or {}), **reviewed_direction_lookup(missing)}
            filename = "UniProtKB online"
        except (OSError, ValueError, TypeError, KeyError):
            pass
    if annotations is None:
        record("review_reaction_direction", "source_unavailable", source=filename)
        return selections

    for step in candidates:
        accepted = []
        excluded = []
        for option in step["reaction_choices"]:
            reaction = option["record"]
            forward = sorted({accession for direction in reaction["required_rhea_directions"] or ()
                              for accession in annotations[direction]})
            opposite_id = reaction["opposite_rhea_id"]
            opposite = annotations.get(opposite_id, [])
            status = ("supported" if forward else "opposite_only" if opposite and reaction["role"] != "chemical"
                      else "unconfirmed")
            evidence = {"status": status, "rhea_id": option["rhea_id"], "accessions": forward,
                        "opposite_rhea_id": opposite_id, "opposite_accessions": opposite}
            record("review_reaction_direction", status, step=step["id"], source=filename, **{
                name: value for name, value in evidence.items() if name != "status"
            })
            if status == "opposite_only" and not option.get("requires_confirmation"):
                excluded.append(evidence)
            else:
                accepted.append({**option, "direction_evidence": evidence})
        step["reaction_choices"] = accepted
        if excluded:
            step["excluded_reaction_directions"] = excluded
            if selections.get(step["id"]) in {item["rhea_id"] for item in excluded}:
                selections.pop(step["id"])
        if (len(accepted) == 1 and excluded and not accepted[0].get("requires_confirmation")
                and accepted[0]["direction_evidence"]["status"] == "supported"):
            selections.setdefault(step["id"], accepted[0]["rhea_id"])
        elif not accepted:
            step["resolution_error"] = "可核验的酶学注释只支持相反方向。当前方向缺少可用的酶学证据。"
    return selections


def is_reaction(text):
    if RHEA_ID.fullmatch(text):
        return True
    try:
        for expression in chain_equations(text) or [text]:
            lhs, _, rhs = equation_parts(expression)
            if not all(any(any(c.isalpha() for c in name) for _, name in side) for side in (lhs, rhs)):
                return False
    except ValueError:
        return False
    return True


def interpret(request):
    prompt = request.strip()
    lower = prompt.casefold()
    names = {
        "ctp": ("ctp", "胞苷三磷酸"),
        "penicillin_g": ("penicillin_g", "penicillin g", "青霉素 g", "青霉素g"),
    }
    if resolve_curated(prompt):
        reaction = prompt
    else:
        pieces = [
            re.sub(r"^(?:请|帮我|分析|筛选|对|研究)+\s*", "", piece.strip())
            for piece in re.split(r"[，。；;\n]+|,\s+(?=[^,]*(?:权重|top\s*\d))", prompt, flags=re.I)
        ]
        candidates = [piece for piece in pieces if is_reaction(piece)]
        if candidates:
            reaction = "\n".join(candidates)
        else:
            mention = [key for key, labels in names.items() if any(label in lower for label in labels)]
            if len(mention) != 1:
                raise ValueError("请输入底物 → 产物的反应式、Rhea 编号或案例名称。")
            reaction = CASES[mention[0]]["target"]
    weights = {}
    for key, terms in GOALS.items():
        labels = "|".join(map(re.escape, terms))
        explicit = re.search(rf"(?:{labels})\s*(?:[=:：]\s*|权重\s*)\s*(\d+(?:\.\d+)?)(%)?", lower)
        if explicit:
            weights[key] = float(explicit[1]) / (100 if explicit[2] else 1)
        elif any(label in lower for label in terms):
            weights[key] = 1.0
    top = re.search(r"(?:top\s*|前\s*)(\d+)\s*(?:条|个)?", lower)
    return reaction, weights, int(top[1]) if top else None


def is_cascade_request(request):
    if not any(separator in request for separator in "，。；;\r\n,"):
        return False
    try:
        reaction, _, _ = interpret(request)
        return bool(chain_equations(reaction))
    except ValueError:
        return False


def execute_cascade_plan(plan, request, weights, limit, options, references, record, trace, checkpoints, *, prior=None):
    from .cascade_analysis import complete_cascade_structures, refresh_cascade_references, run_cascade, step_checkpoint
    from .reactions import find_literature

    case, steps, _ = plan
    for step in steps:
        identifier = step.get("rhea_direction_id")
        if not identifier or step.get("resolution_error") or step.get("experiments"):
            continue
        literature = find_literature(f"RHEA:{identifier}")
        if literature:
            (_, (curated,), _) = literature
            for field in ("doi", "experiments", "sequence_snapshot", "sequence_accessions"):
                if field in curated:
                    step[field] = curated[field]
    if references:
        attach_seeds(case, steps, references, options["sync"], record,
                     protein_lookup_online=options["protein_lookup_online"])
    pending = []
    for step in steps:
        if step.get("resolution_error") and step["role"] != "chemical":
            item = reaction_detail(step["id"], step.get("input_equation", step["equation"]), step["resolution_error"], trace)
            item.update(label=step["label"], choices=step.get("reaction_choices", ()), cascade_step=True,
                        excluded=step.get("excluded_reaction_directions", ()))
            pending.append(item)

    def analyze(step):
        step_position = steps.index(step)
        identifier = step.get("rhea_direction_id") or step.get("selected_reaction")
        if not identifier and step.get("rhea_url"):
            identifier = step["rhea_url"].rsplit("/", 1)[-1]
        identifier = int(identifier) if str(identifier).isdigit() else None
        structure = step.get("reaction_smiles")
        fallback_scope = {"cascade_seed_search": 1} if not identifier else {}
        child_checkpoint = step_checkpoint(checkpoints, step, {**options, **fallback_scope})
        if child_checkpoint is not None:
            if cached := child_checkpoint.load("step_result"):
                return cached

        def child_emit(event):
            fields = {**event}
            tool, status = fields.pop("tool"), fields.pop("status")
            if tool == "run_progress":
                span = 78 / len(steps)
                fields["progress"] = round(12 + span * (step_position + fields["progress"] / 100))
                fields["message"] = f"{step['label']} · {fields['message']}"
            record(tool, status, **fields)

        resolved = (step.get("source_case", case), [deepcopy(step)],
                    "literature_match" if step.get("doi") else "rhea_match")
        arguments = {**options, "emit": child_emit, "checkpoints": child_checkpoint,
                     "_resolved_analysis": resolved}
        report = None
        if identifier or structure:
            try:
                step_examples = ",".join(protein["accession"] for protein in step.get("seed_records", ()))
                report = execute(step["equation"] if identifier else structure, workflow="auto", confirmed_rhea=identifier,
                                 seed_examples=step_examples, **arguments)
            except (ReactionNotFound, ReactionChoicesRequired):
                record("cascade_step", "fallback", step=step["id"], label=step["label"])
        if report is None:
            # The single-reaction analysis consumes the same confirmed reaction and its literature evidence.
            report = execute(step["equation"], workflow="analysis", _cascade_seed_search=True,
                             **{**arguments, "r7_reranker": None})
        mining = report.get("multichannel")
        complete = (mining["complete"] and bool(mining["overall_ranking"]["ranking"]) if mining is not None
                    else any(report["candidate_pool"].values()) and all(
                        row.get("cascade_seed_retrieval", {}).get("status", "complete") == "complete"
                        for row in report["steps"]))
        if child_checkpoint is not None and complete:
            child_checkpoint.save("step_result", report)
        return report

    def refresh_reference(previous, step):
        child = step_checkpoint(checkpoints, step, {**options, "literature_reference_refresh": 1})
        return refresh_cascade_references(previous, step, options["species"], work=child,
                                          evaluate_properties=options["exploratory_models"], emit=record)

    def refresh_structure(detail, rows, step):
        child = step_checkpoint(checkpoints, step, {**options, "cascade_structure_completion": 1})
        references = {row["sequence"]: row for row in step.get("seed_records", ()) if row.get("sequence")}
        for row in literature_proteins(step, options["species"]):
            if row["evidence"] == "A" and row.get("literature_source"):
                references[row["sequence"]] = row

        def progress(phase, completed, total):
            span = 78 / len(steps)
            position = steps.index(step)
            record("run_progress", "working", progress=round(12 + span * (position + 0.9)),
                   message=f"{step['label']} · {phase}", completed=completed, total=total)

        return complete_cascade_structures(detail, rows, list(references.values()), work=child, progress=progress,
                                           online=options["candidate_lookup_online"])

    result = run_cascade(plan, request, weights, limit, pending, analyze, emit=record, checkpoints=checkpoints,
                         species=options["species"], prior=prior, refresh_reference=refresh_reference,
                         refresh_structure=refresh_structure)
    return {**result, "request": request, "tool_trace": trace}


def resolve_nucleotide_seed(identifier, sync, record):
    accession = identifier.upper()
    path, job = nucleotide_feature_job(accession)
    if sync:
        receipt = fetch(*job, timeout=20)
        report_download(receipt)
        record("fetch_nucleotide_cds", "error" if "errors" in receipt else "ok",
               file=receipt["file"], cache_hit=receipt.get("cache_hit", False))
    try:
        metadata = read_json(path.with_suffix(".ft.meta.json"), {})
        if metadata.get("requested_url") not in job[1] or metadata.get("sha256") != digest(path):
            raise ValueError("CDS 注释未通过校验")
        with path.open(encoding="utf-8") as handle:
            matched, proteins = annotated_proteins(handle, accession)
    except (OSError, ValueError, AttributeError) as error:
        detail = "暂未取得可校验的 NCBI CDS 注释。" if sync else "本地没有可校验的 CDS 注释，请勾选「联网补齐候选与结构数据」。"
        raise ValueError(f"示例酶「{identifier}」是核酸编号。{detail}也可直接填写蛋白编号。") from error
    if not matched or not proteins:
        raise ValueError(f"核酸编号「{identifier}」暂无可核验的 CDS 蛋白编号，请直接填写蛋白编号。")
    if len(proteins) != 1:
        choices = "、".join(proteins[:8])
        raise ValueError(f"核酸编号「{identifier}」对应 {len(proteins)} 个蛋白。请指定目标蛋白，例如 {choices}。")
    protein = proteins[0]
    record("resolve_nucleotide_seed", "ok", submitted=identifier, nucleotide=matched, protein=protein,
           source=metadata["requested_url"], file=path.name)
    return protein


def seed_database_records(job, sync, record, tool):
    path, request = job
    if sync:
        receipt = fetch(*request, timeout=18)
        report_download(receipt)
        record(tool, "error" if "errors" in receipt else "ok", file=path.name,
               cache_hit=receipt.get("cache_hit", False), errors=receipt.get("errors", []))
    snapshot = verified_snapshot(path)
    if snapshot is None and not sync and path.name.endswith("_catalogue.json"):
        legacy = path.with_name(path.name.removesuffix("_catalogue.json") + ".json")
        snapshot = verified_snapshot(legacy)
    return (snapshot or {}).get("results", ())


class SeedRecordUnavailable(ValueError):
    pass


def read_exact_seed(identifier, registered, sync, record):
    if identifier.casefold() in registered:
        return registered[identifier.casefold()]
    path, job = accession_job(identifier)
    receipt = {}
    if sync:
        receipt = fetch(*job, timeout=18)
        report_download(receipt)
        record("fetch_seed", "error" if "errors" in receipt else "ok",
               file=receipt["file"], cache_hit=receipt.get("cache_hit", False),
               source=receipt.get("requested_url"), errors=receipt.get("errors", []))
    if path.suffix == ".json":
        doc = normalize_ebi_protein(verified_snapshot(path))
        if not isinstance(doc, dict):
            doc = {}
        if doc and "results" in doc:
            records = doc["results"]
            status = read_json(path.with_name(path.name + ".meta.json"), {})
            if len(records) == 1 and status.get("total_hits") == 1 and status.get("complete", True):
                doc = records[0]
            elif records:
                options = "、".join(row["primaryAccession"] for row in records[:5])
                raise ValueError(f"示例酶「{identifier}」对应多个蛋白记录，请指定编号，例如 {options}。")
        if doc and doc.get("primaryAccession"):
            if UNIPROT_ID.fullmatch(identifier.upper()) and identifier.upper() not in {
                doc["primaryAccession"], *doc.get("secondaryAccessions", ()),
            }:
                raise ValueError(f"数据库返回的蛋白记录与示例酶编号 {identifier} 不一致。")
            row = read_candidate(doc, {"rhea": []}, {}, path.name)
            if row:
                row["literature_citations"] = [
                    {"title": citation["title"], "doi": links.get("DOI"), "pmid": links.get("PubMed")}
                    for reference in doc.get("references", [])
                    if (citation := reference.get("citation", {})).get("title")
                    if (links := {link["database"]: link["id"] for link in citation.get("citationCrossReferences", [])})
                    and (links.get("DOI") or links.get("PubMed"))
                ][:12]
                return row
    else:
        accession = identifier.upper()
        matches = [(key, sequence) for key, sequence in verified_fasta(path).items()
                   if key == accession or ("." not in accession and key.partition(".")[0] == accession
                                            and NCBI_ID.fullmatch(key) and "." in key)]
        if len(matches) == 1 and valid_protein_sequence(matches[0][1]):
            versioned, sequence = matches[0]
            if accession != versioned:
                record("resolve_protein_version", "ok", submitted=identifier, protein=versioned)
            crossref_job = protein_crossref_job(versioned)
            references = seed_database_records(crossref_job, sync, record, "fetch_seed_crossref")
            matching = [entry for entry in references if entry.get("sequence", {}).get("value") == sequence
                        and any(item.get("database") in {"EMBL", "RefSeq"}
                                and (item.get("id") == versioned or any(prop.get("value") == versioned
                                     for prop in item.get("properties", [])))
                                for item in entry.get("uniProtKBCrossReferences", []))]
            if len(matching) == 1 and (row := read_candidate(matching[0], {"rhea": []}, {}, crossref_job[0].name)):
                record("resolve_seed_crossref", "ok", protein=versioned, uniprot=row["accession"])
                return row
            name, organism = ncbi_fasta_description(path, versioned)
            return {"accession": versioned, "name": name, "organism": organism, "sequence": sequence, "ec": [],
                    "source_file": path.name, "source": f"https://www.ncbi.nlm.nih.gov/protein/{versioned}"}
    errors = receipt.get("errors", [])
    if not sync:
        detail = "本地暂无可校验记录，联网可以补查。"
    elif errors and all(re.search(r"(?:returned error: |HTTP Error )(404|410)\b", item["error"]) for item in errors):
        detail = "已查询的数据库入口未找到该记录。请核对编号及版本。"
    elif errors:
        detail = "联网已开启。本次数据库请求失败或返回了不可用的数据，已尝试备用入口。"
    else:
        detail = "数据库未提供与该编号匹配的可用完整序列。"
    raise SeedRecordUnavailable(f"未核验到示例酶 {identifier} 的完整蛋白记录。{detail}")


def complete_protein_prefix(lookup, identifier, sync, record):
    provider, prefix, path, job = lookup
    if sync:
        receipt = fetch(*job, timeout=12)
        report_download(receipt)
        record("lookup_protein_prefix", "error" if "errors" in receipt else "ok", prefix=prefix,
               source=provider, file=path.name, errors=receipt.get("errors", []))
    data = verified_snapshot(path)
    if data is None and provider == "uniprot" and not sync:
        legacy = path.with_name(path.name.removesuffix("_catalogue.json") + ".json")
        if (data := verified_snapshot(legacy)) is not None:
            path = legacy
    if not isinstance(data, dict):
        detail = "数据库请求暂未返回补全结果。" if sync else "请开启联网查询，或填写完整编号。"
        raise ValueError(f"暂无法核验示例酶「{identifier}」的补全结果。{detail}")
    if provider == "uniprot":
        metadata = read_json(path.with_name(path.name + ".meta.json"), {})
        total = metadata.get("total_hits") if metadata.get("complete", True) else None
        accessions = [row.get("primaryAccession", "") for row in data.get("results", ())]
        options = sorted({accession for accession in accessions if accession.startswith(prefix)
                          and len(accession) == len(prefix) + 1 and UNIPROT_ID.fullmatch(accession)})
    else:
        search = data.get("esearchresult", {})
        count = search.get("count", "")
        total = int(count) if isinstance(count, str) and count.isdecimal() else None
        options = sorted({accession for accession in search.get("idlist", ()) if NCBI_ID.fullmatch(accession)
                          and "." in accession and accession.partition(".")[0].startswith(prefix)})
        if search.get("errorlist") or search.get("warninglist"):
            total = None
    if total == 1 and len(options) == 1:
        return options[0]
    if len(options) > 1 or (total is not None and total > 1):
        choices = f"，例如 {'、'.join(options)}" if options else ""
        raise ValueError(f"示例酶「{identifier}」匹配多个蛋白编号{choices}。请填写所需的完整编号。")
    if total == 0:
        raise ValueError(f"数据库未找到以「{prefix}」开头的蛋白编号。请核对输入。")
    raise ValueError(f"暂无法确认示例酶「{identifier}」的编号是否唯一。请填写完整编号。")


def resolve_seed(identifier, registered, sync, record):
    normalized = normalize_seed_identifier(identifier)
    lookup = protein_prefix_job(normalized)
    is_complete = UNIPROT_ID.fullmatch(normalized) or NCBI_ID.fullmatch(normalized)
    if not normalized.endswith("*") and (not lookup or is_complete or normalized.casefold() in registered):
        try:
            row = read_exact_seed(normalized, registered, sync, record)
        except SeedRecordUnavailable:
            if not lookup:
                raise
        else:
            if is_complete and normalized != identifier.strip().upper():
                record("resolve_protein_completion", "ok", submitted=identifier, protein=normalized)
            return row
    if not lookup:
        raise ValueError(f"示例酶「{identifier}」的前缀太短或格式不明确。请提供更多编号字符。")
    completed = complete_protein_prefix(lookup, identifier, sync, record)
    row = read_exact_seed(completed, registered, sync, record)
    record("resolve_protein_completion", "ok", submitted=identifier, protein=completed)
    return row


def lookup_submitted_accession(identifier, record):
    from .online_proteins import query_protein

    accession = normalize_seed_identifier(identifier)
    if not (NUCLEOTIDE_ID.fullmatch(accession) or UNIPROT_ID.fullmatch(accession) or NCBI_ID.fullmatch(accession)
            or protein_prefix_job(accession)):
        raise ValueError("本地未找到该记录，请填写蛋白编号或完整氨基酸序列。")
    record("run_progress", "working", progress=9, message="联网核对提交的示例酶编号与序列")
    return query_protein(accession)


def seed_family_lookup(seeds, sync, record):
    names = set()
    accessions = set()
    for seed in seeds:
        accession = seed["accession"]
        is_uniprot = UNIPROT_ID.fullmatch(accession)
        if not is_uniprot and not seed.get("source", "").startswith("https://www.ncbi.nlm.nih.gov/protein/"):
            continue
        name = re.sub(r"^(?:putative|probable|predicted)\s+", "", seed["name"].strip(), flags=re.I)
        if (5 <= len(name) <= 120 and name != accession
                and name.casefold() not in {"uncharacterized protein", "hypothetical protein"}):
            names.add(name)
        if not is_uniprot:
            continue
        clusters = seed_database_records(uniref_seed_job(accession), sync, record, "fetch_seed_uniref")
        for cluster in clusters:
            result = uniref_members(cluster, online=sync)
            member_ids = {value.partition(".")[0] for member in result["records"]
                          for value in member.get("accessions", ()) if UNIPROT_ID.fullmatch(value.partition(".")[0])}
            accessions.update(member_ids - {accession})
            if record:
                record("fetch_seed_uniref_members", "ok" if result["complete"] else "incomplete",
                       cluster=cluster["id"], expected_members=cluster["memberCount"], downloaded=len(result["records"]),
                       uniprot_accessions=len(member_ids), error=result["error"])
    return sorted(names), sorted(accessions)


def resolve_example_sequence(sequence, entry, known, sync, record):
    if not valid_protein_sequence(sequence):
        raise ValueError("蛋白序列含无效字符，请提供氨基酸序列。")
    matches = {row["accession"]: row for row in known.values() if row.get("sequence") == sequence}
    if entry.startswith(">"):
        header = entry.splitlines()[0][1:].split()
        if header and (identifier := normalize_seed_identifier(header[0])):
            if UNIPROT_ID.fullmatch(identifier) or NCBI_ID.fullmatch(identifier):
                try:
                    row = resolve_seed(identifier, known, sync, record)
                except (OSError, ValueError):
                    pass
                else:
                    if row.get("sequence") == sequence:
                        matches[row["accession"]] = row
    if matches:
        return list(matches.values())

    entries = seed_database_records(sequence_checksum_job(sequence), sync, record, "lookup_sequence_checksum")
    identifiers = {accession for row in entries if row.get("sequence", {}).get("value") == sequence
                   for accession in row.get("uniProtKBAccessions", ())}
    accessions = sorted({item.partition(".")[0] for item in identifiers if UNIPROT_ID.fullmatch(item.partition(".")[0])})
    for start in range(0, len(accessions), 30):
        batch = accessions[start:start + 30]
        fingerprint = hashlib.sha256(",".join(batch).encode()).hexdigest()[:20]
        name = f"seed_sequence_annotations_{fingerprint}_catalogue.json"
        job = RAW / name, (name, [uniprot_search(" OR ".join(f"accession:{value}" for value in batch), 500)],
                           "UniProt CC BY 4.0")
        records = seed_database_records(job, sync, record, "lookup_sequence_annotations")
        for row in records:
            ids = {row["primaryAccession"], *row.get("secondaryAccessions", ())}
            if ids.intersection(batch) and row.get("sequence", {}).get("value") == sequence:
                if protein := read_candidate(row, {"rhea": []}, {}, name):
                    matches[protein["accession"]] = protein
        if not records:
            # A batch search can fail while the per-accession snapshot or EBI mirror is available.
            for accession in batch:
                try:
                    protein = read_exact_seed(accession, known, False, record)
                except (OSError, ValueError):
                    continue
                if protein.get("sequence") == sequence:
                    matches[protein["accession"]] = protein
    if not matches and sync and accessions:
        for accession in accessions:
            try:
                protein = read_exact_seed(accession, known, True, record)
            except (OSError, ValueError):
                continue
            if protein.get("sequence") == sequence:
                matches[protein["accession"]] = protein
                break
    if not matches:
        raise ValueError("未取得与提交序列完全相同的蛋白注释。")
    return list(matches.values())


def seed_reaction_evidence(step, protein, directions):
    accession = protein["accession"]
    if any(item["accession"] == accession and item.get("evidence", "A") == "A"
           for item in [*step.get("experiments", ()), *step.get("alternatives", ())]):
        return 3, "本步已核验实验文献"

    target_ids = set(step.get("rhea", ()))
    required = set(step.get("required_rhea_directions") or ())
    opposite = step.get("opposite_rhea_id")
    match = (0, "")
    for annotation in protein.get("reactions", ()):
        numbers = set(annotation.get("rhea", ())) | set(annotation.get("physiological_rhea", ()))
        if opposite in numbers and required.isdisjoint(numbers):
            continue
        masters = set(annotation.get("rhea_master", ())) | {directions.get(number, number) for number in numbers}
        if not target_ids.isdisjoint(masters):
            if required and not required.isdisjoint(numbers):
                return 3, "Rhea 反应及方向与蛋白催化注释一致"
            match = (2, "Rhea 反应与蛋白催化注释一致")
            continue
        if not annotation.get("equation"):
            continue
        for equation in (step.get("input_equation"), step.get("equation")):
            if not equation:
                continue
            try:
                left, _, right = equation_parts(equation)
                known_left, _, known_right = equation_parts(annotation["equation"])
            except ValueError:
                continue
            if not match[0] and set(left) <= set(known_left) and set(right) <= set(known_right):
                match = (2, "目标底物和产物与蛋白催化注释一致")
    return match


def attach_seeds(key, steps, references, sync, record, *, protein_lookup_online=False):
    active = [step for step in steps if step["role"] != "chemical"]
    if not active:
        return
    known = {}
    for item in [*LITERATURE, *active]:
        for protein in [*literature_proteins(item), *literature_proteins(item, alternatives=True)]:
            for label in (protein["name"], protein["accession"]):
                known[label.casefold()] = protein
    directions = load_directions()
    examples_by_input = {}
    for index, entry in enumerate(dict.fromkeys(references), 1):
        sequence = submitted_sequence(entry)
        label = f"氨基酸序列 {index}" if sequence is not None else entry
        try:
            if sequence is not None:
                proteins = resolve_example_sequence(sequence, entry, known, sync, record)
            else:
                identifier = normalize_seed_identifier(entry)
                try:
                    if NUCLEOTIDE_ID.fullmatch(identifier.upper()):
                        identifier = resolve_nucleotide_seed(identifier, sync, record)
                    proteins = [resolve_seed(identifier, known, sync, record)]
                except (OSError, ValueError):
                    if sync or not protein_lookup_online:
                        raise
                    proteins = [lookup_submitted_accession(entry, record)]
        except (OSError, ValueError) as error:
            record("match_seed_reaction", "unavailable", submitted=label, message=str(error))
        else:
            examples_by_input[label] = proteins

    for step in active:
        if not step.get("resolution_error"):
            continue
        supported = [option["rhea_id"] for option in step.get("reaction_choices", ())
                     if option["record"]["role"] != "chemical"
                     and any(seed_reaction_evidence(option["record"], protein, directions)[0]
                             for proteins in examples_by_input.values() for protein in proteins)]
        if len(supported) == 1:
            apply_reaction_choices(steps, {step["id"]: supported[0]}, record)

    for submitted, proteins in examples_by_input.items():
        matched = False
        for step in active:
            if step.get("reaction_ambiguous"):
                continue
            evidence = [(seed_reaction_evidence(step, protein, directions), protein) for protein in proteins]
            for (strength, basis), protein in sorted(
                evidence, key=lambda item: (item[0][0], bool(item[1].get("reviewed"))), reverse=True
            ):
                if not strength:
                    continue
                seeds = step.setdefault("seed_records", [])
                if protein["accession"] not in {seed["accession"] for seed in seeds}:
                    seeds.append(protein)
                matched = True
                record("match_seed_reaction", "ok", submitted=submitted, step=step["id"], label=step["label"],
                       accession=protein["accession"], basis=basis)
        if not matched:
            record("match_seed_reaction", "unmatched", submitted=submitted,
                   message="没有足够证据将该示例酶分配到某一步，相关步骤将自动查找参考酶。")

    for step in active:
        if not (seeds := step.get("seed_records")):
            continue
        record("attach_seed", "ok", step=step["id"], accessions=[protein["accession"] for protein in seeds])
        if step.get("resolution_error") and not step.get("seed_recoverable"):
            continue
        current = set(step.get("lookup", ()))
        annotated = {
            ec for protein in seeds for ec in [*protein.get("ec", []), protein.get("family_ec")]
            if ec and re.fullmatch(r"\d+\.\d+\.\d+\.\d+", ec)
        }
        names, homologs = [], []
        if step.get("seed_recoverable") and step.get("resolution_error") and not annotated:
            names, homologs = seed_family_lookup(seeds, sync, record)
        if step.get("seed_recoverable") and (annotated or names or homologs) and step.get("resolution_error"):
            step["reaction_lookup_note"] = step.pop("resolution_error")
            step["discovery_method"] = "provided_reference"
        if annotated - current or names or homologs:
            base, source = step_source(key, step)
            step["lookup"] = sorted(annotated | current)
            if names:
                step["terms"] = names
            if homologs:
                step["seed_homolog_accessions"] = homologs
            fingerprint = hashlib.sha256(",".join([*step["lookup"], *names, *homologs]).encode()).hexdigest()[:12]
            step["source_case"] = f"seed_{base}_{fingerprint}"
            step["source_step"] = source["id"]


def resolve_with_refresh(reaction, sync, record, *, confirm_reaction=False, query_only=False, compound_aliases=None):
    input_equations = separate_equations(reaction)
    compound_aliases = matching_compound_aliases(reaction, compound_aliases)
    normalized = reaction
    ambiguous_aliases = set()
    unknown_aliases = set()
    direction_checks = {}
    identifiers = {}
    compound_options = {}
    sugar_form_hints = []

    def public_direction(identifier):
        from .online_reactions import rhea_record

        if identifier not in direction_checks:
            try:
                direction_checks[identifier] = rhea_record(identifier)
            except (OSError, ValueError, KeyError, TypeError) as failure:
                direction_checks[identifier] = None
                record("lookup_rhea_directions", "source_unavailable", rhea_id=identifier, reason=str(failure))
        return direction_checks[identifier]

    def record_name_lookup(tool, status, **fields):
        if tool == "resolve_compound_name":
            name = fields["input_name"]
            if status == "ambiguous":
                ambiguous_aliases.add(name)
            elif status in UNVERIFIED_COMPOUND_NAME and CHINESE.search(name):
                unknown_aliases.add(name)
        record(tool, status, **fields)

    def alias_note(equations):
        names = set()
        if ambiguous_aliases:
            for equation in equations:
                if not RHEA_ID.fullmatch(equation):
                    left, _, right = equation_parts(equation)
                    names.update(name for _, name in [*left, *right] if name in ambiguous_aliases)
        return f" 别名「{'、'.join(sorted(names))}」对应多个化合物，请填写标准全称或 ChEBI 编号。" if names else ""

    def describe_unmatched(plan, error, equations):
        if confirm_reaction and len(equations) == 1 and len(unknown_aliases) == 1 and not ambiguous_aliases:
            name = next(iter(unknown_aliases))
            options = suggest_reactions(equations[0], unresolved_name=name)
            if 0 < len(options) <= 5:
                record("suggest_compound_name", "needs_confirmation", input_name=name, options=[{
                    "chebi": option["compound_matches"][0]["chebi"], "rhea_id": option["rhea_id"],
                    "equation": option["record"]["equation"],
                } for option in options])
        if error:
            if sugar_form_hints and isinstance(error, ReactionNotFound):
                raise ReactionAmbiguous("请核对该糖在反应中使用的具体形态和方向。", sugar_form_hints)
            if note := alias_note(equations):
                raise type(error)(f"{error}{note}") from error
            raise error
        for step in plan[1]:
            if step.get("resolution_error"):
                step["resolution_error"] += alias_note([step["equation"]])
        return plan

    def local_suggestions(text):
        nonlocal sugar_form_hints
        if suggestions := suggest_reactions(text):
            if all(choice.get("uses_sugar_form_hint") for choice in suggestions):
                sugar_form_hints = suggestions
                return []
            return suggestions
        return reaction_confirmation(text)

    def keep_choices(text, choices, plan):
        if plan is None:
            raise ReactionAmbiguous("请核对数据库给出的具体参与物、构型和方向。", choices)
        for step in plan[1]:
            if step.get("seed_recoverable") and step["equation"] == text:
                step.update(reaction_choices=choices, reaction_ambiguous=True, seed_recoverable=False,
                            resolution_error="请确认该步的具体参与物和反应方向。")

    def attempt():
        try:
            plan = resolve(reaction, normalized=normalized)
        except ReactionChainMismatch as error:
            return None, input_equations, error
        except ReactionNotFound as error:
            return None, [normalized], error
        if normalized != reaction and len(plan[1]) == 1:
            plan[1][0].setdefault("input_equation", reaction)
        return plan, [step["equation"] for step in plan[1] if step.get("seed_recoverable")], None

    def download_result(receipt, tool):
        succeeded = "errors" not in receipt
        record(tool, "ok" if succeeded else "source_unavailable", file=receipt["file"],
               errors=receipt.get("errors", []))
        return succeeded

    plan, missing, error = attempt()
    if sync and query_only and plan and len(plan[1]) == 1:
        step = plan[1][0]
        snapshot = step.get("rhea_snapshot")
        if (plan[2] == "rhea_match" and snapshot and not step.get("rhea_direction_ids")
                and not RHEA_ID.fullmatch(reaction.strip())):
            plan = match_catalog(reaction, snapshot, direction_lookup=public_direction)
    if confirm_reaction and isinstance(error, ReactionNotFound) and not compound_aliases:
        if suggestions := local_suggestions(reaction):
            raise ReactionAmbiguous("请核对参与物、构型和方向后选择反应。", suggestions)
    if missing:
        if sync and query_only:
            record("run_progress", "working", progress=4, message="本地未能确认，联网核对化合物名称和构型")
        normalized = normalize_reaction_names(
            reaction, missing, QUERY_ONLY if sync and query_only else sync, record_name_lookup,
            resolve_intermediates=isinstance(error, ReactionChainMismatch),
            allow_snapshot_download=not query_only,
            **({"compound_aliases": compound_aliases} if compound_aliases else {}),
            **({"identifiers": identifiers} if confirm_reaction else {}),
        )
        if normalized != reaction:
            record("normalize_reaction_names", "ok", equation=normalized)
            plan, missing, error = attempt()
            if confirm_reaction and isinstance(error, ReactionNotFound):
                if suggestions := local_suggestions(normalized):
                    raise ReactionAmbiguous("请核对标准化后的参与物及反应方向。", suggestions)
    if confirm_reaction and identifiers and missing and not isinstance(error, ReactionChainMismatch):
        if sync and query_only:
            record("run_progress", "working", progress=5, message="核对 ChEBI 结构关系与完整反应式")
        compound_options = reaction_form_options(identifiers, QUERY_ONLY if sync else False, record)
        remaining = []
        for text in dict.fromkeys(missing):
            choices = suggest_reactions(text, compound_options=compound_options,
                                        direction_lookup=public_direction if sync else None)
            if choices:
                keep_choices(text, choices, plan)
            else:
                remaining.append(text)
        missing = remaining
    if isinstance(error, ReactionChainMismatch) or not missing or (not sync and not (query_only and compound_options)):
        return describe_unmatched(plan, error, missing)
    if query_only:
        from .compatibility.inputs import pull_interactive

        def read_lookup(url):
            if compound_options:
                expected = {"Reaction identifier", "Equation", "EC number", "ChEBI identifier", "ChEBI name"}
                data = identity_snapshot(
                    url, sync, lambda raw: isinstance(raw, str) and bool(raw.splitlines())
                    and expected <= set(raw.splitlines()[0].split("\t")), accept="text/tab-separated-values",
                    decode=lambda body: body.decode("utf-8-sig"), max_bytes=2 * 1024 * 1024,
                )
                if data is None:
                    raise OSError("Rhea 未返回有效的反应表。")
            else:
                body, _ = pull_interactive(url, "text/tab-separated-values", max_bytes=2 * 1024 * 1024)
                data = body.decode("utf-8-sig")
            return parse_catalog(StringIO(data))

        get_direction = public_direction if sync else None
        if sync:
            record("run_progress", "working", progress=6, message="联网核对 Rhea 反应式和方向")

        for text in dict.fromkeys(missing):
            try:
                expression = lookup_query(text, compound_options=compound_options)
            except ValueError:
                continue
            if expression:
                _, (url,), _ = rhea_search_job(lookup_filename(text), expression)
                try:
                    catalogue = read_lookup(url)
                    if not catalogue and sync and (identifier := RHEA_ID.fullmatch(text.strip())):
                        remote = public_direction(int(identifier[1]))
                        if remote:
                            _, (url,), _ = rhea_search_job(lookup_filename(text), f"id:{remote['master']}")
                            catalogue = read_lookup(url)
                except (OSError, ValueError, KeyError) as failure:
                    record("lookup_rhea_reaction", "source_unavailable" if sync else "not_cached",
                           source=url, reason=str(failure))
                    continue
                record("lookup_rhea_reaction", "ok", source=url, records=len(catalogue))
                try:
                    resolved = match_catalog(text, "Rhea online lookup", catalog=catalogue,
                                             direction_lookup=get_direction)
                except ReactionNotFound:
                    if confirm_reaction:
                        match_options = {"catalog": catalogue, "source": "Rhea online lookup",
                                         "direction_lookup": get_direction}
                        choices = (suggest_reactions(text, compound_options=compound_options, **match_options)
                                   if compound_options else []) or suggest_reactions(text, **match_options)
                        if choices:
                            keep_choices(text, choices, plan)
                            continue
                    record("lookup_rhea_reaction", "no_match", source=url)
                    continue
                _, (verified,), _ = resolved
                if confirm_reaction and verified.get("rhea_match") == "partial_equation":
                    keep_choices(text, [{"rhea_id": verified["rhea_direction_id"], "record": verified,
                                         "requires_confirmation": True}], plan)
                    continue
                if plan is None:
                    return resolved
                key, steps, route = plan
                for index, step in enumerate(steps):
                    if step.get("seed_recoverable") and step["equation"] == text:
                        steps[index] = {**verified, "id": step["id"], "stage": step["stage"],
                                        "source_case": resolved[0], "source_step": verified["id"],
                                        "input_equation": step.get("input_equation", text)}
                plan = key, steps, route
        return describe_unmatched(plan, error, missing)
    directions = fetch(*rhea_table_job("rhea-directions.tsv"), refresh=True, timeout=25)
    directions_ready = download_result(directions, "refresh_rhea_catalog")
    scoped = [
        rhea_search_job(lookup_filename(text), query) for text in dict.fromkeys(missing)
        if (query := lookup_query(text))
    ]
    if scoped:
        with ThreadPoolExecutor(max_workers=3) as pool:
            for receipt in pool.map(lambda job: fetch(*job, refresh=True, timeout=30), scoped):
                download_result(receipt, "lookup_rhea_reaction")
        plan, missing, error = attempt()
        if not missing:
            return plan
    # A scoped miss is sufficient to move on when a verified full snapshot already exists.
    catalog_missing = isinstance(error, ReactionCatalogUnavailable) or (
        plan is not None and any(step.get("catalog_unavailable") for step in plan[1])
    )
    if catalog_missing:
        table = fetch(*rhea_search_job("rhea-reactions.tsv"), refresh=True, timeout=100)
        table_ready = download_result(table, "refresh_rhea_catalog")
        note = ("已从 Rhea 更新并重查反应记录。" if table_ready and directions_ready
                else "Rhea 快照未能完整更新，本次匹配范围以可用快照为准。")
        plan, missing, error = attempt()
    else:
        note = ""
    if error and note:
        error = type(error)(f"{note}{error}")
    if plan and note:
        for step in plan[1]:
            if step.get("seed_recoverable"):
                step["resolution_error"] = f"{note}{step['resolution_error']}"
    return describe_unmatched(plan, error, missing)


def execute(request, limit=None, threshold=0.95, species="", weights=None, sync=False, emit=None,
            measurements=None, assay=None, exploratory_models=None, seed_examples="", expression_host=None,
            reaction_choices=None, require_reaction_choices=False, *, sync_literature=True,
            require_literature=False, submitted_literature=None, skip_literature=False,
            require_prediction_review=False, workflow="auto", r7_reranker=None, confirmed_rhea=None,
            reaction_lookup_online=None, reaction_structure=None, allow_partial_structure=False,
            protein_lookup_online=True, candidate_lookup_online=None, checkpoints=None, compound_aliases=None,
            manual_site_review=False, _resolved_analysis=None, _cascade_seed_search=False, _cascade_prior=None):
    if workflow not in {"auto", "multichannel", "analysis"}:
        raise ValueError("未知工作流。请选择 auto、multichannel 或 analysis。")
    if r7_reranker not in {None, "r7"} and (workflow == "analysis" or (workflow == "auto" and reaction_choices)):
        raise ValueError("R7 重排需要多通道检索工作流。")
    if confirmed_rhea is not None and (workflow == "analysis" or type(confirmed_rhea) is not int or confirmed_rhea < 1):
        raise ValueError("请为四通道检索选择一个有效的 Rhea 编号。")
    if reaction_structure and workflow == "analysis":
        raise ValueError("反应 SMILES 补充用于四通道检索。")
    lookup_online = sync if reaction_lookup_online is None else reaction_lookup_online
    candidate_lookup_online = lookup_online if candidate_lookup_online is None else candidate_lookup_online
    reaction_mode = QUERY_ONLY if lookup_online and not sync else sync
    alias_options = {"compound_aliases": compound_aliases} if compound_aliases else {}
    retrieval_trace = []
    attempted_resolutions = {}
    cascade_requested = (workflow == "auto" and confirmed_rhea is None and measurements is None
                         and not reaction_structure and is_cascade_request(request))
    if not cascade_requested and workflow != "analysis" and (workflow == "multichannel" or not reaction_choices):
        from .mining_ranking import DEFAULT_R7_RERANKER
        from .multichannel import execute_multichannel

        def record_retrieval(tool, state, **details):
            event = {"tool": tool, "status": state, **details}
            retrieval_trace.append(event)
            if emit:
                emit(event)

        def resolve_target(reaction):
            if require_reaction_choices or workflow == "multichannel":
                confirmation_required = require_reaction_choices and not confirmed_rhea
                try:
                    return resolve_with_refresh(reaction, lookup_online, record_retrieval,
                                                confirm_reaction=confirmation_required, query_only=True, **alias_options)
                except ValueError as error:
                    if workflow == "auto" and confirmation_required and not sync:
                        attempted_resolutions[reaction] = error
                    raise
            return resolve(reaction)

        def review_submitted_references(plan, library, annotations):
            from .mining_evaluation import resolve_examples

            def cached_lookup(value):
                value = normalize_seed_identifier(value)
                if NUCLEOTIDE_ID.fullmatch(value):
                    value = resolve_nucleotide_seed(value, False, record_retrieval)
                return resolve_seed(value, {}, False, record_retrieval)

            def online_lookup(value):
                return lookup_submitted_accession(value, record_retrieval)

            return resolve_examples(submitted_examples, plan, library, annotations, cached_lookup,
                                    online_lookup=online_lookup if protein_lookup_online else None)

        target = f"RHEA:{confirmed_rhea}" if confirmed_rhea else request
        submitted_examples = examples(request, seed_examples)
        confirmation = None
        if confirmed_rhea:
            record_retrieval("select_reaction", "ok", rhea_id=confirmed_rhea, input=request)
            confirmation = next((choice for choice in reaction_confirmation(request)
                                 if choice["rhea_id"] == confirmed_rhea), None)
        try:
            report = execute_multichannel(target, species, sync, resolve_target, record_retrieval,
                                          original_request=request,
                                          strict=workflow == "multichannel" or confirmed_rhea is not None or bool(reaction_structure),
                                          reranker=DEFAULT_R7_RERANKER if r7_reranker is None else r7_reranker,
                                          shortlist_limit=limit,
                                          confirm_reaction=require_reaction_choices and confirmed_rhea is None,
                                          structure_review_required=require_reaction_choices and not allow_partial_structure,
                                          supplied_structure=reaction_structure, confirmation=confirmation,
                                          review_references=review_submitted_references if submitted_examples else None,
                                          evaluate_properties=exploratory_models is not False and measurements is None,
                                          expression_host=expression_host if expression_host is not None else species,
                                          weights=weights, submitted_literature=submitted_literature,
                                          literature_lookup_online=sync_literature == QUERY_ONLY,
                                          reaction_lookup_online=lookup_online,
                                          candidate_lookup_online=candidate_lookup_online,
                                          **({"step_references": literature_proteins(_resolved_analysis[1][0], species)}
                                             if _resolved_analysis is not None else {}),
                                          **({"checkpoints": checkpoints} if checkpoints is not None else {}))
        except ReactionAmbiguous as error:
            raise ReactionChoicesRequired.for_multichannel(request, error.choices) from error
        except ReactionDetailsRequired:
            raise
        except ReactionNotFound as error:
            if not require_reaction_choices:
                raise
            raise ReactionDetailsRequired(str(error), [reaction_detail("reaction", request, str(error), retrieval_trace)]) from error
        if report is not None:
            report.setdefault("multichannel", {}).setdefault("reaction", {}).update(original_input=request, confirmed_rhea=confirmed_rhea)
            record_retrieval("run_progress", "working", progress=100, message="候选结果、示例酶比较及可用性质预测已汇总")
            return {**report, "target_reaction": request, "trace": retrieval_trace}
        if r7_reranker not in {None, "r7"}:
            raise ValueError("当前反应未进入多通道检索，无法应用指定的 R7 重排策略。")
    reaction, inferred_weights, inferred_limit = interpret(request)
    references = examples(request, seed_examples)
    requested = weights if weights is not None else (inferred_weights or None)
    explicit_goals = {metric: value for metric, value in (requested or {"kcat": 1}).items()
                      if metric in METRICS[:3] and value > 0}
    screening_goals = {metric for metric, value in explicit_goals.items() if value > 1} or set(explicit_goals)
    if exploratory_models:
        requested = {**dict.fromkeys(METRICS[:3], 1), **(requested or {})}
    goals = requested or {"kcat": 1}
    trace = []

    def record(tool, state, **details):
        event = {"tool": tool, "status": state, **details}
        trace.append(event)
        if emit:
            emit(event)

    def advance(progress, message):
        record("run_progress", "working", progress=progress, message=message)

    def collect_literature(step, seeds, basis):
        from .residues import prepare_sites

        if manual_site_review:
            references = {row["accession"]: row for row in step.get("site_inspection_references", ())}
            for seed in seeds:
                references.setdefault(seed["accession"], {field: seed[field] for field in ("accession", "sequence")
                                                          if field in seed})
            step["site_inspection_references"] = list(references.values())
        existing = step.get("literature_site_screen")
        if existing and basis == "structure":
            selected = {seed["accession"] for seed in seeds}
            searched = set()
            for entry in existing["references"]:
                if entry["accession"] in selected:
                    entry["reference_basis"] = basis
                    searched.add(entry["accession"])
            seeds = [seed for seed in seeds if seed["accession"] not in searched]
        if not seeds:
            return existing
        literature_step = {**step, "seed_records": seeds}
        if key in CASES and step.get("site_reference_accessions"):
            literature_step["case_literature_doi"] = CASES[key].get("doi")
        if sync_literature == QUERY_ONLY and basis != "structure":
            advance(17, f"在线核对文献与参考位点 · {step['label']}")
        screen = prepare_sites(literature_step, goals, sync_literature, reference_basis=basis,
                               advisory_only=basis == "candidate", screening_goals=screening_goals,
                               submitted_literature=submitted_literature)
        if screen:
            entries = screen["references"]
            if existing:
                existing["references"].extend(entries)
                existing.setdefault("paper_review", []).extend(screen["paper_review"])
            else:
                step["literature_site_screen"] = screen
            statuses = sorted({row["literature"]["status"] for row in entries})
            record("search_seed_site_literature", statuses[0] if len(statuses) == 1 else "mixed",
                   step=step["id"], goals=sorted({row["metric"] for row in entries}), searches=statuses,
                   reference_basis=basis, accessions=sorted({row["accession"] for row in entries}),
                   papers=sum(len(row["literature"]["papers"]) for row in entries),
                   paper_reviews=len(screen["paper_review"]), online=sync_literature,
                   verified_sites=sum(len(row["sites"]) for row in entries))
        return step.get("literature_site_screen")

    def pause_for_literature(steps):
        if require_literature and not skip_literature and (papers := pending_literature(steps)):
            raise LiteratureTextsRequired(papers)

    def structure_literature(step, seeds):
        screen = collect_literature(step, seeds, "structure")
        pause_for_literature([step])
        return screen

    saved_plan = checkpoints.load("analysis_plan") if checkpoints is not None and not cascade_requested else None
    if saved_plan is not None:
        plan = saved_plan["plan"]
        key, steps, route = plan
        trace.extend(saved_plan["trace"])
    else:
        advance(5, "识别反应与反应方向")
        ambiguity = None
        try:
            if reaction in attempted_resolutions:
                trace.extend(retrieval_trace)
                raise attempted_resolutions[reaction]
            plan = _resolved_analysis or resolve_with_refresh(
                reaction, lookup_online, record, confirm_reaction=require_reaction_choices,
                query_only=not sync, **alias_options)
        except ValueError as error:
            if not isinstance(error, (ReactionNotFound, ReactionAmbiguous)):
                if require_reaction_choices:
                    raise ReactionDetailsRequired(str(error), [reaction_detail("reaction", reaction, str(error), trace)]) from error
                raise
            if isinstance(error, ReactionAmbiguous):
                ambiguity = error
            if RHEA_ID.fullmatch(reaction.strip()) and not references:
                if require_reaction_choices:
                    raise ReactionDetailsRequired(str(error), [reaction_detail("reaction", reaction, str(error), trace)]) from error
                raise
            if not RHEA_ID.fullmatch(reaction.strip()):
                try:
                    equation_parts(reaction)
                except ValueError as invalid:
                    if require_reaction_choices:
                        raise ReactionDetailsRequired(str(invalid), [reaction_detail("reaction", reaction, str(invalid), trace)]) from invalid
                    raise
            identifier = hashlib.sha256(reaction.encode()).hexdigest()[:12]
            lookup_equation = next((event["equation"] for event in reversed(trace)
                                    if event["tool"] == "normalize_reaction_names"), reaction)
            plan = f"seed_{identifier}", [unmatched_step(lookup_equation, error)], "open_reaction"
            if lookup_equation != reaction:
                plan[1][0]["input_equation"] = reaction
        key, steps, route = plan
        steps = [dict(step) for step in steps]
        plan = key, steps, route
        advance(8, "回查 Rhea 未匹配反应的 KEGG 记录")
        recover_reactions(steps, reaction_mode, record)
        if require_reaction_choices:
            for step in steps:
                if step.get("rhea_match") == "partial_equation" and not step.get("reaction_choices"):
                    selected = step["rhea_url"].rsplit("/", 1)[-1]
                    step["reaction_choices"] = [{"rhea_id": int(selected), "record": dict(step),
                                                 "requires_confirmation": True}]
                    step["resolution_error"] = "请核对完整反应中补充的参与物。"
                if step.get("seed_recoverable") and step.get("resolution_error") and not step.get("reaction_choices"):
                    choices = suggest_reactions(step.get("input_equation", step["equation"]))
                    if not choices and step.get("input_equation"):
                        choices = suggest_reactions(step["equation"])
                    if choices:
                        step["reaction_choices"] = choices
                        step["reaction_ambiguous"] = True
            if (workflow == "auto" and not reaction_choices and len(steps) == 1
                    and (choices := steps[0].get("reaction_choices"))):
                raise ReactionChoicesRequired.for_multichannel(request, choices)
        advance(9, "核对各条反应的催化方向证据")
        selections = review_reaction_choices(steps, reaction_choices or {}, reaction_mode, record)
        apply_reaction_choices(steps, selections, record)
        if (ambiguity and steps[0].get("reaction_choices")
                and not (references or require_reaction_choices or reaction_choices)):
            raise ambiguity
        record("resolve_reaction", "ok", route=route, steps=[step["id"] for step in steps])
        if cascade_requested and route == "explicit_chain":
            top_k = limit if limit is not None else inferred_limit if inferred_limit is not None else 10
            if not 1 <= top_k <= 30 or not 0.8 <= threshold <= 1:
                raise ValueError("候选上限须为 1–30，序列相似性阈值须为 0.80–1.00。")
            options = {"limit": limit, "threshold": threshold, "species": species, "weights": requested,
                       "sync": sync,
                       "exploratory_models": exploratory_models is not False, "expression_host": expression_host,
                       "sync_literature": sync_literature, "submitted_literature": submitted_literature,
                       "skip_literature": skip_literature, "r7_reranker": r7_reranker,
                       "reaction_lookup_online": lookup_online, "candidate_lookup_online": candidate_lookup_online,
                       "protein_lookup_online": protein_lookup_online, "manual_site_review": manual_site_review}
            return execute_cascade_plan(plan, request, requested, top_k, options, references, record, trace, checkpoints,
                                        prior=_cascade_prior)
        if require_reaction_choices:
            undecided = [{"step": step["id"], "label": step["label"], "equation": step["equation"],
                          "choices": step["reaction_choices"], "excluded": step.get("excluded_reaction_directions", ())}
                         for step in steps if step.get("resolution_error") and step.get("reaction_choices")]
            if undecided:
                raise ReactionChoicesRequired(undecided)
            unresolved = [reaction_detail(step["id"], step.get("input_equation", step["equation"]), step["resolution_error"], trace)
                          for step in steps if step.get("resolution_error") and step["role"] != "chemical"]
            if unresolved:
                raise ReactionDetailsRequired(NO_REACTION_CONFIRMATION, unresolved)
        advance(12, "核对参考酶和公开文献")
        if sync or (_resolved_analysis is not None and protein_lookup_online):
            with ThreadPoolExecutor(max_workers=3) as pool:
                for row in pool.map(lambda job: fetch(*job), literature_sequence_jobs(steps)):
                    report_download(row)
                    record("fetch_ncbi", "error" if "errors" in row else "ok",
                           file=row["file"], cache_hit=row.get("cache_hit", False))
        if references:
            attach_seeds(key, steps, references, sync, record, protein_lookup_online=protein_lookup_online)
        advance(16, "核对各步的反应检索依据")
        for step in steps:
            if step["role"] == "chemical":
                step["discovery_method"] = "chemical"
                continue
            if not RHEA_ID.fullmatch(step["equation"].strip()):
                if step.get("seed_recoverable") or (step.get("experiments") and not step["rhea"]):
                    step["reaction_publications"] = publication_leads(
                        step["equation"], sync_literature, input_equation=step.get("input_equation"),
                    )
                if step.get("resolution_error"):
                    expand_analogy(step, sync_literature)
            if "discovery_method" not in step:
                if step.get("resolution_error"):
                    method = "unresolved"
                elif step.get("rhea_url"):
                    method = "rhea_literature" if step.get("experiments") else "rhea"
                else:
                    method = "literature_reference" if step.get("experiments") else "curated"
                step["discovery_method"] = method
            record("reaction_discovery", step["discovery_method"], step=step["id"],
                   rhea=step["rhea"], related_rhea=step.get("related_rhea", []), doi=step.get("doi"),
                   publications=(step.get("reaction_publications") or {}).get("status"))
            if step.get("seed_records"):
                collect_literature(step, step["seed_records"], "provided")
            elif step.get("experiments") and (curated_seeds := literature_proteins(step)):
                collect_literature(step, curated_seeds, "case")
            elif accessions := step.get("site_reference_accessions"):
                site_references = []
                for accession in accessions:
                    try:
                        try:
                            reference = read_exact_seed(accession, {}, sync, record)
                        except (OSError, ValueError):
                            if sync or not protein_lookup_online or sync_literature != QUERY_ONLY:
                                raise
                            reference = lookup_submitted_accession(accession, record)
                        site_references.append(reference)
                    except (OSError, ValueError) as error:
                        record("resolve_literature_site_reference", "unavailable", step=step["id"],
                               accession=accession, message=str(error))
                if site_references:
                    collect_literature(step, site_references, "case")
        pause_for_literature(steps)
        if checkpoints is not None:
            checkpoints.save("analysis_plan", {"plan": plan, "trace": trace})
    for step in steps:
        if step["role"] == "chemical" or step.get("resolution_error"):
            continue
        ec_plan = ec_retrieval_plan(step, sync=reaction_mode)
        step["ec_retrieval"] = ec_plan
        status = "mapped" if ec_plan["rhea_mapped_ec"] else "original_only" if ec_plan["used_ec"] else "unmapped"
        record("resolve_retrieval_ec", status, step=step["id"], **ec_plan)
    if sync:
        advance(19, "获取 UniProt、NCBI 候选与缓存记录")
        sources = {}
        for step in steps:
            if not step.get("resolution_error"):
                source_key, source_step = step_source(key, step)
                cache_key = snapshot_key(source_key, species)
                sources[(cache_key, source_step["id"])] = (source_key, source_step)
        jobs = [job for (cache_key, _), (source_key, step) in sources.items()
                if (job := candidate_catalogue_job(cache_key, step, species=species if cache_key != source_key else ""))]
        with ThreadPoolExecutor(max_workers=3) as pool:
            for row in pool.map(lambda job: fetch(*job), jobs):
                report_download(row)
                record("fetch_uniprot", "error" if "errors" in row else "ok",
                       file=row["file"], cache_hit=row.get("cache_hit", False), complete=row.get("complete", False),
                       downloaded=row.get("downloaded"), database_matches=row.get("total_hits"), errors=row.get("errors"))
        for (cache_key, _), (source_key, step) in sources.items():
            if step["role"] == "chemical":
                continue
            row = sync_ncbi(cache_key, step, species if cache_key != source_key else "")
            record("fetch_ncbi", "ok" if row["search_complete"] else "incomplete",
                   step=step["id"], channels=row["channels"], candidates=len(row["candidates"]),
                   mapping_records=len(row["mappings"]))
    result = run(
        reaction, limit if limit is not None else (inferred_limit if inferred_limit is not None else 30),
        threshold, species, requested,
        measurements, assay, exploratory_models, resolved=plan,
        structural_search=StructureSearch(QUERY_ONLY if candidate_lookup_online and not sync else sync),
        sync_model_inputs=reaction_mode, expression_host=expression_host, progress=advance,
        candidate_lookup_online=candidate_lookup_online and not sync,
        screening_goals=screening_goals,
        structure_literature=structure_literature,
        **({"cascade_seed_search": True} if _cascade_seed_search else {}),
        **({"manual_site_review": True} if manual_site_review else {}),
        **({"checkpoints": checkpoints.section("steps")} if checkpoints is not None else {}),
    )
    if manual_site_review:
        result["manual_site_review"] = True
    for step in result["steps"]:
        coverage = step["query_rows"]
        if coverage and queries(step, 1) and not coverage.get("retrieval_complete"):
            if "uniprot" in coverage.get("ec_query_cache_mismatches", {}):
                step["candidate_source_issue"] = "当前 UniProt 缓存不覆盖本次 EC 查询。联网运行可更新候选。"
            elif coverage.get("retrieval_status") == "legacy_snapshot":
                step["candidate_source_issue"] = "当前使用旧版候选快照，尚未验证完整性。开启联网可下载全部分页。"
            elif coverage.get("download_error"):
                total = coverage.get("database_matches")
                step["candidate_source_issue"] = (
                    f"候选数据库检索未完成，已获取 {coverage['downloaded']} 条，数据库匹配 {total if total is not None else '未知'} 条。"
                    "再次联网运行可从已缓存的分页继续。"
                )
            else:
                step["candidate_source_issue"] = "暂未得到可核验的候选快照。请查看工具执行记录。"
        if coverage.get("ncbi_search_complete") is False:
            warning = "NCBI 部分检索通道尚未完成。各通道的下载量和错误记录可在本步检索证据中查看。"
            step["candidate_source_issue"] = " ".join(filter(None, (step.get("candidate_source_issue"), warning)))
    record(
        "retrieve_and_rank", "ok", candidates=sum(len(step["candidates"]) for step in result["steps"]),
        missing_snapshots=[
            step["id"] for step in result["steps"]
            if step["query_rows"] and not step["query_rows"].get("retrieval_complete")
        ],
    )
    advance(90, "汇总各步的关键位点结构复核结果")
    if result["compatibility"]:
        record("check_cascade", "ok", links=len(result["compatibility"]["links"]))
    for step in result["steps"]:
        if not step.get("literature_site_screen"):
            candidate = next((row for row in step["candidates"] if row["exact_reaction_annotation"]
                              and row["evidence"] in {"A", "B"}), None)
            if candidate:
                collect_literature(step, [candidate], "candidate")
        if site_screen := step.get("literature_site_screen"):
            has_sites = any(entry["sites"] for entry in site_screen["references"])
            status = "ok" if site_screen["counts"] else "literature_evidence" if has_sites else "no_verified_sites"
            record("screen_key_residues", status,
                   step=step["id"], **site_screen["counts"])
        if prediction := step.get("performance_prediction"):
            status = "ok" if prediction["complete_scores"] else "unavailable"
            record("predict_performance", status, step=step["id"], models=prediction["models"],
                   complete_scores=prediction["complete_scores"], missing_models=prediction["missing_models"],
                   missing_reasons=prediction["missing_reasons"],
                   expression_host=result["expression_host"], requested_expression_host=result["requested_expression_host"])
        if structure := step.get("structure_search"):
            record("compare_structures", structure["status"], step=step["id"],
                   aligned=structure["statuses"].get("eligible", 0), af3=structure.get("af3"),
                   candidates_with_coordinates=structure.get("candidates_with_coordinates", 0),
                   swiss_model=structure.get("swiss_model", {}), fallback_models=structure.get("fallback_models", {}))
    pause_for_literature(result["steps"])
    if skip_literature and (papers := pending_literature(result["steps"])):
        record("supplement_literature", "skipped", papers=len(papers))
    result.update(request=request, literature_online=sync_literature, tool_trace=trace)
    checkpoint = {"result": result, "requested_weights": requested, "online_summary": sync}
    if require_prediction_review and (gaps := prediction_material_requests(result)):
        raise PredictionMaterialsRequired(gaps, checkpoint)
    return finish_prediction_review(checkpoint, emit=emit)
