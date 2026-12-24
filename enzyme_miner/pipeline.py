"""Resolve supported reactions and build auditable, offline evidence reports."""

import csv
import hashlib
import json
import math
import re
import sqlite3
import unicodedata
from collections import Counter
from difflib import SequenceMatcher
from textwrap import wrap

from .benchmarks import BENCHMARKS, fingerprint
from .domain_evidence import annotated_domains
from .long_sequence import PROTEIN_RESIDUES, sequence_metadata, valid_protein_sequence
from .ncbi_candidates import checkpoint_name, search_routes
from .reactions import (
    ReactionAmbiguous, ReactionCatalogUnavailable, ReactionChainMismatch, ReactionNotFound, chain_equations, equation_parts,
    find_literature, find_reaction, separate_equations, split_reaction_arrows,
)
from .residues import (
    ANNOTATION_TAXA, SITE_PRIORITY_TAXA, annotate_sequence_sites, assign_sequence_sites, record_site_review, residue_gate_priority,
    residue_priority, review_structure_sites, site_positions, sites_by_reference, verified_site_profile,
)
from .seeds import align_to_seeds, passes_homology
from .sources import CASES, LITERATURE_ALTERNATIVES, QUERY_ONLY, RAW, digest, ncbi_protein_references, queries, write_json
from .structures import MIN_COVERAGE, reaction_references, structure_priority

ALIASES = {
    "胞苷": "cytidine", "尿苷": "uridine", "胞苷三磷酸": "ctp",
    "青霉素g": "penicillin g", "青霉素 g": "penicillin g", "benzylpenicillin": "penicillin g",
    "苯乙酸": "phenylacetate", "2-phenylacetate": "phenylacetate", "phenylacetic acid": "phenylacetate",
    "l-cysteine": "l-cys", "l-valine": "l-val", "h2o": "water",
    "nh3": "ammonium", "nh4(+)": "ammonium", "pi": "phosphate", "o2": "oxygen",
    "h2o2": "hydrogen peroxide", "uracil riboside": "uridine",
}
CURRENCY = {"water", "atp", "adp", "amp", "phosphate", "diphosphate", "h(+)", "oxygen", "coa"}
EVIDENCE_ORDER = {"A": 0, "B": 1, "C": 2}
EXPERIMENTAL = "ECO:0000269"
OBJECTIVES = {"kcat": 1, "km": -1, "tm": 1, "solubility": 1, "specificity": 1}
METRIC_UNITS = {"kcat": "s^-1", "km": "mM", "tm": "C", "solubility": "fraction", "specificity": "ratio"}


def term(text):
    normalized = " ".join(unicodedata.normalize("NFKC", text).lower().split())
    return ALIASES.get(normalized, normalized)


def side(text):
    result = Counter()
    for component in re.split(r"\s+\+\s+|\+(?=[^\s()+])", text.strip()):
        if not component.strip():
            raise ValueError("反应式含空分子。")
        match = re.fullmatch(r"(?:(\d+)\s+)?(.+)", component.strip())
        count, name = match.groups()
        if count == "0":
            raise ValueError("化学计量系数必须为正数。")
        result[term(name)] += int(count or 1)
    return dict(result)


def parse(text):
    parts = split_reaction_arrows(text)
    if len(parts) != 3:
        raise ValueError("请输入一条含反应箭头的反应式，例如 胞苷 → CTP。")
    lhs, arrow, rhs = parts
    reactants, products = side(lhs), side(rhs)
    if arrow in {"<-", "←"}:
        reactants, products = products, reactants
    return {
        "reactants": reactants, "products": products,
        "reversible": arrow in {"<=>", "<->", "⇌", "↔", "="},
    }


def signature(reaction):
    return tuple(
        frozenset(set(reaction[direction]) - CURRENCY)
        for direction in ("reactants", "products")
    )


def resolve_curated(text):
    if text in CASES:
        return text, CASES[text]["steps"], "curated_route"
    try:
        query = parse(text)
    except ValueError:
        return None
    sig = signature(query)
    matches = []
    for key, case in CASES.items():
        target = parse(case["target"])
        if query["reactants"] == target["reactants"] and query["products"] == target["products"]:
            matches.append((key, case["steps"], "curated_route"))
        for step in case["steps"]:
            reference = parse(step["equation"])
            reference_sig = signature(reference)
            left = query["reactants"].items()
            right = query["products"].items()
            forward = sig == reference_sig and left <= reference["reactants"].items() and right <= reference["products"].items()
            reverse = (
                reference["reversible"] and sig == reference_sig[::-1]
                and left <= reference["products"].items() and right <= reference["reactants"].items()
            )
            if forward or reverse:
                matches.append((key, [step], "catalog_match"))
    return matches[0] if len(matches) == 1 else None


def resolve(text, *, normalized=None):
    chain = chain_equations(text)
    if not chain:
        if plan := resolve_curated(text) or find_literature(text):
            return plan
        try:
            return find_reaction(text)
        except ReactionNotFound:
            if not normalized or text == normalized:
                raise
        return resolve_curated(normalized) or find_literature(normalized) or find_reaction(normalized)
    input_links = []
    explicit_equations = separate_equations(text)
    normalized_chain = chain_equations(normalized) if normalized else chain
    if explicit_equations:
        participants = [equation_parts(equation) for equation in normalized_chain]
        for index, (previous, following) in enumerate(zip(participants, participants[1:]), 1):
            intermediates = {name for _, name in previous[2]} & {name for _, name in following[0]}
            if not intermediates:
                raise ReactionChainMismatch(
                    f"第 {index} 条的产物与第 {index + 1} 条的底物没有匹配的中间体。"
                    "请核对反应顺序、化合物全称和立体构型，也可使用 ChEBI 编号。"
                )
            input_links.append(sorted(intermediates))
    identity = "\n".join(explicit_equations) if explicit_equations else text
    identifier = hashlib.sha256(identity.encode("utf-8")).hexdigest()[:12]
    steps = []
    for index, (equation, canonical) in enumerate(zip(chain, normalized_chain, strict=True), 1):
        try:
            source_case, source_steps, _ = resolve(equation, normalized=canonical)
            if len(source_steps) != 1:
                raise ValueError("该片段展开为一个预设级联，请列出其中的实际单步反应。")
            source = source_steps[0]
            step = {**source, "source_case": source_case, "source_step": source["id"]}
        except ValueError as error:
            step = unmatched_step(canonical, error)
        if explicit_equations:
            step["input_equation"] = equation
            if index > 1:
                step["input_intermediates"] = input_links[index - 2]
        elif equation != canonical:
            step["input_equation"] = equation
        step.update(id=f"step_{index}", label=f"第 {index} 步 · {step['label']}", stage=index)
        steps.append(step)
    return f"chain_{identifier}", steps, "explicit_chain"


def unmatched_step(equation, error):
    return {
        "id": "reaction", "label": equation, "equation": equation, "ec": [], "rhea": [],
        "role": "core", "stage": 1, "resolution_error": str(error),
        "seed_recoverable": isinstance(error, ReactionNotFound),
        "catalog_unavailable": isinstance(error, ReactionCatalogUnavailable),
        "reaction_ambiguous": isinstance(error, ReactionAmbiguous),
        **({"reaction_choices": error.choices} if isinstance(error, ReactionAmbiguous) and error.choices else {}),
    }


def step_source(key, step):
    if "source_case" not in step:
        return key, step
    return step["source_case"], {**step, "id": step["source_step"]}


def snapshot_key(key, species):
    if not key.startswith(("rhea_", "literature_", "seed_")) or not species:
        return key
    label = hashlib.sha256(species.casefold().encode("utf-8")).hexdigest()[:16]
    return f"{key}_organism_{label}"


def read_json(path, default=None):
    return json.loads(path.read_text(encoding="utf-8")) if path.exists() else default


def verified_snapshot(path):
    meta = read_json(path.with_name(path.name + ".meta.json"), {})
    if not path.exists() or meta.get("sha256") != digest(path):
        return None
    return read_json(path)


def measurement_sequence_ok(sequence, *, max_length):
    """The original input policy for the frozen property model datasets."""
    return (
        35 <= len(sequence) <= max_length and set(sequence) <= PROTEIN_RESIDUES
        and sum(sequence.count(aa) for aa in "BXZJUO") / len(sequence) <= 0.05
    )


def evidence_ids(items):
    return sorted({
        str(item["id"]) for item in items if item.get("source") == "PubMed" and item.get("id")
    })


def read_candidate(record, step, directions, origin):
    sequence = record.get("sequence", {}).get("value", "")
    description = record.get("proteinDescription", {})
    organism = record.get("organism", {})
    if "Viruses" in organism.get("lineage", ()) or not valid_protein_sequence(sequence):
        return None
    name_record = description.get("recommendedName") or next(iter(description.get("submissionNames", [])), {})
    name = name_record.get("fullName", {}).get("value", "")
    accession = record["primaryAccession"]
    reviewed = "Swiss-Prot" in record.get("entryType", "")
    xrefs = {}
    for ref in record.get("uniProtKBCrossReferences", []):
        xrefs.setdefault(ref["database"], []).append(ref["id"])
    ecs = {
        value["value"]
        for section in [name_record, *description.get("alternativeNames", [])]
        for value in section.get("ecNumbers", [])
    }
    reactions = []
    matched_evidence = []
    directed_evidence = []
    exact = set(step["rhea"])
    required_directions = step.get("required_rhea_directions")
    annotated_directions = set()
    for item in record.get("comments", []):
        if item.get("commentType") != "CATALYTIC ACTIVITY":
            continue
        reaction = item.get("reaction", {})
        rhea = [
            int(ref["id"].split(":")[-1]) for ref in reaction.get("reactionCrossReferences", [])
            if ref["database"] == "Rhea" and re.fullmatch(r"RHEA:\d+", ref["id"])
        ]
        master = {directions.get(number, number) for number in rhea}
        evidences = reaction.get("evidences", [])
        physiological = [
            (int(reference["id"].split(":")[-1]), annotation.get("evidences", []))
            for annotation in item.get("physiologicalReactions", ())
            if (reference := annotation.get("reactionCrossReference", {})).get("database") == "Rhea"
            and re.fullmatch(r"RHEA:\d+", reference.get("id", ""))
        ]
        ecs.update([reaction["ecNumber"]] if reaction.get("ecNumber") else [])
        reactions.append({
            "equation": reaction.get("name"), "rhea": rhea, "rhea_master": sorted(master),
            "ec": reaction.get("ecNumber"), "evidence": evidences,
            "physiological_rhea": [identifier for identifier, _ in physiological],
        })
        if exact.intersection(master):
            annotated_directions.update([*rhea, *(identifier for identifier, _ in physiological)])
            matched_evidence += evidences
            if required_directions is None or set(required_directions).intersection(rhea):
                directed_evidence += evidences
            for identifier, direction_evidence in physiological:
                if required_directions is None or identifier in required_directions:
                    directed_evidence += direction_evidence
    direct = [
        link for link in directed_evidence
        if link.get("evidenceCode") == EXPERIMENTAL and link.get("source") == "PubMed"
    ]
    exact_match = any(exact.intersection(row["rhea_master"]) for row in reactions)
    experimental_related = any(
        ev.get("evidenceCode") == EXPERIMENTAL for row in reactions for ev in row["evidence"]
    )
    # A reverse-use polymer reaction requires distinct evidence in that direction.
    if step.get("discovery_method") == "reaction_analogy":
        level, reason = "C", "相似反应数据库记录支持候选酶家族，目标底物和反应方向待验证。"
    elif direct and not step.get("direction_note"):
        level, reason = "A", "有 PubMed 引用的匹配反应实验注释"
    elif "rhea_match" in step and reviewed and exact_match:
        level, reason = "B", "人工审核的反应注释，当前记录未提供符合请求方向的直接实验引用"
    elif reviewed and (exact_match or experimental_related):
        level, reason = "B", "人工审核的匹配反应注释或近缘反应实验依据"
    else:
        level, reason = "C", (
            "Rhea 检索结果，需核验反应注释与方向" if "rhea_match" in step
            else "EC 或名称检索结果，需核验目标底物及方向"
        )
    return {
        "accession": accession, "name": name, "organism": organism.get("scientificName", ""),
        "taxonomy_id": organism.get("taxonId"), "sequence": sequence,
        **sequence_metadata(sequence, flag=description.get("flag")),
        "gene_names": [name for gene in record.get("genes", ()) if (name := gene.get("geneName", {}).get("value"))],
        "lineage": organism.get("lineage", []),
        "reviewed": reviewed, "evidence": level, "reason": reason, "exact_reaction_annotation": exact_match,
        "opposite_direction_only": step.get("opposite_rhea_id") in annotated_directions
        and annotated_directions.isdisjoint(required_directions or ()),
        "related_reaction_ids": sorted({identifier for row in reactions for identifier in row["rhea_master"]}
                                       & set(step.get("related_rhea", ()))),
        "ec": sorted(ecs), "reactions": reactions, "pubmed": evidence_ids(matched_evidence + directed_evidence),
        "source_file": origin, "version": record.get("entryAudit", {}),
        "source": f"https://www.uniprot.org/uniprotkb/{accession}/entry",
        "ncbi": ncbi_protein_references(record), "interpro": xrefs.get("InterPro", []),
        "pfam": xrefs.get("Pfam", []), "pdb": xrefs.get("PDB", []),
        "domain_annotations": annotated_domains(record),
        "alphafold": xrefs.get("AlphaFoldDB", []),
        "structure_links": {
            "pdb": [f"https://www.rcsb.org/structure/{key}" for key in xrefs.get("PDB", [])],
            "alphafold": [f"https://alphafold.ebi.ac.uk/entry/{key}" for key in xrefs.get("AlphaFoldDB", [])],
        },
        "active_sites": [feature for feature in record.get("features", []) if feature.get("type") == "Active site"],
        "experimental_site_annotations": [
            {key: feature[key] for key in ("location", "description", "evidences", "alternativeSequence") if key in feature}
            for feature in record.get("features", ()) if feature.get("type") == "Mutagenesis"
            and feature.get("description")
        ] if reviewed and organism.get("taxonId") in ANNOTATION_TAXA else [],
        "conditions": [
            comment for comment in record.get("comments", [])
            if comment.get("commentType") in {
                "COFACTOR", "ACTIVITY REGULATION", "BIOPHYSICOCHEMICAL PROPERTIES", "SUBUNIT",
            }
        ],
        "performance": {},
    }


def load_directions():
    path = RAW / "rhea-directions.tsv"
    if not path.exists():
        return {}
    with path.open(encoding="utf-8") as handle:
        rows = csv.reader(handle, delimiter="\t")
        next(rows, None)
        return {int(value): int(row[0]) for row in rows for value in row if value.isdecimal()}


def fasta_header(line):
    fields = line[1:].split(maxsplit=1)
    if not fields:
        return "", ""
    accession = fields[0]
    if accession.startswith(("sp|", "tr|")):
        accession = accession.split("|")[1]
    elif "|" in accession:
        tokens = accession.split("|")
        source_id = next((value for tag, value in zip(tokens, tokens[1:])
                          if tag in {"ref", "gb", "emb", "dbj"} and re.fullmatch(r"[A-Z][A-Z0-9_]+(?:\.\d+)?", value)),
                         None)
        if source_id:
            accession = source_id
        elif len(tokens) >= 3 and tokens[2].isdigit() and re.fullmatch(r"[A-Z]{3}\d+\.\d+", tokens[1]):
            accession = tokens[1]  # DDBJ translations identify the versioned protein after the CDS identifier.
    return accession, fields[1] if len(fields) > 1 else ""


def load_fasta(path):
    if not path.exists():
        return {}
    entries = {}
    accession = None
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            accession, _ = fasta_header(line)
            if accession:
                entries[accession] = []
        elif accession:
            entries[accession].append(line.strip())
    return {key: "".join(parts) for key, parts in entries.items()}


def verified_fasta(path):
    metadata = read_json(path.with_name(path.name + ".meta.json"), {})
    if not path.is_file() or digest(path) != metadata.get("sha256"):
        return {}
    return load_fasta(path)


def ncbi_fasta_description(path, accession):
    if path.is_file():
        for line in path.read_text(encoding="utf-8").splitlines():
            if line.startswith(">") and (header := fasta_header(line))[0] == accession:
                description = header[1]
                name, separator, organism = description.rpartition(" [")
                if separator and organism.endswith("]"):
                    return name or accession, organism[:-1]
                return description or accession, ""
    return accession, ""


def literature_proteins(step, species="", *, alternatives=False):
    experiments = step.get("alternatives" if alternatives else "experiments", ())
    if not experiments:
        return []
    snapshot = (step.get("alternative_sequence_snapshot", LITERATURE_ALTERNATIVES)
                if alternatives else step.get("sequence_snapshot"))
    path = RAW / snapshot if snapshot else None
    sequences = verified_fasta(path) if path else {}
    candidates = []
    for experiment in experiments:
        accession = experiment["accession"]
        sequence_path = path
        if experiment.get("sequence_database") == "uniprot":
            sequence_path = RAW / f"literature_uniprot_{accession}.fasta"
        if sequence_path is None:
            continue
        sequence = (sequences if sequence_path == path else verified_fasta(sequence_path)).get(accession, "")
        organism = experiment["organism"]
        if not valid_protein_sequence(sequence) or (species and species.casefold() not in organism.casefold()):
            continue
        is_refseq = accession.startswith("WP_")
        candidates.append({
            "accession": accession, "name": experiment["name"], "organism": organism,
            "evidence": experiment.get("evidence", "A"), "reason": experiment["evidence_note"],
            "exact_reaction_annotation": False,
            "ec": [], "family_ec": experiment["family_ec"], "lineage": [],
            "sequence": sequence, **sequence_metadata(sequence, flag=experiment.get("sequence_flag")),
            "source_file": sequence_path.name,
            "source": (f"https://www.uniprot.org/uniprotkb/{accession}/entry" if experiment.get("sequence_database") == "uniprot"
                       else f"https://www.ncbi.nlm.nih.gov/protein/{accession}"),
            "literature_source": f"https://doi.org/{experiment.get('doi', step['doi'])}",
            "interpro": [], "pfam": [], "pdb": experiment.get("pdb", []),
            "alphafold": experiment.get("alphafold", []), "pubmed": [],
            "ncbi": [accession] if sequence_path == path else [], "ncbi_exact_sequence": [accession] if is_refseq else [],
            "reviewed": False, "performance": {}, "conditions": [],
            "cluster_members": [accession], "exact_sequence_accessions": [accession],
        })
        if comparison := experiment.get("activity_comparison"):
            candidates[-1]["literature_activity_comparison"] = comparison
    return candidates


def ec_retrieval_plan(step, *, sync=False):
    """Resolve ECs from Rhea and its curated reaction cross-references."""
    from .sources import fetch, rhea_table_job, valid

    ec_format = r"(?:\d+\.){3}[\d-]+"
    directions = load_directions() if step.get("rhea") else {}
    masters = {str(directions.get(int(value), int(value))) for value in step.get("rhea", ())}
    evidence = []
    unavailable = []

    def rows(filename):
        path = RAW / filename
        metadata_path = path.with_name(filename + ".meta.json")
        metadata = read_json(metadata_path, {})
        if sync and sync != QUERY_ONLY and (not valid(path, ".tsv", filename) or metadata.get("sha256") != digest(path)):
            fetch(*rhea_table_job(filename), timeout=25)
            metadata = read_json(metadata_path, {})
        if not valid(path, ".tsv", filename) or metadata.get("sha256") != digest(path):
            unavailable.append(filename)
            return [], {}
        with path.open(encoding="utf-8-sig", newline="") as handle:
            result = [row for row in csv.DictReader(handle, delimiter="\t") if row["MASTER_ID"] in masters]
        return result, {"url": metadata.get("requested_url"), "sha256": metadata["sha256"]}

    if masters:
        direct, direct_source = rows("rhea2ec.tsv")
        seen = set()
        for row in direct:
            key = row["MASTER_ID"], row["ID"]
            if key not in seen and re.fullmatch(ec_format, row["ID"]):
                evidence.append({"rhea": int(row["MASTER_ID"]), "ec": row["ID"],
                                 "mapping": "rhea_direct_ec", **direct_source})
                seen.add(key)
        missing = masters - {value for value, _ in seen}
        if missing and sync == QUERY_ONLY and not step.get("ec"):
            from .online_reactions import rhea_record

            for master in sorted(missing):
                try:
                    online = rhea_record(int(master))
                except (OSError, ValueError, KeyError, TypeError):
                    unavailable.append(f"Rhea online:{master}")
                    continue
                evidence.extend({"rhea": int(master), "ec": ec, "mapping": "rhea_online_ec", "url": online["source"]}
                                for ec in online["ec"])
            missing -= {str(entry["rhea"]) for entry in evidence}
        if missing:
            from .kegg import API, reaction_records

            links, link_source = rows("rhea2kegg_reaction.tsv")
            references = {(row["MASTER_ID"], row["ID"]) for row in links
                          if row["MASTER_ID"] in missing and re.fullmatch(r"R\d{5}", row["ID"])}
            records = dict(reaction_records(sorted({identifier for _, identifier in references}), sync))
            for master, identifier in sorted(references):
                if identifier not in records:
                    unavailable.append(f"KEGG:{identifier}")
                    continue
                evidence.extend({"rhea": int(master), "ec": ec, "mapping": "rhea_curated_kegg_reaction_ec",
                                 "kegg_reaction": identifier, "kegg_url": API + "get/" + identifier, **link_source}
                                for ec in records[identifier].get("ENZYME", "").split() if re.fullmatch(ec_format, ec))
    original = {key: list(step.get(key, ())) for key in ("ec", "lookup", "related_ec")}
    original_codes = [ec for key in ("lookup", "ec", "related_ec") for ec in original[key]
                      if re.fullmatch(ec_format, ec)]
    mapped = sorted({entry["ec"] for entry in evidence})
    return {"original_ec": original["ec"], "original_lookup_ec": original["lookup"],
            "original_related_ec": original["related_ec"], "rhea_mapped_ec": mapped,
            "used_ec": list(dict.fromkeys([*original_codes, *mapped])), "sources": evidence,
            "unavailable_sources": unavailable}


def mapped_ec(step):
    return (step.get("ec_retrieval") or ec_retrieval_plan(step))["used_ec"]


def sequence_similarity(left, right, threshold):
    if min(len(left), len(right)) / max(len(left), len(right)) < threshold:
        return False
    matcher = SequenceMatcher(None, left, right, autojunk=False)
    return matcher.real_quick_ratio() >= threshold and matcher.quick_ratio() >= threshold and matcher.ratio() >= threshold


def base_order(row):
    return (
        EVIDENCE_ORDER[row["evidence"]], not row["exact_reaction_annotation"],
        -row.get("seed_alignment", {}).get("identity", 0),
        not row["reviewed"], row["accession"],
    )


def distinct(rows, threshold, order=base_order):
    groups = []
    for row in sorted(rows, key=order):
        group = next((other for other in groups if sequence_similarity(other["sequence"], row["sequence"], threshold)), None)
        members = set(row.get("cluster_members", ())) | {row["accession"]}
        exact = set(row.get("exact_sequence_accessions", ())) | {row["accession"]}
        if group is None:
            row["cluster_members"] = sorted(members)
            row["exact_sequence_accessions"] = sorted(exact)
            groups.append(row)
        else:
            group["cluster_members"] = sorted(set(group["cluster_members"]) | members)
            if row["sequence"] == group["sequence"]:
                group["exact_sequence_accessions"] = sorted(set(group["exact_sequence_accessions"]) | exact)
                if row.get("retrieval_evidence"):
                    group.setdefault("retrieval_evidence", []).extend(row["retrieval_evidence"])
            else:
                group.setdefault("cluster_variant_evidence", []).append({
                    "accession": row["accession"], "source": row.get("source"),
                    "sequence_sha256": fingerprint(row["sequence"]), "exact_sequence_accessions": sorted(exact),
                    "retrieval_evidence": row.get("retrieval_evidence", []),
                })
    return groups


def weights_valid(weights):
    if not weights or any(
        key not in OBJECTIVES or not math.isfinite(value) or value <= 0
        for key, value in weights.items()
    ):
        raise ValueError("目标权重应包含有效指标及有限正数。")
    total = sum(weights.values())
    if not math.isfinite(total):
        raise ValueError("权重总和超出范围。")
    return {key: value / total for key, value in weights.items()}


def performance_order(row):
    value = row["performance_score"]
    return (value is None, -(value or 0))


def score(rows, weights, *, include_pareto=True, tiebreaker=base_order):
    eligible = [
        row for row in rows if all(
            isinstance(row["performance"].get(key), (float, int))
            and math.isfinite(row["performance"][key]) for key in weights
        )
    ]
    ranges = {
        name: (min(row["performance"][name] for row in eligible), max(row["performance"][name] for row in eligible))
        for name in weights if eligible
    }
    for row in rows:
        row.update(performance_score=None, normalized={}, pareto=None)
    for row in eligible:
        for name, (lo, hi) in ranges.items():
            relative = (row["performance"][name] - lo) / (hi - lo) if hi > lo else 0.5
            row["normalized"][name] = relative if OBJECTIVES[name] == 1 else 1 - relative
        row["performance_score"] = sum(weights[name] * row["normalized"][name] for name in weights)
    if include_pareto:
        for row in eligible:
            row["pareto"] = not any(
                all(other["normalized"][name] >= row["normalized"][name] for name in weights)
                and any(other["normalized"][name] > row["normalized"][name] for name in weights)
                for other in eligible
            )
    return sorted(rows, key=lambda row: (*performance_order(row), tiebreaker(row)))


def load_measurements(path, assay):
    if not assay:
        raise ValueError("请用 --assay 指定可比较的测定批次。")
    records = {}
    with path.open(encoding="utf-8-sig", newline="") as handle:
        batch = csv.DictReader(handle)
        columns = {"step", "accession", "metric", "value", "unit", "assay", "source"}
        if not columns <= set(batch.fieldnames or ()):
            raise ValueError("测量表需有 step, accession, metric, value, unit, assay, source 七列。")
        for row in batch:
            if row["assay"] != assay:
                continue
            metric = row["metric"]
            value = float(row["value"])
            if (
                metric not in METRIC_UNITS or row["unit"] != METRIC_UNITS[metric]
                or not math.isfinite(value) or not row["source"].strip()
                or (metric != "tm" and value < 0)
                or (metric == "solubility" and value > 1)
            ):
                raise ValueError(f"测量表第 {batch.line_num} 行的指标、单位、值或来源无效。")
            key = (row["step"], row["accession"], metric)
            if key in records:
                raise ValueError(f"同一测定批次存在重复指标，位于第 {batch.line_num} 行。")
            records[key] = {"value": value, "unit": row["unit"], "assay": assay, "source": row["source"]}
    if not records:
        raise ValueError("指定的测定批次在表中没有可用记录。")
    return records


def apply_measurements(rows, step_id, records, metrics):
    for row in rows:
        candidates = {}
        for metric in metrics:
            meas = [
                records[(step_id, accession, metric)]
                for accession in row["exact_sequence_accessions"]
                if (step_id, accession, metric) in records
            ]
            if meas and all(item["value"] == meas[0]["value"] for item in meas):
                candidates[metric] = meas[0]
        row["performance"] = {metric: value["value"] for metric, value in candidates.items()}
        row["performance_evidence"] = candidates


def retrieve(key, step, directions, species):
    cache_key = snapshot_key(key, species)
    by_id = {}
    coverage = {}
    excluded = []
    ncbi = {}
    for prefix in dict.fromkeys((key, cache_key)):
        pattern = f"{prefix}_{step['id']}_ncbi"
        for path in sorted(RAW.glob(pattern + "*.fasta")):
            ncbi.update(verified_fasta(path))
    ncbi_path = RAW / checkpoint_name(cache_key, step)
    checkpoint = verified_snapshot(ncbi_path)
    if checkpoint is None and cache_key != key:
        ncbi_path = RAW / checkpoint_name(key, step)
        checkpoint = verified_snapshot(ncbi_path)
    supplemental = (checkpoint or {}).get("candidates", {})
    ncbi.update({accession: row["sequence"] for accession, row in supplemental.items()})
    links_by_uniprot = {}
    for link in (checkpoint or {}).get("mappings", ()):
        links_by_uniprot.setdefault(link["uniprot"], []).append(link)
    ncbi_versions = {}
    for versioned in ncbi:
        ncbi_versions.setdefault(versioned.partition(".")[0], []).append(versioned)
    fallback_labels = []
    complete_docs = {}
    for label in ("catalogue", "reviewed", "unreviewed"):
        path = RAW / f"{cache_key}_{step['id']}_{label}.json"
        doc = verified_snapshot(path)
        if doc is None and cache_key != key:
            path = RAW / f"{key}_{step['id']}_{label}.json"
            doc = verified_snapshot(path)
            if doc is not None:
                fallback_labels.append(label)
        if doc is not None:
            complete_docs[label] = doc, path.name
            if label == "catalogue":
                break
    catalogue = complete_docs.get("catalogue")
    if catalogue:
        entries = catalogue[0]["results"]
        reviewed = sum("Swiss-Prot" in row.get("entryType", "") for row in entries)
        coverage.update(reviewed=reviewed, unreviewed=len(entries) - reviewed)
    else:
        coverage.update({label: len(complete_docs[label][0]["results"]) if label in complete_docs else None
                         for label in ("reviewed", "unreviewed")})
    mapped, mismatch, unavailable = 0, 0, 0
    for doc, filename in complete_docs.values():
        for record in doc["results"]:
            accession = record["primaryAccession"]
            identifiers = ncbi_protein_references(record)
            returned = {candidate for name in identifiers
                        for candidate in ([name] if name in ncbi else
                                          ncbi_versions.get(name, ()) if "." not in name else ())}
            sequence = record.get("sequence", {}).get("value", "")
            sequence_origin = "UniProtKB"
            reason = None
            organism = record.get("organism", {})
            if "Viruses" in organism.get("lineage", ()):
                reason = "viral_lineage"
            elif species and species.casefold() not in organism.get("scientificName", "").casefold():
                reason = "outside_requested_species"
            elif not sequence:
                recovered = {ncbi[candidate] for candidate in returned if valid_protein_sequence(ncbi[candidate])}
                if len(recovered) == 1:
                    sequence, = recovered
                    record = {**record, "sequence": {"value": sequence}}
                    sequence_origin = "NCBI Protein"
                    mapped += 1
                else:
                    reason = "ambiguous_ncbi_sequence" if len(recovered) > 1 else "sequence_unavailable"
            if reason is None and not valid_protein_sequence(sequence):
                reason = "invalid_residues"
            if reason:
                excluded.append({"accession": accession, "reason": reason, "ncbi_protein_ids": identifiers,
                                 "source_file": filename})
                continue
            row = read_candidate(record, step, directions, filename)
            if step.get("discovery_method") == "reaction_analogy":
                row["discovery_method"] = "reaction_analogy"
            row["ncbi_exact_sequence"] = sorted(candidate for candidate in returned if ncbi[candidate] == sequence)
            for identifier in identifiers:
                resolved = [candidate for candidate in returned if candidate == identifier or
                            ("." not in identifier and identifier == candidate.partition(".")[0])]
                mismatch += bool(resolved) and not any(ncbi[candidate] == sequence for candidate in resolved)
                unavailable += not resolved
            row["retrieval_evidence"] = [{
                "accession": accession, "secondary_accessions": record.get("secondaryAccessions", []),
                "ncbi_protein_ids": identifiers, "ncbi_exact_sequence": row["ncbi_exact_sequence"],
                "sequence_origin": sequence_origin,
                **sequence_metadata(sequence, flag=row["sequence_flag"], partial=row["fragment"]),
                "reviewed": row["reviewed"], "source_file": filename, "source": row["source"],
                "ec": row["ec"], "reactions": row["reactions"], "pubmed": row["pubmed"],
                "pfam": row["pfam"], "interpro": row["interpro"],
                "domain_annotations": row["domain_annotations"],
                "query_batches": record.get("_retrieval_batches", [1]),
                "ncbi_mappings": links_by_uniprot.get(accession, []),
                "matched_annotations": {"exact_reaction": row["exact_reaction_annotation"], "name": row["name"]},
            }]
            if accession in by_id and by_id[accession]["sequence"] == sequence:
                by_id[accession]["retrieval_evidence"].extend(row["retrieval_evidence"])
            elif accession in by_id:
                excluded.append({"accession": accession, "reason": "accession_sequence_conflict",
                                 "ncbi_protein_ids": identifiers, "source_file": filename})
            else:
                by_id[accession] = row
    ncbi_accessions = set()
    for accession, record in supplemental.items():
        sequence = record["sequence"]
        channels = record["channels"]
        links = [link for link in record["links"] if link["status"] != "conflicting_ncbi_sequence_for_version"]
        reason = None
        if not channels and not links:
            reason = "ncbi_no_verified_retrieval_evidence"
        elif not valid_protein_sequence(sequence):
            reason = "ncbi_sequence_quality"
        elif species and record.get("organism") and species.casefold() not in record["organism"].casefold():
            reason = "outside_requested_species"
        elif species and not record.get("organism") and not any(link["uniprot"] in by_id for link in links):
            reason = "ncbi_species_unverified"
        if reason:
            excluded.append({"accession": accession, "reason": reason, "source_file": ncbi_path.name})
            continue
        projected = {"primaryAccession": accession, "organism": {"scientificName": record.get("organism", "")},
                     "sequence": {"value": sequence},
                     "proteinDescription": {"recommendedName": {"fullName": {"value": record.get("name", "")}}}}
        candidate = read_candidate(projected, step, directions, ncbi_path.name)
        flag = record.get("sequence_flag") or ""
        if not flag and re.search(r"\b(?:partial|fragment)\b(?:\s*[)\]])?\s*$", record.get("name", ""), re.I):
            flag = "partial (NCBI definition)"
        if not flag and record.get("archive_provider") == "pdb":
            flag = "PDB chain without a completeness annotation"
        metadata = sequence_metadata(sequence, flag=flag, partial=record.get("partial"))
        candidate.update(metadata)
        endpoint = f"https://www.ncbi.nlm.nih.gov/protein/{accession}"
        origins = sorted({link["sequence_origin"] for link in links} | ({"NCBI Protein"} if channels else set()))
        candidate.update(source=endpoint, reason="NCBI 检索或数据库交叉引用支持，目标反应待验证。",
                         ncbi=[accession], ncbi_exact_sequence=[accession], ncbi_channels=channels)
        candidate["retrieval_evidence"] = [{
            "accession": accession, "secondary_accessions": [], "ncbi_protein_ids": [accession],
            "ncbi_exact_sequence": [accession], "sequence_origin": origins, "reviewed": None,
            "source_file": ncbi_path.name, "source": endpoint, "channels": channels, "ncbi_mappings": links,
            **metadata,
            "uniparc_id": record.get("uniparc_id"),
        }]
        if accession in by_id:
            if by_id[accession]["sequence"] == sequence:
                by_id[accession]["retrieval_evidence"].extend(candidate["retrieval_evidence"])
            else:
                excluded.append({"accession": accession, "reason": "accession_sequence_conflict",
                                 "source_file": ncbi_path.name})
                continue
        else:
            by_id[accession] = candidate
        ncbi_accessions.add(accession)
    if by_id:
        groups = {}
        for row in sorted(by_id.values(), key=lambda row: (row["source_file"] == ncbi_path.name, base_order(row))):
            representative = groups.setdefault(row["sequence"], row)
            if representative is not row:
                representative["retrieval_evidence"].extend(row["retrieval_evidence"])
        rows = list(groups.values())
        for row in rows:
            evidence = row["retrieval_evidence"]
            row["cluster_members"] = sorted({item["accession"] for item in evidence})
            row["exact_sequence_accessions"] = sorted({identifier for item in evidence
                                                        for identifier in [item["accession"], *item["ncbi_exact_sequence"]]})
            row["uniprot_aliases"] = sorted({alias for item in evidence for alias in item["secondary_accessions"]})
            row["ncbi"] = sorted({name for item in evidence for name in item["ncbi_protein_ids"]})
            row["ncbi_exact_sequence"] = sorted({name for item in evidence for name in item["ncbi_exact_sequence"]})
            statuses = {item["sequence_completeness"] for item in evidence}
            row["sequence_completeness_sources"] = sorted(statuses)
            if "complete" in statuses:
                row.update(fragment=False, sequence_completeness="complete")
            elif "fragment" in statuses:
                row.update(fragment=True, sequence_completeness="fragment")
    else:
        rows = []
    retrieval = catalogue[0].get("retrieval", {}) if catalogue else {}
    ncbi_search_complete = (checkpoint or {}).get("search_complete")
    ec_cache_mismatches = {}
    if step.get("ec_retrieval", {}).get("rhea_mapped_ec"):
        if catalogue:
            expected_urls = [url for _, url in queries(step, 500, species if cache_key != key and not fallback_labels else "")]
            actual_urls = [row["query_url"] for row in retrieval.get("channels", ())]
            if expected_urls != actual_urls:
                ec_cache_mismatches["uniprot"] = {"expected": expected_urls, "cached": actual_urls}
        if checkpoint is not None:
            expected_queries = search_routes(step, species if cache_key != key and ncbi_path.name == checkpoint_name(cache_key, step) else "")
            actual_queries = {name: row.get("query") for name, row in checkpoint.get("channels", {}).items()}
            if "ec" in expected_queries and expected_queries["ec"] != actual_queries.get("ec"):
                ec_cache_mismatches["ncbi"] = {"expected": expected_queries["ec"], "cached": actual_queries.get("ec")}
                ncbi_search_complete = False
    retrieval_complete = retrieval.get("complete", False) and "uniprot" not in ec_cache_mismatches
    official_sequences = {row["sequence"] for row in by_id.values() if row["source_file"] != ncbi_path.name}
    ncbi_added = len({by_id[key]["sequence"] for key in ncbi_accessions} - official_sequences)
    uniprot_downloaded = sum(len(doc["results"]) for doc, _ in complete_docs.values())
    return rows, {
        **coverage, "ncbi_sequences": len(ncbi),
        "excluded_viral_records": sum(item["reason"] == "viral_lineage" for item in excluded),
        "species_fallback_to_global": fallback_labels,
        "retrieval_complete": retrieval_complete,
        "retrieval_status": ("complete" if retrieval_complete else "incomplete") if catalogue else
                            ("legacy_snapshot" if complete_docs else "unavailable"),
        "database_matches": retrieval.get("total"), "downloaded": uniprot_downloaded,
        "uniprot_release": retrieval.get("release"), "query_url": next(iter(retrieval.get("pages", ())), None),
        "uniprot_query_batches": retrieval.get("channels", ()),
        "uniprot_batch_downloaded": retrieval.get("batch_downloaded", uniprot_downloaded),
        "uniprot_overlap_accession_records": retrieval.get("overlap_accession_records", 0),
        "pages": retrieval.get("page_count", 0), "download_error": retrieval.get("error"),
        "retained_accessions": len(by_id), "deduplicated_candidates": len(rows),
        "sequence_completeness_counts": dict(Counter(row["sequence_completeness"] for row in by_id.values())),
        "recovered_from_ncbi": mapped, "ncbi_exact_links": sum(len(row.get("ncbi_exact_sequence", ())) for row in rows),
        "ncbi_link_mismatches": mismatch,
        "ncbi_links_without_verified_sequence": unavailable, "excluded_records": excluded,
        "ncbi_independent_channels": (checkpoint or {}).get("channels", {}),
        "ncbi_search_complete": ncbi_search_complete,
        "ec_query_cache_mismatches": ec_cache_mismatches,
        "ncbi_accessions_downloaded": len(supplemental),
        "ncbi_accessions_admitted": len(ncbi_accessions), "ncbi_unique_sequences_added": ncbi_added,
        "ncbi_mapping_statuses": dict(Counter(link["status"] for link in (checkpoint or {}).get("mappings", ()))),
        "exclusion_counts": dict(Counter(item["reason"] for item in excluded)),
        "collapsed_accession_records": len(by_id) - len(rows),
        "ncbi_sequence_archive_lookup": (checkpoint or {}).get("sequence_archive_lookup"),
        "ncbi_evidence_file": ncbi_path.name if checkpoint is not None else None,
    }


def mine_with_seeds(rows, literature, seeds, threshold, structural_search=None, site_screen=None, prepare_sites=None,
                    audit=None):
    if not seeds:
        return [], 0, None
    seed_sequences = {seed["sequence"] for seed in seeds}
    seed_species = {" ".join(seed.get("organism", "").casefold().split()[:2]) for seed in seeds}
    pool = []
    sites = sites_by_reference(site_screen)
    requires_sites = any(site["mode"] == "retain" for rules in sites.values() for site in rules)
    positions = {accession: site_positions(rules) for accession, rules in sites.items()}
    reference_by_id = {seed["accession"]: seed for seed in seeds}
    minimum_length_ratio = MIN_COVERAGE if structural_search and structural_search.engine else 0.75
    excluded = []
    for row in [*literature, *rows]:
        if row["sequence"] in seed_sequences:
            excluded.append({"accession": row["accession"], "reason": "same_sequence_as_seed"})
            continue
        if not row.get("literature_source") and not any(
            min(row["length"], len(seed["sequence"])) / max(row["length"], len(seed["sequence"])) >= minimum_length_ratio
            for seed in seeds
        ):
            excluded.append({"accession": row["accession"], "reason": "below_seed_length_ratio"})
            continue
        alignment = align_to_seeds(row["sequence"], seeds, positions)
        row["seed_alignment"] = alignment
        organism = " ".join(row["organism"].casefold().split()[:2])
        if organism and organism in seed_species and row["seed_alignment"]["identity"] >= 0.98:
            excluded.append({"accession": row["accession"], "reason": "same_species_high_identity"})
            continue
        reference = alignment["seed_accession"]
        if reference in sites:
            rules = [site for site in sites[reference]
                     if site["mode"] != "prioritize" or row.get("taxonomy_id") in SITE_PRIORITY_TAXA]
            if rules:
                annotate_sequence_sites(row, reference_by_id[reference], alignment, rules)
        elif requires_sites:
            row["residue_screen"] = {"seed_accession": reference, "sites": [], "requires_sites": True}
        alignment.pop("mapped_positions", None)
        pool.append(row)
    structure = (structural_search.score(pool, seeds, prepare_sites=prepare_sites,
                                        **({"cached_only": True, "fill_missing": True}
                                           if getattr(structural_search, "sync", None) == QUERY_ONLY
                                           else {})) if structural_search else None)
    accepted = []
    site_counts = Counter()
    disagreements = []
    for row in pool:
        has_structure = structure_priority(row)[0] == 0
        accepted_candidate = bool(row.get("literature_source") or passes_homology(row["seed_alignment"]) or has_structure)
        if (accepted_candidate and not row.get("literature_source") and not row["exact_reaction_annotation"]
                and row.get("discovery_method") != "reaction_analogy"):
            row["evidence"] = "C"
            method = "结构比对" if has_structure else "序列筛选"
            row["reason"] = f"数据库家族记录与参考酶通过{method}，目标底物及产物仍需实验核验。"
        if screen := row.get("residue_screen"):
            review_structure_sites(row, structure or {"status": "aligner_unavailable"})
            record_site_review(site_counts, row)
            if screen.get("sequence_disagreement") or screen["review"] == "different":
                disagreements.append({
                    "accession": row["accession"], "seed_accession": screen["seed_accession"],
                    "sites": [site for site in screen["sites"] if site["status"] == "different"
                              or site["structure"]["status"] == "different"],
                    "structure_alignment": screen.get("structure_alignment"),
                    "review": screen["review"], "accepted": accepted_candidate,
                })
            if getattr(structural_search, "sync", None) == QUERY_ONLY and screen["review"] == "different" \
                    and row["evidence"] != "A":
                excluded.append({"accession": row["accession"], "reason": "excluded_verified_required_site"})
                disagreements[-1]["accepted"] = False
                continue
        if accepted_candidate:
            accepted.append(row)
        else:
            excluded.append({"accession": row["accession"], "reason": "below_seed_homology_or_structure_threshold"})
    if site_screen:
        site_screen["counts"] = dict(site_counts)
        site_screen["sequence_disagreements"] = disagreements

    def order(row):
        return residue_gate_priority(row), structure_priority(row), residue_priority(row), base_order(row)

    grouped = distinct(accepted, threshold, order=order)
    if audit is not None:
        audit.update(input_count=len(rows) + len(literature), aligned_count=len(pool), accepted_count=len(accepted),
                     grouped_count=len(grouped), excluded=excluded)
    return grouped, len(accepted), structure


def compare_stage_conditions(row, step, stages):
    comparisons = []
    property_names = {"phDependence": "pH", "temperatureDependence": "temperature_C"}
    optimum_patterns = {
        "pH": r"Optimum pH is (?:between )?(\d+(?:\.\d+)?)(?:\s*(?:-|and)\s*(\d+(?:\.\d+)?))?\.",
        "temperature_C": (
            r"Optimum temperature is (?:between )?(\d+(?:\.\d+)?)(?:\s*(?:-|and)\s*(\d+(?:\.\d+)?))?"
            r" degrees Celsius\."
        ),
    }
    for stage in step.get("applies_to_stages", [step["stage"]]):
        conditions = stages.get(str(stage), {})
        for field, metric in property_names.items():
            if metric not in conditions:
                continue
            claims = []
            for comment in row["conditions"]:
                for entry in comment.get(field, {}).get("texts", []):
                    text = entry.get("value", "")
                    match = re.match(optimum_patterns[metric], text, re.I)
                    if match and any(ev.get("evidenceCode") == EXPERIMENTAL for ev in entry.get("evidences", [])):
                        lo, hi = float(match[1]), float(match[2] or match[1])
                        if hi >= lo:
                            claims.append({
                                "min": lo, "max": hi, "text": text, "evidence": entry["evidences"],
                            })
            value = conditions[metric]
            found = [claim["min"] <= value <= claim["max"] for claim in claims]
            if found and all(found):
                status = "within_reported_optimum"
            elif found and not any(found):
                status = "outside_reported_optimum"
            else:
                status = "unknown"
            comparisons.append({
                "stage": stage, "metric": metric, "stage_value": value,
                "status": status, "reported_optima": claims,
            })
    return comparisons


def cascade(case, steps):
    available = set(case["inputs"])
    producers = {}
    links = []
    missing = []
    balances = Counter()
    for step in steps:
        equation = parse(step["equation"])
        if step["role"] == "auxiliary":
            continue
        for name, count in equation["reactants"].items():
            if name in producers:
                links.append({"from": producers[name], "to": step["id"], "metabolite": name})
            if name not in available:
                missing.append({"step": step["id"], "metabolite": name})
            balances[name] -= count
        available.update(equation["products"])
        for name, count in equation["products"].items():
            producers[name] = step["id"]
            balances[name] += count
    stages = list(case["stages"].values())
    stage_status = "分阶段设定不同" if len({(s["pH"], s["temperature_C"]) for s in stages}) > 1 else "缺少可比条件窗口"
    return {
        "links": links, "unavailable_reactants": missing,
        "symbolic_net_stoichiometry": {key: value for key, value in balances.items() if value},
        "auxiliary": [step["id"] for step in steps if step["role"] == "auxiliary"],
        "stages": case["stages"], "stage_status": stage_status,
        "cofactors": sorted({
            value for step in steps for value in (
                set(step.get("cofactors", [])) | (set(parse(step["equation"])["reactants"]) & {"atp", "coa", "oxygen", "polyp"})
            )
        }),
        "cautions": case["cautions"],
    }


def benchmark(key, steps, rows, limit):
    references = read_json(BENCHMARKS / "references.json", {}).get(key, {})
    details = []
    for step in steps:
        for expected in references.get(step["id"], []):
            query = expected.get("accession")
            rank = next((
                index for index, row in enumerate(rows[step["id"]][:limit], 1)
                if query in row["exact_sequence_accessions"]
                or expected.get("sha256") == fingerprint(row["sequence"])
            ), None)
            details.append({**expected, "step": step["id"], "rank": rank})
    evaluable = [row for row in details if row.get("accession") or row.get("sha256")]
    return {
        "references": details, "eligible": len(evaluable), "hits": sum(row["rank"] is not None for row in evaluable),
        "recall_at_k": sum(row["rank"] is not None for row in evaluable) / len(evaluable) if evaluable else None,
        "mrr": sum(1 / row["rank"] for row in evaluable if row["rank"]) / len(evaluable) if evaluable else None,
        "k": limit,
    }


def order_screening_candidates(ordered, prediction, structure, site_screen):
    if prediction is not None:
        ordered.sort(key=lambda row: (residue_gate_priority(row), structure_priority(row)[0],
                                      performance_order(row), structure_priority(row)[1], residue_priority(row)))
        prediction["complete_scores"] = sum(row["performance_score"] is not None for row in ordered)
    elif structure or site_screen:
        ordered.sort(key=lambda row: (residue_gate_priority(row), structure_priority(row), residue_priority(row)))


def run(reaction, limit=30, threshold=0.95, species="", weights=None, measurements=None, assay=None,
        exploratory_models=False, *, resolved=None, structural_search=None, sync_model_inputs=False,
        expression_host=None, progress=None, structure_literature=None, screening_goals=(),
        candidate_lookup_online=False, checkpoints=None, manual_site_review=False, cascade_seed_search=False):
    if not 1 <= limit <= 30 or not 0.8 <= threshold <= 1:
        raise ValueError("候选上限须为 1–30，序列相似性阈值须为 0.80–1.00。")
    key, steps, route_source = resolved or resolve(reaction)
    case = CASES.get(key, {
        "title": "多步反应酶候选" if route_source == "explicit_chain" else f"{steps[0]['label']} 酶候选",
        "target": reaction, "doi": steps[0].get("doi") if route_source == "literature_match" else None,
        "stages": {}, "observations": [],
    })
    directions = load_directions()
    weights = weights_valid(weights if weights is not None else {"kcat": 1})
    solubility_requested = exploratory_models and "solubility" in weights
    if solubility_requested:
        expression_host = (species if expression_host is None else expression_host).strip()
    else:
        expression_host = None
    measured = load_measurements(measurements, assay) if measurements else {}
    if measured and exploratory_models:
        raise ValueError("每次运行请选择实测值或探索性模型。")
    solubility_model = None
    if exploratory_models:
        from .activity import activity_context
        from .models import predict_baselines, solubility_prediction_model

        if solubility_requested:
            solubility_model = solubility_prediction_model(expression_host)
    model_info = {}
    if manual_site_review and structural_search is not None:
        structural_search.cache_alignment_inputs = True
    ranked = {}
    raw_pools = {}
    step_results = []
    for step_index, step in enumerate(steps):
        step_checkpoint = None
        if checkpoints is not None:
            from .checkpoints import input_signature

            step_checkpoint = checkpoints.section(f"{step['id']}_{input_signature(step)[:16]}")
            if structural_search is not None:
                structural_search.checkpoints = step_checkpoint.section("alignment_batches")
        screening_mode = "manual_site_review" if manual_site_review else None
        if cascade_seed_search:
            screening_mode = f"cascade_seed_search_v1:{screening_mode or 'standard'}"
        if step_checkpoint is not None and (saved := step_checkpoint.load("ranked", identity=screening_mode)) is not None:
            stepped, ordered, used, raw, enriched_step = saved
            retrieved = step_checkpoint.load("retrieved") if raw else None
            if not raw or retrieved is not None:
                ranked[step["id"]] = ordered
                model_info.update(used)
                step.update(enriched_step)
                if retrieved is not None:
                    raw_pools[step["id"]] = retrieved["rows"]
                step_results.append(stepped)
                continue
        def advance(fraction, label):
            if progress:
                progress(round(25 + 63 * (step_index + fraction) / len(steps)), f"{step['label']} · {label}")

        prediction = None
        used = {}
        screened = step_checkpoint.load("screened", identity=screening_mode) if step_checkpoint is not None else None
        if screened is not None and screened["raw"] and step_checkpoint.load("retrieved") is None:
            screened = None
        if screened is not None:
            rows, coverage, structure = screened["rows"], screened["coverage"], screened["structure"]
            seeds, mining_expected = screened["seeds"], screened["mining_expected"]
            hit_count, mining_audit = screened["hit_count"], screened["mining_audit"]
            step.update(screened["step"])
            if screened["raw"]:
                raw_pools[step["id"]] = step_checkpoint.load("retrieved")["rows"]
        else:
            advance(0, "读取候选数据库与注释")
            seeds = step.get("seed_records")
            structure = None
            mining_expected = seeds is not None or bool(step.get("experiments"))
            if seeds is None:
                seeds = literature_proteins(step) if step.get("experiments") else []
            mining = bool(seeds)
            hit_count = 0
            mining_audit = {}
            reference_candidates = []
            site_references = set()
            compare_prepared_sites = False

            def identify_sites(candidates, references):
                if not structure_literature:
                    return
                screen = structure_literature(step, references)
                if manual_site_review or mining or not screen:
                    return
                reference, = references
                rules = [site for site in sites_by_reference(screen).get(reference["accession"], ())
                         if site["mode"] in {"prioritize", "retain"}]
                for candidate in candidates:
                    if rules and candidate.get("taxonomy_id") in SITE_PRIORITY_TAXA:
                        candidate["residue_screen"] = {
                            "seed_accession": reference["accession"], "sites": [dict(site) for site in rules],
                        }

            if step["role"] == "chemical" or step.get("resolution_error"):
                rows, coverage = [], {}
            else:
                source_key, source_step = step_source(key, step)
                if not mining:
                    advance(0.04, "按本步反应检索数据库参考酶")
                def retrieve_step():
                    matches, audit = retrieve(source_key, source_step, directions, species)
                    if candidate_lookup_online and not any(row.get("exact_reaction_annotation") and row["evidence"] == "A"
                                                          and not row.get("opposite_direction_only") for row in matches):
                        from .online_proteins import merge_reaction_candidates, reaction_candidates

                        advance(0.12, "按目标反应补查 UniProt 和 NCBI")
                        public, status = reaction_candidates(step, species)
                        before = len(matches)
                        matches = merge_reaction_candidates(matches, public)
                        audit["public_lookup"] = {**status, "added_sequences": len(matches) - before}
                    return {"rows": matches, "coverage": audit}

                found = step_checkpoint.reuse("retrieved", retrieve_step) if step_checkpoint is not None else retrieve_step()
                rows, coverage = found["rows"], found["coverage"]
                if cascade_seed_search:
                    from .cascade_discovery import search_seed_candidates
                    from .online_proteins import merge_reaction_candidates

                    advance(0.18, "使用参考序列检索同源候选")

                    def search_homologs():
                        homologs, receipt = search_seed_candidates(seeds, species, step_checkpoint)
                        return {"rows": homologs, "receipt": receipt}

                    existing = step_checkpoint.load("cascade_homologs") if step_checkpoint is not None else None
                    hits = existing or search_homologs()
                    if step_checkpoint is not None and existing is None and hits["receipt"]["status"] == "complete":
                        step_checkpoint.save("cascade_homologs", hits)
                    rows = merge_reaction_candidates(rows, hits["rows"])
                    step["cascade_seed_retrieval"] = hits["receipt"]
                if mining:
                    raw_pools[step["id"]] = rows
                    alternatives = literature_proteins(step, species, alternatives=True) if step.get("alternatives") else []
                    if step.get("experiments"):
                        alternatives += literature_proteins(step, species)
                    advance(0.22, "检索三维坐标、补齐模型并复核结构")
                    rows, hit_count, structure = mine_with_seeds(
                        rows, alternatives, seeds, threshold, structural_search,
                        None if manual_site_review else step.get("literature_site_screen"),
                        prepare_sites=identify_sites if structure_literature else None,
                        audit=mining_audit,
                    )
                else:
                    site_references = {
                        row["accession"] for row in rows
                        if not manual_site_review and row.get("pdb") and (profile := verified_site_profile(step, row))
                        and any(site["mode"] in {"retain", "prioritize"}
                                for goal in screening_goals for site in profile["sites"].get(goal, ()))
                    }
                    reference_candidates = reaction_references(rows, site_references)
                    if candidate_lookup_online and structural_search and structure_literature:
                        from .online_proteins import curated_reference_examples, reference_examples, verify_reference_entry

                        selected = reference_examples(rows)
                        if selected:
                            advance(0.18, "选择示例酶并核验文献位点")
                            reference_candidates = [verify_reference_entry(row) for row in selected]
                            structure_literature(step, reference_candidates)
                        rules = sites_by_reference(step.get("literature_site_screen"))
                        if not rules and (curated := curated_reference_examples(step, QUERY_ONLY, reference_candidates)):
                            families = {row["reference_families"] for row in curated}
                            reference_candidates = [*curated, *(row for row in reference_candidates
                                                               if row.get("reference_families") not in families)]
                            structure_literature(step, reference_candidates)
                            rules = sites_by_reference(step.get("literature_site_screen"))
                            selected = curated
                        if selected and not manual_site_review:
                            for row in rows:
                                assign_sequence_sites(row, reference_candidates, rules)
                            compare_prepared_sites = True
            if step["role"] != "chemical":
                basis = ("provided" if step.get("seed_records") else "literature") if mining else "database"
                step["reference_selection"] = {
                    "basis": basis, "status": "found" if seeds or reference_candidates else "unavailable",
                    "proteins": [{field: row[field] for field in ("accession", "name")}
                                 for row in (seeds if mining else reference_candidates)],
                }
            if structural_search and not mining and step["role"] != "chemical":
                advance(0.52, "检索三维坐标并比较整体结构" if manual_site_review else "检索三维坐标、比对结构并复核关键位点")
                structure = structural_search.score(
                    rows, reference_candidates if compare_prepared_sites else [],
                    prepare_sites=identify_sites if structure_literature and not compare_prepared_sites else None,
                    site_references=site_references, reference_candidates=reference_candidates,
                    **({"cached_only": True, "fill_missing": True} if candidate_lookup_online else {}),
                )
                if not manual_site_review and (site_screen := step.get("literature_site_screen")):
                    site_counts = Counter()
                    retained = []
                    excluded_sites = []
                    for row in rows:
                        if row.get("residue_screen"):
                            review_structure_sites(row, structure)
                            record_site_review(site_counts, row)
                            if compare_prepared_sites and row["residue_screen"]["review"] == "different" \
                                    and row["evidence"] != "A":
                                excluded_sites.append(row["accession"])
                                continue
                        retained.append(row)
                    site_screen["counts"] = dict(site_counts)
                    if compare_prepared_sites:
                        site_screen["excluded_verified_required_site"] = excluded_sites
                    rows = retained
            if cascade_seed_search and step["role"] != "chemical" and not step.get("resolution_error"):
                from .cascade_analysis import keep_literature_references

                for row in rows:
                    if any(hit.get("type") == "MMseqs2" and hit.get("association_scope") == "sequence_only"
                           for hit in row.get("retrieval_evidence", ())):
                        row["cascade_candidate_source"] = "homolog"
                rows = keep_literature_references(rows, step, species)
            if step_checkpoint is not None and step.get("cascade_seed_retrieval", {}).get("status", "complete") == "complete":
                step_checkpoint.save("screened", {
                    "rows": rows, "coverage": coverage, "structure": structure, "seeds": seeds,
                    "mining_expected": mining_expected, "hit_count": hit_count, "mining_audit": mining_audit,
                    "step": step, "raw": step["id"] in raw_pools,
                }, identity=screening_mode)
        for row in rows:
            row["stage_optimum_alignment"] = compare_stage_conditions(row, step, case["stages"])
        if measured:
            apply_measurements(rows, step["id"], measured, weights)
        if exploratory_models and step["role"] != "chemical":
            advance(0.68, "计算活性、可溶性或热稳定性预测")
            activity = activity_context(step, case["stages"], sync_model_inputs) if rows and "kcat" in weights else None
            missing_reasons = {}
            prediction_options = {}
            if step_checkpoint is not None:
                prediction_options["checkpoints"] = step_checkpoint.section("property_batches")
                prediction_options["batch_report"] = lambda **batch: advance(0.68, f"已保存 {batch['kind']} 第 {batch['batch']} 批预测")
            used = predict_baselines(rows, weights, activity=activity, expression_host=expression_host,
                                     solubility_model=solubility_model, missing_reasons=missing_reasons, **prediction_options)
            model_info.update(used)
            prediction = {
                "models": list(used), "missing_models": [metric for metric in weights if metric not in used],
                "activity_context": activity, "candidate_count": len(rows), "missing_reasons": missing_reasons,
                "model_coverage": {
                    metric: dict(Counter(row.get("prediction_status", {}).get(metric, "missing") for row in rows))
                    for metric in weights
                },
            }
        ordered = score(rows, weights)
        order_screening_candidates(ordered, prediction, structure, step.get("literature_site_screen"))
        ranked[step["id"]] = ordered
        top = ordered[:limit]
        for index, row in enumerate(top, 1):
            row["rank"] = index
        public_step = {key: value for key, value in step.items() if key != "seed_records"}
        if mining_expected:
            public_step["seed_mining"] = {
                "seeds": [{k: row[k] for k in ("accession", "name")} for row in seeds],
                "precluster_hits": hit_count, "identity_min": 0.35, "coverage_min": 0.75,
                "retrieval_filter_audit": mining_audit,
                "method": "全局序列比对（匹配 +2，错配 −1，空位 −2）",
            }
        if structure:
            public_step["structure_search"] = structure
        if prediction is not None:
            public_step["performance_prediction"] = prediction
        step_results.append({
            **public_step, "parsed": parse(step["equation"]),
            "ec_rhea_snapshot": mapped_ec(step),
            "query_rows": coverage, "unique_clusters": len(rows),
            "evidence_counts": dict(Counter(row["evidence"] for row in top)), "candidates": top,
        })
        if step_checkpoint is not None and step.get("cascade_seed_retrieval", {}).get("status", "complete") == "complete":
            step_checkpoint.save("ranked", [step_results[-1], ordered, used, step["id"] in raw_pools, step],
                                 identity=screening_mode)
    return {
        "case": key, "title": case["title"], "input": reaction,
        "target_reaction": case["target"] if reaction in CASES else reaction, "route_source": route_source,
        "doi": case["doi"], "limit": limit, "similarity_threshold": threshold,
        "species_filter": species, "weights": weights, "measurement_assay": assay, "steps": step_results,
        "expression_host": (model_info.get("solubility", {}).get("expression_host") or expression_host),
        "requested_expression_host": expression_host,
        "selection_priority": "predicted_performance" if exploratory_models else "structure",
        "applied_exploratory_models": model_info,
        "literature_observations": case["observations"],
        "literature_activity": read_json(BENCHMARKS / "ctp_table_1.json", []) if key == "ctp" else [],
        "compatibility": cascade(case, steps) if route_source == "curated_route" else None,
        "candidate_pool": ranked, "raw_candidate_pool": raw_pools,
        "benchmark": benchmark(key, steps, ranked, limit),
    }


def save_combinations(result, out):
    ranking = result.get("combination_ranking", {})
    groups = ranking.get("groups", ())
    if len(groups) != 2:
        return
    from .review import METRICS, explain_combination, explain_metric_points, group_score_ranges, ranked_combinations

    pools = [group["members"] for group in groups]
    proteins = [{row["accession"]: row for row in result["candidate_pool"][group["step"]]} for group in groups]
    ranges = group_score_ranges(ranking, proteins)
    with (out / "combinations.csv").open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(("rank", "protein_1", "protein_2", "score", "coverage", *METRICS, "组合理由", "成员得分依据"))
        for rank, row in enumerate(ranked_combinations(pools), 1):
            members = [pool[accession] for pool, accession in zip(proteins, row["accessions"], strict=True)]
            reason = explain_combination(ranking, row, members, result.get("compatibility"), ranges=ranges)
            detail = [*reason["connections"], reason["evidence"], *reason["limits"],
                      f"每项贡献按计分值 × 权重 × 100 ÷ {len(members)} 计算。"]
            for member in reason["members"]:
                detail.append(f"{member['accession']}（{member['group']}）贡献 {member['points']:.3f} 分。")
                detail.extend(explain_metric_points(metric) for metric in member["metrics"].values())
            writer.writerow((rank, *row["accessions"], row["score"], row["coverage"],
                             *(row["scores"][metric] for metric in METRICS), reason["summary"], "\n".join(detail)))


def save(result, out):
    out.mkdir(parents=True, exist_ok=True)
    write_json(out / "result.json", result)
    save_combinations(result, out)
    fields = ("step", "rank", "accession", "name", "organism", "evidence", "reason", "ec",
              "length", "interpro", "pfam", "ncbi", "ncbi_exact_sequence", "pdb", "alphafold", "pubmed",
              "performance_score", "source")
    alignment_fields = ("seed_accession", "identity", "seed_coverage", "candidate_coverage")
    structure_fields = ("tm_score", "tm_reference", "tm_candidate", "rmsd_A", "aligned_residues")
    with (out / "candidates.csv").open("w", encoding="utf-8-sig", newline="") as table, (
        out / "candidates.fasta"
    ).open("w", encoding="utf-8") as fasta, sqlite3.connect(out / "evidence.sqlite") as database:
        writer = csv.DictWriter(table, (*fields, *alignment_fields, "literature_source", "structure_status",
                                     *structure_fields, "structure_reference_coverage", "structure_candidate_coverage",
                                     "reference_structure", "candidate_structure", "structure_file", "modeling_status"))
        writer.writeheader()
        database.execute("CREATE TABLE IF NOT EXISTS candidates (step TEXT, accession TEXT, data TEXT, PRIMARY KEY (step, accession))")
        database.execute("DELETE FROM candidates")
        for step in result["steps"]:
            for row in step["candidates"]:
                values = {name: ";".join(row[name]) if isinstance(row[name], list) else row[name] for name in fields[1:]}
                alignment = row.get("seed_alignment", {})
                structure = row.get("structure_alignment", {})
                coordinate = row.get("coordinate_source") or structure.get("candidate_structure", {})
                writer.writerow({
                    "step": step["id"], **values,
                    **{name: alignment.get(name) for name in alignment_fields},
                    "literature_source": row.get("literature_source"),
                    "structure_status": row.get("structure_status"),
                    **{name: structure.get(name) for name in structure_fields},
                    "structure_reference_coverage": structure.get("reference_coverage"),
                    "structure_candidate_coverage": structure.get("candidate_coverage"),
                    "reference_structure": structure.get("reference_structure", {}).get("id"),
                    "candidate_structure": coordinate.get("id"),
                    "structure_file": coordinate.get("file"),
                    "modeling_status": row.get("modeling_status"),
                })
                fasta.write(f">{step['id']}|{row['accession']}|{row['evidence']}\n")
                fasta.write("\n".join(wrap(row["sequence"], 70)) + "\n")
                database.execute("INSERT INTO candidates VALUES (?, ?, ?)", (
                    step["id"], row["accession"], json.dumps(row, ensure_ascii=False),
                ))
