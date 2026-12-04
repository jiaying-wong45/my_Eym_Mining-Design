"""Build traceable experimental and annotation records before allocating candidate pools."""

import hashlib
import json
import math
import re
from collections import Counter, defaultdict
from decimal import Decimal, InvalidOperation

from ..pipeline import measurement_sequence_ok
from .chemistry import canonical_side, check_direction, passes_phase_one, text_side
from .inputs import local_uniprot

METHOD = "compatibility-stage2-v1"
EC = re.compile(r"[1-7]\.\d+\.\d+\.\d+")
RHEA = re.compile(r"RHEA:(\d+)")


def identifier(*values):
    return hashlib.sha256(json.dumps(values, ensure_ascii=True, separators=(",", ":")).encode()).hexdigest()


def sequence_id(sequence):
    return hashlib.sha256(sequence.encode("ascii")).hexdigest()


def finite_number(value):
    try:
        value = Decimal(value.strip())
        return value if value.is_finite() else None
    except (AttributeError, InvalidOperation):
        return None


def numeric_text(value):
    return str(value.normalize()) if value is not None else ""


def add_protein(proteins, sequence):
    key = sequence_id(sequence)
    return key, proteins.setdefault(key, {"sequence": sequence, "accessions": set(), "sources": set(), "clusters": set(),
                                           "ec": set(), "reviewed_accessions": set(), "exact_accessions": set(),
                                           "pfam": set(), "interpro": set(), "families": set(), "domains": set(),
                                           "active_positions": set(), "annotation_sources": set(), "virus": False})


def intervals(value, label):
    regex = rf"\b{label}\s+(\d+)(?:\.\.(\d+))?([^;]*(?:;\s*/[^;]+)*)"
    for match in re.finditer(regex, value):
        note = re.search(r'/note="([^"]+)"', match[3])
        yield int(match[1]), int(match[2] or match[1]), note[1] if note else ""


def family_matches(protein, accession, family_lookup):
    if accession not in family_lookup:
        return "accession_not_returned"
    source, row = family_lookup[accession]
    if row["Sequence"] != protein["sequence"]:
        return "accession_sequence_conflict"
    protein["virus"] |= bool(re.search(r"\bViruses\b", row["Taxonomic lineage"]))
    protein["exact_accessions"].add(accession)
    protein["pfam"].update(re.findall(r"PF\d+", row["Pfam"]))
    protein["interpro"].update(re.findall(r"IPR\d+", row["InterPro"]))
    if row["Sequence similarities"]:
        protein["families"].add(row["Sequence similarities"])
    protein["domains"].update(intervals(row["Domain [FT]"], "DOMAIN"))
    protein["active_positions"].update(start for start, end, _ in intervals(row["Active site"], "ACT_SITE") if start == end)
    protein["annotation_sources"].add(source)
    return "exact_sequence"


def uniprot_pool(proteins, to_master):
    """Freeze the search universe from the project's pre-existing UniProt snapshots."""
    annotations = {}
    for source, entry in local_uniprot():
        sequence = entry.get("sequence", {}).get("value", "")
        reviewed = "Swiss-Prot" in entry.get("entryType", "")
        if "Viruses" in entry.get("organism", {}).get("lineage", ()) or not measurement_sequence_ok(sequence, max_length=3000):
            continue
        sid, protein = add_protein(proteins, sequence)
        accession = entry["primaryAccession"]
        protein["accessions"].add(accession)
        protein["exact_accessions"].add(accession)
        protein["sources"].add(source)
        protein["annotation_sources"].add(source)
        if reviewed:
            protein["reviewed_accessions"].add(accession)
        for ref in entry.get("uniProtKBCrossReferences", ()):
            database, reference = ref["database"], ref["id"]
            if database in {"Pfam", "InterPro"}:
                protein[database.lower()].add(reference)
                for item in ref.get("properties", ()):
                    if item["key"] == "EntryName" and item.get("value"):
                        protein["families"].add(item["value"])
        for feature in entry.get("features", ()):
            loc = feature.get("location", {})
            start, end = (loc.get(end, {}).get("value") for end in ("start", "end"))
            if not (isinstance(start, int) and isinstance(end, int)):
                continue
            if feature.get("type") == "Domain":
                protein["domains"].add((start, end, feature.get("description", "")))
            if feature.get("type") == "Active site" and start == end:
                protein["active_positions"].add(start)
        for item in entry.get("comments", ()):
            if item.get("commentType") == "SIMILARITY":
                protein["families"].update(x["value"] for x in item.get("texts", ()) if x.get("value"))
            if item.get("commentType") != "CATALYTIC ACTIVITY":
                continue
            reaction = item.get("reaction", {})
            protein["ec"].update(EC.findall(reaction.get("ecNumber", "")))
            evidence = {(x.get("evidenceCode", ""), x.get("source", ""), str(x.get("id", "")))
                        for x in reaction.get("evidences", ())}
            for ref in reaction.get("reactionCrossReferences", ()):
                if ref.get("database") != "Rhea" or not (match := RHEA.fullmatch(ref["id"])):
                    continue
                rid = int(match[1])
                row = annotations.setdefault((sid, rid), {"sequence_id": sid, "rhea_id": rid,
                    "rhea_master_id": to_master.get(rid, ""), "evidence": set(), "sources": set(),
                    "accessions": set(), "reviewed": False, "reaction_equations": set()})
                row["evidence"].update(evidence)
                row["sources"].add(source)
                row["accessions"].add(accession)
                row["reviewed"] |= reviewed
                if reaction.get("name"):
                    row["reaction_equations"].add(reaction["name"])
    return annotations


def annotation_rows(annotations):
    for _, row in sorted(annotations.items()):
        pmids = {record for code, source, record in row["evidence"]
                 if code == "ECO:0000269" and source == "PubMed" and record}
        basis = ("experimental_citation" if pmids else
                 "functional_annotation" if row["reviewed"] or row["evidence"] else "unverified")
        yield {**row, "label": "A", "basis": basis, "pmids": pmids,
               "primary_article_verified": False, "license_source_id": "uniprot"}


def measured_pairs(input_rows, proteins, family_lookup, rhea_index, chebi_structures, *, author_chain_verified):
    pairs = {}
    measurements, rejected = [], []
    positive_blocks, substrate_blocks, ec_associations = defaultdict(set), defaultdict(set), defaultdict(set)
    reaction_table = {}
    phase_one = 0
    seen_payloads = {}
    p_condition_counts, p_measurement_counts = defaultdict(set), Counter()
    for row_number, row in enumerate(input_rows, 2):
        record_id = f"catpred-kcat:{row_number}"
        originals = {"record_id": record_id, "source_row": row_number, "source_sequence_tag": row["sequence_source"],
                     "raw_reactants": row["reactant_smiles"], "raw_products": row["product_smiles"],
                     "raw_reaction": row["reaction_smiles"], "source_uniprot": row["uniprot"],
                     "source_group": row["group"], "source_dataset": "catpred_kcat"}
        sequence = row["sequence"].strip().upper()
        raw_left, raw_right = (text_side(originals[name]) for name in ("raw_reactants", "raw_products"))
        value, log = (finite_number(row[name]) for name in ("value", "log10_value"))
        sequence_ok = measurement_sequence_ok(sequence, max_length=3000)
        is_positive = value is not None and value > 0 and log is not None
        left = canonical_side(originals["raw_reactants"])
        right = canonical_side(originals["raw_products"])
        ids = (left[0], right[0]) if left and right else None
        if sequence_ok and is_positive:
            sid = sequence_id(sequence)
            if ids and ids[0] != ids[1]:
                rid, reverse = identifier(*ids), identifier(*reversed(ids))
                positive_blocks[rid].add(sid)
                positive_blocks[reverse].add(sid)
            elif left:
                substrate_blocks[left[0]].add(sid)
            ec_associations[sid].update(EC.findall(row["ec"]))
        if not sequence_ok or not is_positive or not raw_left or not raw_right:
            reason = "invalid_sequence" if not sequence_ok else "invalid_kcat" if not is_positive else "missing_side"
        elif raw_left == raw_right or not all(passes_phase_one(part) for part in raw_left + raw_right):
            reason = "outside_phase_one_chemical_filter"
        else:
            phase_one += 1
            reason = "rdkit_rejected" if not ids else "same_canonical_sides" if ids[0] == ids[1] else ""
        if reason:
            rejected.append({**originals, "reason": reason})
            continue
        sid, protein = add_protein(proteins, sequence)
        protein["sources"].add("kcat.csv")
        accession = row["uniprot"].strip().upper()
        protein["accessions"].add(accession)
        protein["clusters"].add(row["sequence_40cluster"])
        accession_check = family_matches(protein, accession, family_lookup)
        rid = identifier(*ids)
        pair_id = identifier(sid, rid)
        forward, backward = rhea_index.get(ids, set()), rhea_index.get(tuple(reversed(ids)), set())
        chebi_by_component = {part: sorted(chebi_structures.get(part, ())) for part in (*ids[0], *ids[1])}
        independently_resolved = all(chebi_by_component.values())
        direction = check_direction(originals["raw_reaction"], *ids)
        rxn = reaction_table.setdefault(rid, {"reaction_id": rid, "left": ids[0], "right": ids[1],
                        "rhea_same_layout": forward, "rhea_reverse_layout": backward, "ec": set(),
                        "stereo_specified": left[1] + right[1], "stereo_unspecified": left[2] + right[2],
                        "chebi_by_component": chebi_by_component, "licensed_brenda_reaction": False})
        rxn["ec"].update(EC.findall(row["ec"]))
        source_version = row["sequence_source"]
        if not author_chain_verified or source_version not in {"brenda", "sabio"}:
            origin = "catpred_unresolved"
        else:
            origin = "catpred_" + source_version
        reasons = []
        if origin != "catpred_brenda":
            reasons.append("restricted_sabio_rk" if origin == "catpred_sabio" else "unresolved_upstream_or_construct")
        if accession_check != "exact_sequence":
            reasons.append(accession_check)
        if direction != "consistent_with_source":
            reasons.append(direction)
        if not independently_resolved:
            reasons.append("independent_chemical_source_unconfirmed")
        if not math.isclose(math.log10(value), float(log), abs_tol=1e-5):
            reasons.append("label_inconsistent")
        if value <= Decimal("0.000001"):
            reasons.append("author_lower_bound_censoring")
        if not reasons:
            rxn["licensed_brenda_reaction"] = True
        temperature, ph = [finite_number(row[name]) for name in ("temperature", "ph")]
        temp, ph = numeric_text(temperature), numeric_text(ph)
        condition = identifier(pair_id, temp, ph)
        payload = identifier(*(row[key] for key in row))
        duplicate = seen_payloads.get(payload, "")
        seen_payloads.setdefault(payload, record_id)
        measurement = {**originals, "pair_id": pair_id, "reaction_id": rid, "sequence_id": sid, "label": "P",
                    "canonical_reactants": ".".join(ids[0]), "canonical_products": ".".join(ids[1]),
                    "source_layout_check": direction, "source_identity_check": accession_check,
                    "record_kcat_s_inv": row["value"], "source_log10_kcat": row["log10_value"],
                    "chemistry_source_id": "rhea_chebi" if forward or backward else
                        "chebi" if independently_resolved else "catpred_chemistry_unverified",
                    "temperature_C": temp, "pH": ph, "source_temperature": row["temperature"], "source_pH": row["ph"],
                    "condition_group_id": condition, "condition_completeness": "both_reported" if temp and ph else "incomplete",
                    "paper_or_original_assay": "", "parallel_measurement_group_id": identifier(condition, numeric_text(value)),
                    "exact_duplicate_of": duplicate, "license_source_id": origin,
                    "license_state": "cleared_with_attribution" if not reasons else "quarantined",
                    "train_permission": "allowed_with_attribution" if not reasons else "held",
                    "model_release_permission": "attribution_required" if not reasons else "held",
                    "redistribution_permission": "allowed_with_attribution" if not reasons else "held",
                    "review_reasons": reasons}
        measurements.append(measurement)
        pairs.setdefault(pair_id, {"pair_id": pair_id, "reaction_id": rid, "sequence_id": sid, "label": "P"})
        p_condition_counts[pair_id].add(condition)
        p_measurement_counts[pair_id] += 1
    return {"pairs": pairs, "measurements": measurements, "rejected": rejected, "phase_one": phase_one,
            "reactions": reaction_table, "positive_blocks": positive_blocks, "substrate_blocks": substrate_blocks,
            "ec_associations": ec_associations, "condition_counts": p_condition_counts,
            "measurement_counts": p_measurement_counts}
