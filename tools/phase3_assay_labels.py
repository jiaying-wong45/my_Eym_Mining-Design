"""Normalize archived assay observations while preserving source-specific endpoints."""

import argparse
from collections import Counter, defaultdict
import csv
from hashlib import sha256
from io import BytesIO, StringIO
import json
from pathlib import Path
import re
from zipfile import ZipFile

from enzyme_miner.sources import ROOT, write_json
from tools.final_resource_esterase import COMMERCIAL_CONTROLS, activity_unit
from tools.phase3_ablation import write_csv


ROOT_OUT = ROOT / "results/phase3_ablation_final"
AA = re.compile(r"[ACDEFGHIKLMNPQRSTVWYBXZJUO]+")
STATUSES = ("detected", "not_detected", "unmeasured", "proposed", "ambiguous", "invalid")


def named(bundle, suffix):
    matches = [name for name in bundle.namelist() if name.endswith(suffix) and not name.split("/")[-1].startswith("._")]
    if len(matches) != 1:
        raise ValueError(f"Expected one archive member for {suffix}; found {len(matches)}")
    return matches[0]


def delimited(bundle, name, sep=","):
    content = bundle.read(name).decode("utf-8-sig", errors="strict")
    return csv.DictReader((line for line in StringIO(content) if not line.startswith("#")), delimiter=sep)


def xlsx(bundle, name, *, comments=False):
    from openpyxl import load_workbook

    return load_workbook(BytesIO(bundle.read(name)), read_only=not comments, data_only=True)


def fasta(text):
    values = {}
    for chunk in text.split(">"):
        if chunk.strip():
            fields = chunk.splitlines()
            values[fields[0].split()[0]] = "".join(fields[1:])
    return values


def sequence_record(seq):
    sequence = re.sub(r"\s+", "", str(seq or "")).removesuffix("*").upper()
    return (sequence, sha256(sequence.encode("ascii")).hexdigest()) if AA.fullmatch(sequence) else (None, None)


def number(raw):
    try:
        candidate = float(raw)
    except (TypeError, ValueError):
        return None
    return candidate if float("-inf") < candidate < float("inf") else None


def binary(raw):
    return {0.0: "not_detected", 1.0: "detected"}.get(number(raw), "unmeasured" if raw in (None, "") else "ambiguous")


def threshold(raw, limit):
    if raw in (None, ""):
        return "unmeasured"
    parsed = number(raw)
    return ("detected" if parsed > limit else "not_detected") if parsed is not None else "ambiguous"


def row(dataset, source, index, assay, enzyme, sequence, substrate, substrate_smiles, value, label, rule, **details):
    sequence, seq_hash = sequence_record(sequence)
    return {"dataset_id": dataset, "experiment_id": f"{dataset}:{assay}:{index}", "enzyme_id": enzyme,
            "sequence": sequence, "sequence_sha256": seq_hash, "substrate_id": substrate,
            "substrate_smiles": substrate_smiles, "measurement": value, "raw_label": label,
            "label_rule": rule, "status": details.pop("status", "ambiguous"), "assay_id": assay,
            "source_file": source, "source_record": index, **details}


def gao(bundle, _):
    source = named(bundle, "gao2014_screening.json")
    panel = json.loads(bundle.read(source))
    roster = {}
    for identity in panel["proteins"]:
        snapshot = named(bundle, Path(identity["snapshot"]).name)
        content = bundle.read(snapshot)
        if sha256(content).hexdigest() != identity["sha256"]:
            raise ValueError("Gao UniProt snapshot checksum differs")
        source_row, = json.loads(content)["results"]
        if source_row["primaryAccession"] != identity["accession"]:
            raise ValueError("Gao snapshot accession differs")
        roster[identity["accession"]] = identity, source_row["sequence"]["value"]
    for query in panel["queries"]:
        for enzyme, state in query["observations"].items():
            identity, sequence = roster[enzyme]
            yield row("A00", source, f"{query['id']}/{enzyme}", query["id"], enzyme, sequence,
                query["substrate_id"], None, None, state, "author observed hydrolysis; detection limit unreported",
                status=state, accession=enzyme, family=identity["family"], reaction_smiles=query["reaction_smiles"],
                rhea="30680" if query["id"] == "cellobiose_hydrolysis" else None, ph=query.get("ph"),
                temperature_c=query.get("temperature_c"), literature="10.1128/JB.02194-14", historical_subset=True,
                historical_query=query["id"])


def esterase(bundle, _):
    import xlrd

    source = named(bundle, "cb7b00996_si_002.xls")
    book = xlrd.open_workbook(file_contents=bundle.read(source))
    seq_sheet = book.sheet_by_name("Supplementary Table S1")
    roster = {item["ID enzyme"]: item for values in (seq_sheet.row_values(i) for i in range(1, seq_sheet.nrows))
              if (item := dict(zip(seq_sheet.row_values(0), values, strict=True)))["ID enzyme"]}
    panel = json.loads(bundle.read(named(bundle, "esterase2018_screening.local.json")))
    previous = {(query["source_row"], enzyme): query for query in panel["queries"] for enzyme in query["observations"]}
    measure = book.sheet_by_name("Supplementary Table S3")
    header = measure.row_values(0)
    columns = [(i, value) for i, value in enumerate(header) if value in roster]
    for i in range(1, measure.nrows):
        values = measure.row_values(i)
        if not values[0]:
            continue
        values_by_name = dict(zip(header, values, strict=True))
        for col, enzyme in columns:
            label, identity = values[col], roster[enzyme]
            query = previous.get((i+1, enzyme), {})
            label_status = threshold(label, 0) if number(label) is None or number(label) >= 0 else "ambiguous"
            commercial = enzyme in COMMERCIAL_CONTROLS
            yield row("A01", source, f"S3/{i+1}/{col+1}", str(values[0]), enzyme, identity.get("AMINO ACID SEQUENCE"),
                str(values[0]), values_by_name.get("Smiles code"), number(label), label, "positive=detected; zero=not_detected; blank=unmeasured",
                status=label_status, units=activity_unit(enzyme), accession=identity.get("Accesion number"),
                family=identity.get("Family"), species=identity.get("Genera or order or family"),
                reaction_smiles=query.get("reaction_smiles") or ("CCOC(C)=O.O>>CC(=O)O.CCO" if values[0] == "Ethyl acetate" and values_by_name.get("Smiles code", "").strip() == "CCOC(=O)C" else None),
                rhea="58149" if values[0] == "Ethyl acetate" else None,
                ph=values_by_name.get("Reaction pH"), temperature_c=number(str(values_by_name.get("Reaction T (ºC)", "")).removesuffix("ºC")),
                literature="10.1021/acschembio.7b00996", historical_subset=bool(query),
                historical_query=query.get("id"),
                enzyme_form="commercial preparation" if commercial else "whole-cell preparation",
                method="pH-indicator assay", concentration_mm=values_by_name.get("concentration [mM]"))
    book.release_resources()


def phosphatase(bundle, _):
    source = named(bundle, "pnas.1423570112.sd02.xlsx")
    sequences = {line["Entry"]: line["Sequence"] for line in delimited(bundle, named(bundle, "phosphatase_sequence_file.txt"), "\t")}
    roster = xlsx(bundle, named(bundle, "pnas.1423570112.sd01.xlsx"))
    values = roster["Supplemental 2"].values
    head = next(values)
    identities = {str(d[0]).strip(): dict(zip(head, d, strict=True)) for d in values if d[0]}
    roster.close()
    grid = xlsx(bundle, source, comments=True)
    lookup = dict((str(k).strip(), str(v).strip()) for k, v in list(grid["EFI-UniProt lookup "].values)[1:] if k)
    prototype = next(grid[sheet] for sheet in grid.sheetnames if sheet.strip() in lookup)
    # Assay cells are identified by the workbook annotations, with control and formula cells kept outside this roster.
    locations = {cell.coordinate: cell.comment.content.strip() for values in prototype.iter_rows() for cell in values
                 if cell.comment and isinstance(cell.value, (float, int)) and cell.comment.content.strip().casefold() != "blank"}
    panel = json.loads(bundle.read(named(bundle, "huang2015_screening.local.json")))
    previous = {query["source_cell"]: query for query in panel["queries"]}
    for name in grid.sheetnames:
        efi = name.strip()
        if efi not in lookup:
            continue
        enzyme = lookup[efi]
        family = identities.get(efi, {}).get("SFLD Subgroup")
        for coordinate, substrate in locations.items():
            cell = grid[name][coordinate]
            if not cell.comment or cell.comment.content.strip() != substrate:
                continue
            label = cell.value
            query = previous.get(coordinate, {})
            yield row("A02", source, f"{efi}/{coordinate}", coordinate, enzyme, sequences.get(enzyme),
               substrate, None, number(label), label, "absorbance >0.2; stated cutoff uncertainty 0.03; blank=unmeasured",
               status=threshold(label, .2), accession=enzyme, family=f"HADSF/{family}" if family else None,
               reaction_smiles=query.get("reaction_smiles"), rhea=query.get("rhea"),
               ph=query.get("ph"), reported_temperature="room temperature", literature="10.1073/pnas.1423570112",
               historical_subset=bool(query and enzyme in query["observations"]), units="relative absorbance at 650 nm",
               cutoff_uncertainty=.03, detection_threshold=.2, historical_query=query.get("id"))
    grid.close()


GOLDMAN = {"A03": ("aminotransferase", "LogSpActivity"), "A04": ("nitrilase", "Conversion"),
           "A05": ("halogenase_NaBr", "Conversion_NaBr"), "A06": ("halogenase_NaCl", "Conversion_NaCl"),
           "A07": ("olea", "Activity"), "A08": ("duf", "Activity")}


def goldman(bundle, dataset):
    stem, name = GOLDMAN[dataset]
    source = named(bundle, f"/{stem}_binary.csv")
    raw_files = [path for path in bundle.namelist() if path.endswith(f"/{stem}.csv")]
    values = {}
    if raw_files:
        values = {(r["SEQ"], r["SUBSTRATES"]): next(v for k,v in r.items() if k not in {"", "SEQ", "SUBSTRATES"})
                  for r in delimited(bundle, raw_files[0])}
    accessions = {}
    if dataset == "A03":
        accessions = {r["Sequence"]: r for r in delimited(bundle, named(bundle, "aminotransferase_sequence_file.txt"), "\t")}
    for i, record in enumerate(delimited(bundle, source), 2):
        sequence, substrate = record["SEQ"], record["SUBSTRATES"]
        identity = accessions.get(sequence, {})
        label = record[name]
        value = values.get((sequence, substrate))
        # Archive binaries are author-derived outcomes; negative rows remain conditional on the author process.
        state = binary(label)
        if dataset in {"A05", "A06"} and (number(value) is None or state == "not_detected"):
            state = "ambiguous" if state != "unmeasured" else state
        yield row(dataset, source, i, stem, identity.get("Entry"), sequence, substrate, substrate, number(value), label,
                  "author binary encoding; condition and provenance retained", status=state,
                  quantitative_source=raw_files[0] if raw_files else None,
                  units={"A03": "LogSpActivity", "A05": "Conversion_NaBr", "A06": "Conversion_NaCl", "A07": "log_slope"}.get(dataset),
                  accession=identity.get("Entry"), species=identity.get("Organism"), ec=identity.get("EC number"),
                  shared_source_group="Lewis_halogenase" if dataset in {"A05", "A06"} else None,
                  label_validation="raw_presence_review_needed" if dataset in {"A05", "A06"} else "author_processed")


def glyco(bundle, dataset):
    is_acceptor = dataset == "A10"
    source = named(bundle, "gt_acceptor_data.xlsx" if is_acceptor else "gt_donor_data.xlsx")
    book = xlsx(bundle, source, comments=True)
    sheet = book["Sheet1" if is_acceptor else "fixed"]
    seqs = fasta(bundle.read(named(bundle, "GT_raw/sequence_file.txt")).decode("utf-8-sig"))
    data = sheet.values
    head = next(data)
    donor_blanks = set()
    if not is_acceptor:
        baseline = list(book["Sheet1"].values)
        # The first row is a title/blank; the later columns have no reliable enzyme IDs in this sheet.
        # Only a verifiable label-to-label join can turn a zero into a confirmed blank.
        for cells in baseline[:4]:
            if len(set(seqs).intersection(cell for cell in cells if isinstance(cell, str))) > 5:
                original_head = cells
                for original in baseline[baseline.index(cells)+1:]:
                    donor_blanks.update((original[0], original_head[k]) for k in range(1, len(original_head))
                                        if original_head[k] in seqs and original[k] is None)
                break
    offset = 3 if is_acceptor else 2
    for i, values in enumerate(data, 2):
        substrate, structure = values[offset-2:offset]
        if not substrate or not structure:
            continue
        for col in range(offset, len(head)):
            enzyme = head[col]
            if not enzyme or enzyme not in seqs:
                continue
            raw = values[col]
            grade = number(raw)
            state = ("unmeasured" if raw in (None, "") or (grade == 0 and (substrate, enzyme) in donor_blanks)
                     else "detected" if grade in {2,3} else "ambiguous")
            yield row(dataset, source, f"{sheet.title}/{i}/{col+1}", "acceptor" if is_acceptor else "donor", enzyme,
                seqs[enzyme], substrate, structure, grade, raw,
                "raw blank=unmeasured; grades 2–3 are author medium/high positives; zero may encode unmeasured; grade 1 is retained",
                status=state, shared_source_group="Goldman_GT_raw", units="author ordinal grade", raw_fill=sheet.cell(i, col+1).fill.patternType)
    book.close()


def halos(bundle, _):
    source = named(bundle, "experiment/experiment_label.csv")
    enzymes = {item["uniprots"]: item["sequences"] for item in delimited(bundle, named(bundle, "experiment/enzymes.csv"))}
    for i, item in enumerate(delimited(bundle, source), 2):
        enzyme, label = item["enzyme"], item["label"]
        yield row("A11", source, i, "author_experiment", enzyme, enzymes.get(enzyme), item["substrate"], None, None, label,
                  "author experiment label", status=binary(label), accession=enzyme, structure_mapping="unverified")


def catnip(bundle, _):
    source = named(bundle, "author_processed/reaction_table.csv")
    roster = xlsx(bundle, named(bundle, "SI_EnzymeTable_10012024.xlsx"))
    values = roster["Enzyme Table"].values
    head = next(values)
    enzymes = {str(item[0]): dict(zip(head, item, strict=True)) for item in values if item[0] is not None}
    roster.close()
    substrate_book = xlsx(bundle, named(bundle, "SI_SubstrateTable_10242024.xlsx"))
    substrates = {str(r[0]): r[2] for r in list(substrate_book["Summary"].values)[1:] if r[0] is not None}
    substrate_book.close()
    for i, rec in enumerate(delimited(bundle, source), 2):
        observed = rec["Observed"].strip().casefold()
        proposed = rec["Proposed?"].strip().casefold()
        state = "detected" if observed in {"x", "yes", "1", "true"} else "proposed" if proposed in {"x", "yes", "1", "true"} else "ambiguous"
        protein = enzymes.get(rec["Enzyme = 163"], {})
        yield row("A12", source, i, "recorded_reaction", rec["Enzyme = 163"], None, rec["Substrate = 119"], substrates.get(rec["Substrate = 119"]), None,
            f"Observed={rec['Observed']}; Proposed={rec['Proposed?']}", "observed and proposed flags preserved",
            status=state, author_structure_train=rec["CS_Training"], author_structure_test=rec["CS_Test"],
            author_model_train=rec["Model_Training"], author_model_test=rec["Model_Test"], literature_source=rec["Source"],
            accession=protein.get("Accession ID"), species=protein.get("Organism"))


def ired(bundle, _):
    enzymes = {rec["enzyme"]: rec["sequence"] for rec in delimited(bundle, named(bundle, "IRED_sequences_cavities.csv"), ";")}
    for assay in ("ov-screen", "div-screen_amine", "div-screen_carbonyl"):
        source = named(bundle, f"{assay}.csv")
        for i, rec in enumerate(delimited(bundle, source, ";"), 2):
            enzyme = rec["enzyme"]
            raw = rec.get("hit")
            value = next((rec[k] for k in ("act-mean", "activity", "S-N") if k in rec), None)
            yield row("A13", source, i, assay, enzyme, enzymes.get(enzyme), f"{rec['carbonyl_ID']}+{rec['amine_ID']}",
                      None, number(value), raw, "author hit flag where present; quantitative signal retained",
                      status={"yes": "detected", "no": "not_detected"}.get(str(raw).casefold(),
                             "ambiguous" if value not in (None, "") else "unmeasured"),
                      panel=rec.get("panel"), z_score=number(rec.get("z-score")), literature="10.17632/jn4sfsrz8x.2")


def openadmet(bundle, _):
    source = named(bundle, "/reactivity.tsv")
    for i, record in enumerate(delimited(bundle, source, "\t"), 2):
        value = record["pct_remaining"]
        yield row("A15", source, i, "substrate_depletion", record["enzyme"], None, record["ocnt_batch"], None,
            number(value), None, "percent remaining; no binary activity rule applied",
            status="ambiguous" if number(value) is not None else "unmeasured", units="percent remaining")


def cypstrate(bundle, _):
    import xlrd

    for part in (1, 2):
        source = named(bundle, f"Supplementary Material-{part}.xls")
        workbook = xlrd.open_workbook(file_contents=bundle.read(source))
        for sheet in workbook.sheets():
            enzyme, split = sheet.name.rsplit(" ", 1)
            for idx in range(1, sheet.nrows):
                substrate, smiles, label = sheet.row_values(idx)
                if not substrate and not smiles:
                    continue
                yield row("A14", source, f"{sheet.name}/{idx+1}", sheet.name, enzyme, None, substrate, smiles,
                    None, label, "author substrate class; primary activity conditions and full sequence unresolved",
                    status="ambiguous", author_split=split, literature="10.3390/molecules26154678")
        workbook.release_resources()


def ppest(bundle, _):
    seqs = {item["accession"]: item["sequence"] for item in delimited(bundle, named(bundle, "PpEST_sequences.csv"))}
    source = named(bundle, "PpEST_replicates.csv")
    for i, rec in enumerate(delimited(bundle, source), 2):
        enzyme, assay, raw = rec["accession"], rec["assay"], rec["max V"]
        yield row("B01", source, i, assay, enzyme, seqs.get(enzyme), assay, None, number(raw), raw,
            "raw velocity replicate; activity and thermal-treatment endpoints retained separately",
            accession=enzyme, status="ambiguous" if number(raw) is not None else "unmeasured", units="native MaxV",
            plate=rec["plate id"], well=rec["well"], quality_r_squared=number(rec["r-squared"]))


def organi(bundle, _):
    source = named(bundle, "OrganiZymeDB/measurements.csv")
    for rec in delimited(bundle, source):
        if not rec["property"].startswith("Activity -") or not rec["substrate_smiles"] or not rec["product_smiles"]:
            continue
        value = number(rec["measured_value"])
        yield row("B03", source, rec["measurement_id"], rec["property"], rec["database_id"], rec["sequence"], rec["substrates"],
            rec["substrate_smiles"], value, rec["measured_value"], "original quantitative endpoint; no shared binary threshold",
            status="ambiguous" if value is not None else "unmeasured", product_smiles=rec["product_smiles"], accession=rec["database_id"],
            species=rec["enzyme_species"], ec=rec["ec_number"], ph=rec["ph"], temperature_c=rec["temperature"], units=rec["units"],
            literature=rec["doi"], mutation=rec["mutation"], method=rec["procedure"])


def engineered(bundle, _):
    source = named(bundle, "B04_EnzEngDB/Data.zip")
    with ZipFile(BytesIO(bundle.read(source))) as experiments:
        for name in experiments.namelist():
            if not name.startswith("Data/experiments/") or not name.endswith(".csv"):
                continue
            for idx, rec in enumerate(delimited(experiments, name), 2):
                reaction = rec.get("reaction_smiles")
                fields = [(key, rec[key]) for key in rec if key and key.casefold().startswith("activity_for_reaction")]
                for key, raw in fields:
                    if number(raw) is None or not reaction or ">>" not in reaction:
                        continue
                    mutation = rec.get("amino_acid_substitutions")
                    yield row("B04", source+"!/"+name, idx, Path(name).stem, rec.get("id"), rec.get("aa_sequence"),
                        None, rec.get("smiles_string"), number(raw), raw, "explicit quantitative reaction activity; record-specific binary rule unavailable",
                        status="ambiguous", reaction_smiles=reaction, units=key, mutation=mutation,
                        enzyme_form=rec.get("enzyme_form"), variant_type="substitution_recorded" if mutation and mutation.lower() not in {"wt", "wild type", "wild-type"} else "wt_claim_or_unreported")


PARSERS = {"A00": gao, "A01": esterase, "A02": phosphatase, **dict.fromkeys(GOLDMAN, goldman),
           "A09": glyco, "A10": glyco, "A11": halos, "A12": catnip, "A13": ired, "A14": cypstrate, "A15": openadmet,
           "B01": ppest, "B03": organi, "B04": engineered}
UNAVAILABLE = {"B02": "same original experiments as A05/A06; preserve native workbook evidence separately from independent assay counts"}


def run(root):
    audit = root / "testset_audit"
    with (audit / "dataset_manifest.csv").open(encoding="utf-8-sig", newline="") as stream:
        manifest = list(csv.DictReader(stream))
    archive_sha256 = load_receipt(audit)["sha256"]
    index, assays, label_counts, seq_ids = {}, defaultdict(Counter), [], {}
    with ZipFile(audit / "测试集.zip") as bundle, (audit / "observations.jsonl").open("w", encoding="utf-8") as output:
        for info in manifest:
            dataset = info["dataset_id"]
            source = info["source"]
            if dataset not in PARSERS:
                info.update(label_status="not_normalized", limitation=UNAVAILABLE[dataset])
                shared = named(bundle, "oc9b00835_si_004.xlsx")
                book = xlsx(bundle, shared)
                sheet = book["hts_conversion_data"]
                values = sheet.values
                header = next(values)
                rows = [{**dict(zip(header, item, strict=True)), "source_file": shared, "source_row": index+2}
                           for index,item in enumerate(values) if item[0] is not None]
                book.close()
                write_csv(audit / "b02_shared_raw_conversion.csv", rows)
                info["native_measurement_rows_shared_with_A05_A06"] = len(rows)
                continue
            seen, sequences, protein_ids, substrates, structure_count, full_count = set(), set(), set(), set(), 0, 0
            for record in PARSERS[dataset](bundle, dataset):
                record["source_url"] = source
                record["archive_version_sha256"] = archive_sha256
                key = record["sequence_sha256"]
                enzyme = record.get("enzyme_id")
                assay = record["assay_id"]
                substrate = record["substrate_id"]
                state = record["status"]
                count = assays[dataset, assay]
                count["records"] += 1
                count[state] += 1
                count["historical_subset_records"] += bool(record.get("historical_subset"))
                count["with_exact_sequence"] += bool(key)
                count["with_full_reaction"] += bool(record.get("reaction_smiles"))
                index.setdefault(dataset, Counter())[state] += 1
                if key:
                    sequences.add(key)
                    seq_ids[dataset, enzyme, key] = {"dataset_id": dataset, "enzyme_id": enzyme,
                        "accession": record.get("accession"), "sequence_sha256": key, "length": len(record["sequence"]),
                        "species": record.get("species"), "family": record.get("family"), "source_file": record["source_file"]}
                if enzyme or key:
                    protein_ids.add(enzyme or key)
                if substrate:
                    substrates.add(substrate)
                if (enzyme or key) and substrate:
                    seen.add((key or enzyme, substrate, assay))
                structure_count += bool(record["substrate_smiles"] or record.get("reaction_smiles"))
                full_count += bool(record.get("reaction_smiles"))
                output.write(json.dumps(record, ensure_ascii=False, allow_nan=False, default=str) + "\n")
            totals = index.get(dataset, Counter())
            count = sum(totals.values())
            info.update(label_status="source_observations_normalized", observation_rows=count,
                        proteins=len(protein_ids), independent_sequences=len(sequences), substrates=len(substrates),
                        identifiable_assay_pairs=len(seen), sequence_coverage=(sum(row["with_exact_sequence"] for (d,_), row in assays.items() if d==dataset)/count if count else None),
                        chemical_structure_coverage=structure_count/count if count else None, full_reaction_rows=full_count,
                        **{status: totals[status] for status in STATUSES})
            label_counts.append({"dataset_id": dataset, "observation_rows": count, **dict(totals)})
            print(dataset, count, totals, flush=True)
    write_csv(audit / "label_audit.csv", label_counts)
    write_csv(audit / "sequence_mapping.csv", list(seq_ids.values()))
    write_csv(audit / "assay_task_manifest.csv", [{"dataset_id": dataset, "assay_id": assay, **count}
                                                  for (dataset, assay), count in assays.items()])
    write_csv(audit / "dataset_manifest.csv", manifest)


def load_receipt(audit):
    return json.loads((audit / "archive_receipt.json").read_bytes())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT_OUT)
    run(parser.parse_args().output)
