"""Freeze the published retrospective screening panels used by this project."""

import argparse
import csv
import hashlib
import math
import re
from collections import Counter
from pathlib import Path
from uuid import uuid4

from .benchmarks import fingerprint
from .sources import ROOT, digest, write_json


BENCHMARKS = ROOT / "data" / "benchmarks"
PANELS = {"gao2014": BENCHMARKS / "gao2014_screening.json",
          "esterase2018": BENCHMARKS / "esterase2018_screening.local.json",
          "huang2015": BENCHMARKS / "huang2015_screening.local.json"}
WORKBOOK = BENCHMARKS / "gao2014_sources" / "cb7b00996_si_002.xls"
WORKBOOK_SHA256 = "0962fe6628a628d8a4fcaee692099fd2b37d9f701a2801441bc286f2a68e726a"
MIRROR = "https://raw.githubusercontent.com/samgoldman97/enzyme-datasets/627556e265e2a52d39753e684c05b550d53a9be4/data/raw"
SUGAR_SOURCES = {
    "pnas.1423570112.sd01.xlsx": "359e78d0661e41e73fac0fdbcf21e393255667478180620c2217f0d209f090cc",
    "pnas.1423570112.sd02.xlsx": "9ea3391616d35476c20da631ce19f2e17bed3bb164917baeb399e204e5047de1",
    "phosphatase_sequence_file.txt": "e4d93b3c67ba3f58604ffc4448adbe07ec9b51049e12a4ccfc47899cd86ad182",
}
# Freeze common monosaccharide monophosphates by identity, before ranking any candidates.
# The free sugar is prefixed with the phosphate to reconstruct the ChEBI substrate.
SUGAR_TARGETS = {
    "D-ribose-5-phosphate": ("H12", "OC[C@H]1OC(O)[C@H](O)[C@@H]1O", 29471, 78346, 47013),
    "D-galactose-6-phosphate": ("E19", "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@H]1O", None, 41076, 4139),
    "D-glucose-6-phosphate": ("G19", "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O", 16689, 61548, 4167),
    "D-mannose-6-phosphate": ("H19", "OC[C@H]1OC(O)[C@@H](O)[C@@H](O)[C@@H]1O", 28554, 58735, 4208),
    "D-fructose-6-phosphate": ("F20", "OC[C@H]1OC(O)(CO)[C@@H](O)[C@@H]1O", 28558, 61527, 37721),
}
FAMILIES = {"FI", "FII", "FIV", "FV", "FVI", "FVII", "CE (carbohydrate esterase like)", "C-C MCPh"}
ACETATES = {"Ethyl acetate": "CC", "Propyl acetate": "CCC", "Butyl acetate": "CCCC",
            "Hexyl acetate": "CCCCCC", "Octyl acetate": "CCCCCCCC"}


def build_esterase_panel(path):
    from xlrd import open_workbook

    if digest(path) != WORKBOOK_SHA256:
        raise ValueError("Esterase workbook does not match the verified mirror")
    book = open_workbook(path)
    roster = book.sheet_by_name("Supplementary Table S1")
    rows = [dict(zip(roster.row_values(0), roster.row_values(index), strict=True))
            for index in range(1, roster.nrows)]
    proteins = []
    for row in rows:
        if row["Family"] not in FAMILIES:
            continue
        identifier = row["ID enzyme"]
        sequence = re.sub(r"\s+", "", row["AMINO ACID SEQUENCE"]).removesuffix("*").upper()
        if not re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWY]+", sequence) or len(sequence) > 1022:
            raise ValueError(f"Unsupported sequence for {identifier}")
        proteins.append({"accession": identifier, "source_accession": row["Accesion number"],
                         "family": row["Family"], "sequence": sequence, "sequence_sha256": fingerprint(sequence)})

    measurements = book.sheet_by_name("Supplementary Table S3")
    header = measurements.row_values(0)
    columns = {protein["accession"]: header.index(protein["accession"]) for protein in proteins}
    queries = []
    for index in range(1, measurements.nrows):
        row = measurements.row_values(index)
        name = str(row[0]).strip()
        if name not in ACETATES:
            continue
        chain = ACETATES[name]
        substrate = row[header.index("Smiles code")].strip()
        if substrate != f"{chain}OC(=O)C":
            raise ValueError(f"Unexpected substrate structure for {name}")
        numeric = {}
        observations = {}
        for identifier, col in columns.items():
            value = row[col]
            if value == "":
                observations[identifier] = "unmeasured"
                continue
            if not isinstance(value, (int, float)) or not math.isfinite(value) or value < 0:
                raise ValueError(f"Unrecognized assay value for {identifier} on workbook row {index + 1}")
            numeric[identifier] = value
            observations[identifier] = "detected" if value > 0 else "not_detected"
        queries.append({"id": name.lower().replace(" ", "_") + "_hydrolysis", "assay": "table_s3",
                        "source_row": index + 1, "reaction_smiles": f"{substrate}.O>>CC(=O)O.{chain}O",
                        "temperature_c": float(row[header.index("Reaction T (ºC)")].removesuffix("ºC")),
                        "ph": float(row[header.index("Reaction pH")]), "observations": observations,
                        "assay_readout": numeric, "assay_readout_unit": "U/g wet cell pellet",
                        "substrate_concentration_mm": row[header.index("concentration [mM]")]})
    if len(queries) != len(ACETATES) or len({p["sequence"] for p in proteins}) != len(proteins):
        raise ValueError("Incomplete reaction panel or duplicate sequences")
    return {"scope": "external_retrospective_single_study", "source": {
        "doi": "10.1021/acschembio.7b00996",
        "url": "https://doi.org/10.1021/acschembio.7b00996",
        "workbook_record": "https://doi.org/10.1021/acschembio.7b00996.s002",
        "workbook_mirror": "https://github.com/samgoldman97/enzyme-datasets/blob/main/data/raw/esterase/cb7b00996_si_002.xls",
        "workbook_mirror_git_blob": "5a2bdfe7fb3c53fcd84440bba246105178842c5a",
        "workbook_mirror_sha256": WORKBOOK_SHA256,
        "reuse_status": "The publisher workbook is marked CC BY-NC 4.0. This panel was compiled from the verified mirror.",
        "label_rule": "Positive entries are detected and numeric zero entries are assay non-detections. Blank entries are unmeasured.",
        "quantitative_rule": "S3 reports whole-cell specific activity in U/g wet cell pellet. "
                             "Compare within substrate under this assay. Expression and catalytic effects are combined.",
        "protocols": {"table_s3": "Table S3, reported pH-indicator assay, 30 °C and pH 8.0."},
    }, "proteins": proteins, "queries": queries}


def fetch_source(folder, group, filename, expected):
    from .compatibility.inputs import pull

    path = folder / filename
    if path.exists():
        return
    content, _ = pull(f"{MIRROR}/{group}/{filename}")
    if hashlib.sha256(content).hexdigest() != expected:
        raise ValueError(f"Unexpected download checksum for {filename}")
    folder.mkdir(parents=True, exist_ok=True)
    partial = path.with_name(f".{path.name}.{uuid4().hex}.part")
    try:
        partial.write_bytes(content)
        partial.replace(path)
    finally:
        partial.unlink(missing_ok=True)


def build_sugar_phosphate_panel(folder):
    from openpyxl import load_workbook

    for name, expected in SUGAR_SOURCES.items():
        if digest(folder / name) != expected:
            raise ValueError(f"Unexpected phosphatase source checksum for {name}")
    with (folder / "phosphatase_sequence_file.txt").open(encoding="utf-8", newline="") as handle:
        sequences = {row["Entry"]: row["Sequence"] for row in csv.DictReader(handle, delimiter="\t")}
    with (folder / "pnas.1423570112.sd01.xlsx").open("rb") as handle:
        book = load_workbook(handle, read_only=True, data_only=True)
        rows = book["Supplemental 2"].values
        header = next(rows)
        roster = {str(row[0]).strip(): dict(zip(header, row, strict=True)) for row in rows if row[0] is not None}
        book.close()
    book = load_workbook(folder / "pnas.1423570112.sd02.xlsx", data_only=True)
    lookup = {str(key).strip(): str(accession).strip()
              for key, accession in list(book["EFI-UniProt lookup "].values)[1:]}
    worksheets = [book[name] for name in book.sheetnames if name.strip() not in {"EFI-UniProt lookup", "Layout", "Averages"}]
    duplicate_sequences = Counter(sequences[lookup[sheet.title.strip()]] for sheet in worksheets)
    exclusions, proteins = {}, []
    raw_readout = {name: {} for name in SUGAR_TARGETS}
    for sheet in worksheets:
        efi = sheet.title.strip()
        accession = lookup[efi]
        row = roster.get(efi, {})
        sequence = sequences[accession]
        family = str(row.get("SFLD Subgroup", "")).strip()
        if duplicate_sequences[sequence] > 1:
            exclusions[efi] = "nonunique_sequence"
            continue
        if (not row or str(row["Uniprot ID"]).strip() != accession or row["Screened?"] != "Y"
                or not re.fullmatch(r"C[012]\.[0-9A-Za-z.]+", family)):
            exclusions[efi] = "unverified_screened_subgroup_or_accession"
            continue
        if not re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWY]+", sequence) or len(sequence) > 1022:
            exclusions[efi] = "sequence_outside_predictor_input_range"
            continue
        proteins.append({"accession": accession, "source_accession": accession, "family": f"HADSF/{family}",
                         "efi_sheet": efi, "sequence": sequence, "sequence_sha256": fingerprint(sequence)})
        for name, (coordinate, *_) in SUGAR_TARGETS.items():
            cell = sheet[coordinate]
            if cell.comment is None or cell.comment.content.strip() != name:
                raise ValueError(f"Unexpected substrate comment in sheet {efi}/{coordinate}")
            value = cell.value
            if value is not None and (not isinstance(value, (int, float)) or not math.isfinite(value)):
                raise ValueError(f"Invalid absorbance in sheet {efi}/{coordinate}")
            raw_readout[name][accession] = value
    book.close()

    queries = []
    for name, (coordinate, sugar, rhea, source_substrate, source_product) in SUGAR_TARGETS.items():
        readings = raw_readout[name]
        queries.append({"id": name.lower().replace("-", "_") + "_hydrolysis", "assay": "dataset_s2",
                        "source_cell": coordinate, "rhea": rhea, "chebi": [source_substrate, source_product],
                        "reaction_smiles": f"O=P([O-])([O-]){sugar}.O>>{sugar}.O=P(O)([O-])[O-]",
                        "temperature_c": 25.0, "reported_temperature": "room temperature", "ph": 7.5,
                        "assay_detection_threshold": 0.2,
                        "observations": {key: ("unmeasured" if value is None else
                                                "detected" if value > 0.2 else "not_detected")
                                         for key, value in readings.items()},
                        "assay_readout": {key: value for key, value in readings.items() if value is not None},
                        "assay_readout_unit": "background-corrected relative absorbance at 650 nm"})
    return {"scope": "external_retrospective_sugar_phosphates_within_one_superfamily", "source": {
        "doi": "10.1073/pnas.1423570112", "url": "https://doi.org/10.1073/pnas.1423570112",
        "mirror": f"{MIRROR}/phosphatase/", "source_sha256": SUGAR_SOURCES,
        "family_rule": "Original SFLD subgroup in Dataset S1 Supplemental 2. These are subgroups within HADSF.",
        "label_rule": "Recorded absorbance above 0.2 is a hit. At or below 0.2 is an assay non-detection. "
                      "Empty cells are unmeasured. Threshold uncertainty as reported by the study is 0.03.",
        "quantitative_rule": "Compare the signed background-corrected screen readout within a substrate.",
        "chemistry_rule": "Rhea/ChEBI cyclic forms as listed. For galactose derive the non-anomer-specific dianion "
                          "from the ChEBI beta reference by omitting only anomeric stereochemistry.",
        "protocols": {"dataset_s2": "Dataset S2, relative absorbance after background subtraction, pH 7.5. "
                                    "For the kcat model only, 25 C is a proxy for reported room temperature."},
        "exclusion_by_efi_sheet": exclusions,
    }, "proteins": proteins, "queries": queries}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workbook", type=Path, default=WORKBOOK)
    parser.add_argument("--panel", choices=("esterase2018", "huang2015"), default="esterase2018")
    parser.add_argument("--sources", type=Path, default=WORKBOOK.parent)
    parser.add_argument("--fetch", action="store_true", help="Fetch missing files from the pinned public mirror")
    args = parser.parse_args()
    try:
        if args.panel == "huang2015":
            if args.fetch:
                for filename, expected in SUGAR_SOURCES.items():
                    fetch_source(args.sources, "phosphatase", filename, expected)
            panel = build_sugar_phosphate_panel(args.sources)
        else:
            if args.fetch:
                if args.workbook.name != WORKBOOK.name:
                    raise ValueError(f"With --fetch the workbook filename must be {WORKBOOK.name}")
                fetch_source(args.workbook.parent, "esterase", WORKBOOK.name, WORKBOOK_SHA256)
            panel = build_esterase_panel(args.workbook)
    except (OSError, ValueError, ImportError) as error:
        parser.error(str(error))
    path = PANELS[args.panel]
    write_json(path, panel)
    print(f"{len(panel['queries'])} reactions, {len(panel['proteins'])} candidates -> {path}")


if __name__ == "__main__":
    main()
