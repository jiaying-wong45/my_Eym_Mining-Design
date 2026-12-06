"""Recover Yang acceptor measurement states from the original GAR workbook."""

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile
from zlib import crc32

import xlrd

from enzyme_miner.sources import digest, write_json
from tools.phase3_ablation import write_csv
from tools.phase3_assay_labels import ROOT_OUT, named, xlsx


SOURCE = "https://ora.ox.ac.uk/objects/uuid:1b174bc0-4058-4057-8db4-59872c2b6d99"
PAPER = "https://doi.org/10.1038/s41589-018-0154-9"
MEMBER = "GTPredict_All_Data/Arabidopsis dataset/Acceptor Activity Plots with Tree.xls"
MEMBER_SHA256 = "4503aa6987eaec7dad6d0b96fead5613d169730e7e2952b3605ff110e0f45e30"
SHEET = "acceptors-full-cleaned up"
GAR = {
    (0, "no fill"): ("unmeasured", "blank"),
    (1, "#DD0806"): ("not_detected", "red"),
    (2, "#FFCC00"): ("detected", "amber"),
    (3, "#1FB714"): ("detected", "green"),
}


def source_bytes(path):
    if path.suffix.lower() == ".zip":
        with ZipFile(path) as archive:
            return archive.read(MEMBER)
    return path.read_bytes()


def fill_color(workbook, cell):
    style = workbook.xf_list[cell.xf_index].background
    if style.fill_pattern == 0:
        return "no fill"
    rgb = workbook.colour_map[style.pattern_colour_index]
    return "#%02X%02X%02X" % rgb


def run(root, workbook):
    data = source_bytes(workbook)
    if sha256(data).hexdigest() != MEMBER_SHA256:
        raise ValueError("Oxford GAR workbook differs from the verified source member")
    author = xlrd.open_workbook(file_contents=data, formatting_info=True)
    original = author.sheet_by_name(SHEET)
    header, = (i for i in range(original.nrows) if original.cell_value(i, 3) == "At UGT")
    enzymes = {enzyme: col for col, enzyme in enumerate(original.row_values(header)) if enzyme.startswith("UGT")}
    source_rows = {}
    for i in range(header + 2, original.nrows):
        value = original.cell_value(i, 2)
        if isinstance(value, float) and value.is_integer() and 1 <= value <= 91:
            if value in source_rows:
                raise ValueError("Repeated acceptor number in the GAR workbook")
            source_rows[int(value)] = i
    audit = root / "testset_audit"
    archive_path = audit / "测试集.zip"
    with ZipFile(archive_path) as archive:
        raw = named(archive, "gt_acceptor_data.xlsx")
        with_source = xlsx(archive, raw)
        processed = list(with_source["Sheet1"].values)
        with_source.close()
    observations = {}
    obs_path = audit / "observations.jsonl"
    with obs_path.open(encoding="utf-8") as file:
        for line in file:
            if line.startswith('{"dataset_id": "A10"'):
                row = json.loads(line)
                observations[row["experiment_id"]] = row
    result = []
    for row in observations.values():
        sheet, spreadsheet_row, spreadsheet_col = row["source_record"].split("/")
        if sheet != "Sheet1" or row["source_file"] != raw:
            raise ValueError("Local acceptor row is from a different workbook")
        index, col = int(spreadsheet_row) - 1, int(spreadsheet_col) - 1
        panel_row = processed[index]
        number, name = panel_row[:2]
        enzyme = row["enzyme_id"]
        native = source_rows.get(number)
        if (native is None or name != original.cell_value(native, 3) or name != row["substrate_id"] or
                enzyme != processed[0][col] or panel_row[col] != row["raw_label"]):
            raise ValueError("Original acceptor number, name or protein coordinate differs")
        row_proof = {"experiment_id": row["experiment_id"], "sequence_sha256": row["sequence_sha256"],
                     "acceptor_number": number, "enzyme_id": enzyme, "previous_status": row["status"],
                     "source_xlsx_row": index + 1, "source_xlsx_column": col + 1,
                     "original_xls_row": native + 1, "method": "TIC GAR HT-MS",
                     "assay_temperature_c": 37, "assay_ph": 7.8, "full_product_structure": "unverified"}
        if enzyme not in enzymes:
            result.append({**row_proof, "status": row["status"], "mapping": "unverified_author_enzyme_header"})
            continue
        author_col = enzymes[enzyme]
        cell = original.cell(native, author_col)
        color = fill_color(author, cell)
        key = panel_row[col], color
        if cell.value != "" or key not in GAR:
            raise ValueError(f"Unexpected author GAR entry {key!r} for acceptor {number}")
        state, grade = GAR[key]
        result.append({**row_proof, "status": state, "original_xls_column": author_col + 1, "native_gar": grade,
                       "native_fill": color, "raw_grade": panel_row[col], "mapping": "enzyme_and_acceptor_number_and_name"})
    statuses = dict(Counter(row["status"] for row in result))
    verified = [row for row in result if row["mapping"] == "enzyme_and_acceptor_number_and_name"]
    output = audit / "yang_acceptor_label_overlay.csv"
    write_csv(output, result)
    write_json(audit / "yang_acceptor_label_receipt.json", {
        "source": SOURCE, "paper": PAPER, "member": MEMBER, "member_sha256": MEMBER_SHA256,
        "member_crc32": f"{crc32(data):08x}", "member_bytes": len(data), "sheet": SHEET,
        "frozen_local_test_archive_sha256": digest(archive_path), "base_observations_sha256": digest(obs_path),
        "overlay_sha256": digest(output), "counts_with_overlay": statuses,
        "exact_linked_cells": len(verified), "total_entries": len(result),
        "native_verified_state_counts": dict(Counter(row["status"] for row in verified)),
        "unresolved_enzyme_entries": len(result) - len(verified),
        "donor": "Author donor sheets lack an exact machine-readable enzyme-axis join; fixed donor labels remain unchanged.",
        "scope": "categorical substrate-level measurements; complete structural products have not been linked",
    })


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", type=Path, help="Oxford GTPredict_All_Data.zip or the original acceptor XLS member")
    parser.add_argument("--output", type=Path, default=ROOT_OUT)
    args = parser.parse_args()
    run(args.output, args.workbook)
