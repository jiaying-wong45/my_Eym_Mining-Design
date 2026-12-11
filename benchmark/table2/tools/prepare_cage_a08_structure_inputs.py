"""Join A08's frozen benchmark sequences to the publisher's clone accessions."""

from collections import defaultdict
from hashlib import sha256
from pathlib import Path
import re
from zipfile import ZipFile

from openpyxl import load_workbook

from table2_files import read, write


ROOT = Path(__file__).resolve().parents[1]
STAGE = ROOT / "runs/gpu_preparation"
INPUTS = STAGE / "R5/A08_structure_inputs"
ALIGNMENT = "A08_BKACE/raw/duf_msa.txt"
ALIGNMENT_HASH = "8ac7cf1dd3b64458042b485fd330e819d80125206ff68bade9cf406dd5d049c6"
CLONES_HASH = "87527c826e23a69cea74f994a437e69c54af1aa67e3544649ed9003c56df3314"
CLONES_URL = ("https://static-content.springer.com/esm/art%3A10.1038%2Fnchembio.1387/"
              "MediaObjects/41589_2014_BFnchembio1387_MOESM247_ESM.xlsx")


def main():
    with ZipFile(ROOT / "data/测试集.zip") as archive:
        alignment = archive.read(ALIGNMENT)
    clones = INPUTS / "publisher_clones.xlsx"
    if sha256(alignment).hexdigest() != ALIGNMENT_HASH or sha256(clones.read_bytes()).hexdigest() != CLONES_HASH:
        raise ValueError("A08 author alignment or clone workbook differs from the verified release")
    sequence_ids = defaultdict(set)
    for record in alignment.decode("ascii").split(">")[1:]:
        label, _, lines = record.strip().partition("\n")
        sequence_ids["".join(lines.split()).replace("-", "")].add(label)

    book = load_workbook(clones, read_only=True, data_only=True)
    try:
        headers, *records = book["Feuil1"].values
    finally:
        book.close()
    if headers[:2] != ("BKACE", "UniProt AC"):
        raise ValueError("Unexpected A08 clone workbook headers")
    clone_accessions = {}
    for clone, accession, *_ in records:
        if clone and isinstance(accession, str) and re.fullmatch(r"[A-Z0-9]{6,10}", accession.strip()):
            clone_accessions[clone.replace("_", "")] = accession.strip()

    benchmark = STAGE / "R4/A08"
    proteins = read(benchmark / "proteins.json.gz")
    queries = read(benchmark / "queries.json.gz")
    candidates = {}
    for digest, sequence in proteins:
        if sha256(sequence.encode("ascii")).hexdigest() != digest or sequence not in sequence_ids:
            raise ValueError(f"A08 frozen sequence does not match the author alignment: {digest}")
        accessions = {label: clone_accessions[label] for label in sorted(sequence_ids[sequence])
                      if label in clone_accessions}
        if accessions:
            candidates[digest] = accessions

    write(INPUTS / "publisher_accessions.json", {"clone_workbook": CLONES_URL, "clone_workbook_sha256": CLONES_HASH,
          "author_alignment_sha256": ALIGNMENT_HASH, "proteins": candidates})
    print(f"Publisher accessions for {len(candidates)}/{len(proteins)} A08 frozen candidates", flush=True)
    print("Mapped positives across queries:", [sum(proteins[i][0] in candidates for i in row["positive"])
                                              for row in queries], flush=True)


if __name__ == "__main__":
    main()
