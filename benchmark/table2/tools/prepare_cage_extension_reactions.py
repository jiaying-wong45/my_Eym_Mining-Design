"""Stage source EnzymeCAGE reaction assets for sequence-matched D01/D04 pockets."""

import argparse
import csv
from io import TextIOWrapper
from pathlib import Path
import pickle
from zipfile import ZipFile

from audit_cage_extension_coverage import ASSET_PREFIX, BASE
from run_r7_extensions import read, write
from run_snapshot_baselines import DATA


DATASETS = ("D01", "D04")


def main():
    stage = BASE / "R5" / "structure_overlap"
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("datasets", nargs="*")
    parser.add_argument("--output", type=Path, default=stage / "reactions")
    args = parser.parse_args()
    requested = {dataset: {row["CANO_RXN_SMILES"] for row in read(stage / dataset / "scoring_input.json.gz")["queries"]}
                 for dataset in args.datasets or DATASETS}
    reactions = set().union(*requested.values())
    compounds = {part for rxn in reactions for part in rxn.replace(">>", ".").split(".") if part != "[*H2]"}
    work = args.output
    conformers = work / "molecule_conformation"
    conformers.mkdir(parents=True, exist_ok=True)
    with ZipFile(DATA / "D02-D03_EnzymeCAGE_dataset.zip") as archive:
        parent = ASSET_PREFIX + "molecule_conformation/"
        with archive.open(parent + "mol2id.csv") as raw:
            rows = csv.DictReader(TextIOWrapper(raw, encoding="utf-8-sig"))
            available = {row["SMILES"]: row for row in rows if row["SMILES"] in compounds
                         and row["ID"].isdecimal() and parent + row["ID"] + ".sdf" in archive.NameToInfo}
        if set(available) != compounds:
            raise ValueError("Selected EnzymeCAGE reactions have lost a source SDF")
        for row in available.values():
            name = row["ID"] + ".sdf"
            (conformers / name).write_bytes(archive.read(parent + name))
        with (conformers / "mol2id.csv").open("w", encoding="utf-8", newline="") as handle:
            rows = list(available.values())
            writer = csv.DictWriter(handle, fieldnames=rows[0].keys())
            writer.writeheader()
            writer.writerows(rows)
        for name in ("drfp/rxn2fp.pkl", "reacting_center/reacting_center.pkl"):
            with archive.open(ASSET_PREFIX + name) as raw:
                original = pickle.load(raw)
            with (work / Path(name).name).open("wb") as handle:
                subset = {key: original[key] for key in sorted(reactions & original.keys())}
                if name.startswith("drfp/") and len(subset) != len(reactions):
                    raise ValueError("Selected reactions have lost author reaction fingerprints")
                pickle.dump(subset, handle, protocol=4)
    receipt = {"unique_compounds": len(compounds), "unique_reaction_features": len(reactions),
               "reaction_features_by_dataset": {key: len(value) for key, value in requested.items()}}
    write(work / "input_receipt.json", receipt)
    print(receipt, flush=True)


if __name__ == "__main__":
    main()
