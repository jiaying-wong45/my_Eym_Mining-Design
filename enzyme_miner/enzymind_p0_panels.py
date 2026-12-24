"""Read the frozen P0 validation inputs without passing labels to workers."""
import csv
import json
from pathlib import Path
from zipfile import ZipFile

from .enzymind_panels import AB_RESULTS, LI_RESULTS, _sha
from .enzymind_runtime import reaction_identity
from .ezhit_full_worker import read_library
from .sources import ROOT


def fixed_panels(root=ROOT):
    panels = {}
    with ZipFile(root / AB_RESULTS / "core_assay_inputs.zip") as archive:
        names = archive.namelist()
        manifest, = (name for name in names if name.endswith("/gao2014_screening.json"))
        data = json.loads(archive.read(manifest))
        proteins = {}
        for record in data["proteins"]:
            filename, = (name for name in names if name.endswith("/" + Path(record["snapshot"]).name))
            snapshot = archive.read(filename)
            protein, = json.loads(snapshot)["results"]
            accession = record["accession"]
            if _sha(snapshot) != record["sha256"] or protein["primaryAccession"] != accession:
                raise ValueError("The frozen A00 protein snapshot changed")
            sequence = protein["sequence"]["value"]
            proteins[accession] = {"accession": accession, "sequence": sequence, "sequence_id": _sha(sequence.encode()),
                                   "family": record["family"], "organism": protein.get("organism", {}).get("scientificName", "")}
        for query in data["queries"]:
            if query["id"] not in {"cellobiose_hydrolysis", "xylobiose_hydrolysis"}:
                continue
            reaction = reaction_identity({"smiles": query["reaction_smiles"],
                                          "substrate_smiles": query["reaction_smiles"].split(">>")[0].removesuffix(".O")})
            panels[query["id"]] = {"dataset": "A00", "reaction": reaction, "candidates": list(proteins.values()),
                                   "labels": query["observations"], "k": 2}

    source = root / LI_RESULTS
    receipt = json.loads((source / "input_receipt.json").read_text(encoding="utf-8"))
    assays = (source / "source_assays.csv").read_bytes()
    if _sha(assays) != receipt["observation_sha256"]:
        raise ValueError("The frozen A03 observations changed")
    observations = list(csv.DictReader(assays.decode("utf-8-sig").splitlines()))
    frozen = source / "frozen_inputs"
    library, _ = read_library(frozen / "protein_library.json.gz")
    queries = json.loads((frozen / "reactions.json").read_text(encoding="utf-8"))
    for query in queries:
        name = query["id"]
        rows = [row for row in observations if row["assay_id"] == name]
        if len(rows) != 25 or {row["sequence_sha256"] for row in rows} != set(library["proteins"]):
            raise ValueError("The fixed A03 candidate identity changed")
        reaction = {"smiles": query["reaction_smiles"], "rhea_direction": receipt["assays"][name]["rhea"]}
        if name == "l_alanine_transamination":
            reaction["substrate_smiles"] = query["reaction_smiles"].split(".", 1)[0]
        labels = {row["accession"]: "detected" if int(row["goldman_binary"]) else "not_detected" for row in rows}
        candidates = [{field: library["proteins"][row["sequence_sha256"]][field] for field in ("sequence", "sequence_id")}
                      | {"accession": row["accession"]} for row in rows]
        panels[name] = {"dataset": "A03", "reaction": reaction_identity(reaction), "candidates": candidates,
                        "labels": labels, "k": 5}
    return panels


def a03_ezspec_panel(panel):
    """Use the release's neutral alanine representation in a separate model request."""
    from rdkit import Chem
    from rdkit.Chem.MolStandardize import rdMolStandardize

    substrate = Chem.MolFromSmiles(panel["reaction"]["substrate_smiles"])
    neutral = Chem.MolToSmiles(rdMolStandardize.Uncharger().uncharge(substrate))
    return {**panel, "reaction": reaction_identity({**panel["reaction"], "substrate_smiles": neutral})}
