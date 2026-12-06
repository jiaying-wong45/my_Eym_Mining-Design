"""Replay archived industrial R1 chemistry and protein associations on fixed assay rosters."""

import argparse
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile

from rdkit import Chem
from rdkit.Chem.MolStandardize import rdMolStandardize

from enzyme_miner.compatibility.inputs import read_json
from enzyme_miner.drfp_catalogue import DEFAULT, read_catalogue, search_catalogue
from enzyme_miner.mining_frozen import CURRENT_LIBRARY, annotation_index, library_context, similarity_candidates
from enzyme_miner.multichannel import AGENT_CONFIG, DRFP_INDEX
from enzyme_miner.sources import ROOT, digest, write_json
from tools.phase3_ablation import scoped_keys
from tools.phase3_assay_labels import named


BENCHMARK = ROOT / "results/phase3_ablation_final"
PANELS = {"A00": ("gao2014_screening.json", "Cellulomonas fimi", "25225266"),
          "A01": ("esterase2018_screening.local.json", "", "29182315")}
VERIFIED_RHEA = {"cellobiose_hydrolysis": "30680", "ethyl_acetate_hydrolysis": "58149"}


def panel_keys(archive, manifest, dataset):
    keys = set()
    for row in manifest["proteins"]:
        if dataset == "A00":
            raw = archive.read(named(archive, Path(row["snapshot"]).name))
            if hashlib.sha256(raw).hexdigest() != row["sha256"]:
                raise ValueError("Gao snapshot differs from its frozen manifest")
            entry, = json.loads(raw)["results"]
            if entry["primaryAccession"] != row["accession"]:
                raise ValueError("Gao snapshot accession differs from its frozen manifest")
            raw_sequence = entry["sequence"]["value"]
        else:
            raw_sequence = row["sequence"]
        key = hashlib.sha256(raw_sequence.encode("ascii")).hexdigest()
        if dataset == "A01" and row["sequence_sha256"] != key:
            raise ValueError("Esterase sequence differs from its frozen manifest")
        keys.add(key)
    if len(keys) != len(manifest["proteins"]):
        raise ValueError("Repeated sequence in a frozen experimental roster")
    return keys


def reaction_comparison_key(smiles, uncharger):
    """Compare both complete sides with stereo retained and free protons normalized."""
    def side(text):
        molecules = [Chem.MolFromSmiles(part) for part in text.split(".") if part != "[H+]"]
        return tuple(sorted(Chem.MolToSmiles(uncharger.uncharge(mol), isomericSmiles=True)
                            for mol in molecules))

    left, right = smiles.split(">>")
    return tuple(sorted((side(left), side(right))))


def restricted_candidates(matches, library, annotations, curated, scope, roster):
    entries, _ = similarity_candidates(matches, library, annotations, curated)
    in_scope = [row for row in entries if row["sequence_id"] in scope]
    return len(in_scope), {row["sequence_id"]: row["evidence"] for row in in_scope if row["sequence_id"] in roster}


def run(output, archive_path):
    library, database = library_context(CURRENT_LIBRARY)
    if not database["complete"]:
        raise ValueError("Incomplete frozen library")
    annotations = annotation_index(CURRENT_LIBRARY, database["sha256"])
    threshold = read_json(AGENT_CONFIG)["minimum_drfp_tanimoto"]
    catalogue = read_catalogue(DEFAULT)
    curated = {r["rhea"] for r in read_json(DRFP_INDEX)["reactions"]}
    uncharger = rdMolStandardize.Uncharger()
    results = {}
    with ZipFile(archive_path) as archive:
        for dataset, (filename, species, paper) in PANELS.items():
            raw = archive.read(named(archive, filename))
            manifest = json.loads(raw)
            roster = panel_keys(archive, manifest, dataset)
            scope = scoped_keys(library["proteins"], species)
            complete_roster = roster <= scope
            assays = {}
            for query in manifest["queries"]:
                ident = query["id"]
                target = f"RHEA:{VERIFIED_RHEA[ident]}" if ident in VERIFIED_RHEA else query["reaction_smiles"]
                lookup = search_catalogue(catalogue, target, threshold)
                query_key = reaction_comparison_key(lookup["query_smiles"], uncharger)
                matches = lookup["matched_reactions"]
                linked = [r for r in matches if r["rhea"] in curated]
                strict_matches = [r for r in linked if reaction_comparison_key(r["reaction_smiles"], uncharger) != query_key]
                scoped_size, full = restricted_candidates(linked, library, annotations, curated, scope, roster)
                _, strict = restricted_candidates(strict_matches, library, annotations, curated, scope, roster)
                strict = {key: kept for key, evidence in strict.items()
                          if (kept := [r for r in evidence
                                       if (pmids := {pm for source in r.get("catalytic_annotations", [])
                                                     for pm in source["experimental_pubmed_for_source_reaction"]})
                                       and paper not in pmids])}
                status = ("frozen_library_does_not_cover_fixed_roster" if not complete_roster
                          else "no_structural_matches" if not matches
                          else "structure_only_no_curated_source" if not linked
                          else "complete_in_curated_scope")
                assays[ident] = {"status": status, "study_pmid": paper,
                    "assay_reaction_smiles": query["reaction_smiles"], "scored_reaction": target,
                    "structural_matches": len(matches), "curated_matches": len(linked),
                    "strict_curated_matches": len(strict_matches),
                    "approved_neighbours": [{"rhea": r["rhea"], "similarity": r["drfp_tanimoto"]} for r in linked],
                    "scoped_protein_candidates": scoped_size, "full_curated_panel_hits": full, "strict_panel_hits": strict}
            results[dataset] = {"panel_sha256": hashlib.sha256(raw).hexdigest(),
                "roster_sha256": hashlib.sha256("\n".join(sorted(roster)).encode("ascii")).hexdigest(),
                "scope": species or "global", "scope_size": len(scope), "panel_size": len(roster), "panel_in_scope": len(roster & scope),
                "assays": assays}
    write_json(output, {"database": database, "catalogue_sha256": digest(DEFAULT), "curated_index_sha256": digest(DRFP_INDEX),
                        "test_archive_sha256": digest(archive_path), "minimum_drfp_tanimoto": threshold,
                        "association_scope": "curated industrial reactions and archived frozen sequence annotations",
                        "catalogue_directional_records": catalogue["coverage"]["directional_records"], "panels": results})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=BENCHMARK / "fixed_r1_receipt.json")
    parser.add_argument("--test-archive", type=Path, default=BENCHMARK / "testset_audit/测试集.zip")
    args = parser.parse_args()
    run(args.output, args.test_archive)
