"""Rhea inventory and provenance regression tests for the expanded DRFP CLI."""

from pathlib import Path
import tempfile
import unittest

from enzyme_miner.drfp_index import build_index, classify_hydrolysis, fingerprint_smiles, query_index
from enzyme_miner.drfp_catalogue import build_catalogue, search_catalogue
from enzyme_miner.mining_similarity import catalytic_annotation
from enzyme_miner.sources import digest, write_json


CATALOGUE = """Reaction identifier\tEquation\tEC number\tChEBI identifier\tChEBI name
RHEA:100\tethyl acetate + H2O = ethanol + acetate + H(+)\tEC:3.1.1.113\tCHEBI:27750;CHEBI:15377;CHEBI:16236;CHEBI:30089;CHEBI:15378\tethyl acetate;water;ethanol;acetate;hydron
RHEA:200\tmethanol + acetate + H(+) = methyl acetate + H2O\t\tCHEBI:17790;CHEBI:30089;CHEBI:15378;CHEBI:77700;CHEBI:15377\tmethanol;acetate;hydron;methyl acetate;water
RHEA:300\tethanol = acetaldehyde\t\tCHEBI:16236;CHEBI:15343\tethanol;acetaldehyde
RHEA:400\tcompound + H2O = ethanol + acetate + H(+)\t\tCHEBI:9;CHEBI:15377;CHEBI:16236;CHEBI:30089;CHEBI:15378\tcompound;water;ethanol;acetate;hydron
"""
SMILES = """CHEBI:27750\tCCOC(C)=O
CHEBI:15377\tO
CHEBI:16236\tCCO
CHEBI:30089\tCC(=O)[O-]
CHEBI:15378\t[H+]
CHEBI:17790\tCO
CHEBI:77700\tCOC(C)=O
CHEBI:15343\tCC=O
"""


class ExpandedDrfpTests(unittest.TestCase):
    def setup_index(self, work):
        inputs = {
            "rhea-reactions.tsv": CATALOGUE,
            "rhea-directions.tsv": ("RHEA_ID_MASTER\tRHEA_ID_LR\tRHEA_ID_RL\tRHEA_ID_BI\n"
                                    "100\t101\t102\t103\n200\t201\t202\t203\n300\t301\t302\t303\n"
                                    "400\t401\t402\t403\n"),
            "rhea-chebi-smiles.tsv": SMILES,
            "rhea2uniprot_sprot.tsv": ("RHEA_ID\tDIRECTION\tMASTER_ID\tID\n"
                                      "202\tRL\t200\tP00001\n201\tLR\t200\tP00002\n200\tUN\t200\tP00002\n"),
            "rhea2ec.tsv": "RHEA_ID\tDIRECTION\tMASTER_ID\tID\n202\tRL\t200\t3.1.1.114\n",
        }
        for name, value in inputs.items():
            path = work / name
            path.write_text(value, encoding="utf-8")
            write_json(path.with_suffix(".tsv.meta.json"),
                       {"sha256": digest(path), "last_modified": "fixture-release"})
        return build_index(work)

    def test_catalogue_dispositions_and_opposite_provenance(self):
        with tempfile.TemporaryDirectory() as directory:
            index, inventory = self.setup_index(Path(directory))
        self.assertEqual(index["coverage"]["catalogue_masters"], 4)
        self.assertEqual(inventory[300]["reason"], "no_net_water")
        self.assertTrue(inventory[300]["complete_structure"])
        self.assertEqual(index["coverage"]["masters_with_standardizable_participants"], 3)
        self.assertEqual(inventory[400]["participants"], ["CHEBI:9"])
        output = query_index(index, "RHEA:101", 0.30)
        hit, = output["matched_reactions"]
        self.assertEqual(hit["rhea"], 202)
        self.assertEqual(hit["ec"], ["3.1.1.114"])
        protein, = hit["proteins"]
        self.assertEqual(protein["accession"], "P00001")
        self.assertEqual(protein["experimental_support"], "not_evaluated")

    def test_neutral_and_rhea_microspecies_give_the_same_query(self):
        with tempfile.TemporaryDirectory() as directory:
            index, _ = self.setup_index(Path(directory))
        neutral = query_index(index, "CCOC(C)=O.O>>CC(=O)O.CCO", 0.30)
        reverse = query_index(index, "CC(=O)[O-].CCO.[H+]>>CCOC(C)=O.O", 0.30)
        self.assertTrue(reverse["hydrolysis_orientation_applied"])
        self.assertEqual(neutral["query_smiles"], reverse["query_smiles"])
        self.assertEqual(neutral["matched_reactions"], reverse["matched_reactions"])

    def test_sugar_stereo_is_preserved(self):
        alpha = "OC[C@H]1O[C@H](O)[C@H](O)[C@@H](O)[C@@H]1O"
        beta = "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O"
        self.assertNotEqual(fingerprint_smiles(["O", alpha], [beta], "carbohydrate"),
                            fingerprint_smiles(["O", beta], [alpha], "carbohydrate"))

    def test_citations_from_other_reactions_do_not_transfer(self):
        text = ("CATALYTIC ACTIVITY: Xref=Rhea:RHEA:200; Evidence={ECO:0000250|UniProtKB:P00001}; "
                "CATALYTIC ACTIVITY: Xref=Rhea:RHEA:300; Evidence={ECO:0000269|PubMed:100}; "
                "CATALYTIC ACTIVITY: Xref=Rhea:RHEA:202; Evidence={ECO:0000269|PubMed:200};")
        selected = catalytic_annotation(text, {"master": 200, "rhea": 202, "bidirectional": 203})
        self.assertEqual([row["experimental_pubmed_for_source_reaction"] for row in selected], [[], ["200"]])

    def test_aliphatic_lactone_hydrolysis_extends_index_scope(self):
        self.assertEqual(classify_hydrolysis(["O", "O=C1CCCO1"], ["O=C(O)CCCO"]), "aliphatic_lactone")

    def test_structure_catalogue_retains_both_directions_outside_legacy_chemistry(self):
        with tempfile.TemporaryDirectory() as directory:
            work = Path(directory)
            industrial, _ = self.setup_index(work)
            catalogue, inventory = build_catalogue(work, industrial)
        self.assertEqual(inventory[300]["reason"], "fingerprinted")
        self.assertEqual(inventory[400]["reason"], "missing_or_generic_structure")
        oxidations = [row for row in catalogue["reactions"] if row["master"] == 300]
        self.assertEqual({row["rhea"] for row in oxidations}, {301, 302})
        self.assertEqual(oxidations[0]["reactant_stoichiometry"], oxidations[1]["product_stoichiometry"])
        self.assertEqual(oxidations[0]["reactants"], oxidations[1]["products"])
        self.assertFalse(oxidations[0]["protein_annotations"])
        output = search_catalogue(catalogue, "CCCO>>CCC=O", 0.30)
        self.assertTrue(output["structure_only"])
        self.assertIsNone(output["query_rhea"])
