import importlib.util
import unittest
from collections import defaultdict
from unittest.mock import patch

HAS_COMPATIBILITY_DEPS = all(importlib.util.find_spec(name) for name in ("rdkit", "pysmiles"))

if HAS_COMPATIBILITY_DEPS:
    from enzyme_miner.compatibility.chemistry import canonical_side, check_direction, quiet_parsers
    from enzyme_miner.compatibility.dataset import add_protein, identifier, measured_pairs
    from enzyme_miner.compatibility.prepare import frozen_pools


@unittest.skipUnless(HAS_COMPATIBILITY_DEPS, "Install requirements-test.txt in the test environment")
class CompatibilityDataTests(unittest.TestCase):
    def test_stereoisomers_and_directions_remain_distinct(self):
        quiet_parsers()
        self.assertNotEqual(canonical_side("C[C@H](O)C(=O)O")[0], canonical_side("C[C@@H](O)C(=O)O")[0])
        self.assertEqual(canonical_side("CC(O)C(=O)O")[2], 1)
        left, right = canonical_side("CCO")[0], canonical_side("CC=O")[0]
        self.assertEqual(check_direction("OCC>>CC=O", left, right), "consistent_with_source")
        self.assertEqual(check_direction("CC=O>>CCO", left, right), "opposite_to_source")
        self.assertEqual(canonical_side("OCC.O")[0], canonical_side("O.CCO")[0])

    def test_pair_keeps_each_measurement_and_groups_distinct_conditions(self):
        sequence = "AAAAAAIKMTNQDEQATSEFSALTRVVVEPKGFDALKARST"
        first = {"sequence": sequence, "sequence_source": "brenda", "uniprot": "P04807", "group": "0", "ec": "1.1.1.1",
                 "reactant_smiles": "OCC", "product_smiles": "CC=O", "reaction_smiles": "OCC>>CC=O",
                 "sequence_40cluster": "99", "value": "10", "log10_value": "1", "temperature": "30", "ph": "7.0"}
        family = {"P04807": ("source.json", {"Sequence": sequence, "Taxonomic lineage": "Eukaryota",
            "Pfam": "", "InterPro": "", "Sequence similarities": "", "Domain [FT]": "", "Active site": ""})}
        rows = [first, {**first, "ph": "8"}, {**first, "group": "1"}, first.copy(), {**first, "sequence_source": "sabio"}]
        dataset = measured_pairs(rows, {}, family, {}, {"CCO": {1}, "CC=O": {2}}, author_chain_verified=True)
        pair_id, = dataset["pairs"]
        self.assertEqual(dataset["measurement_counts"][pair_id], 5)
        self.assertEqual(len(dataset["condition_counts"][pair_id]), 2)
        self.assertEqual([row["exact_duplicate_of"] for row in dataset["measurements"]], ["", "", "", "catpred-kcat:2", ""])
        self.assertEqual(dataset["measurements"][-1]["train_permission"], "held")
        self.assertEqual(dataset["measurements"][0]["train_permission"], "allowed_with_attribution")
        self.assertEqual(dataset["measurements"][0]["raw_reactants"], "OCC")
        self.assertEqual(dataset["measurements"][0]["canonical_reactants"], "CCO")

    def test_candidates_preserve_a_fixed_roster_and_exclude_known_pairs(self):
        proteins = {}
        sequence_ids = []
        for n, letter in enumerate("ABCDEF"):
            sid, protein = add_protein(proteins, letter * 40)
            sequence_ids.append(sid)
            protein["reviewed_accessions"].add(f"EXAMPLE{n}")
            protein["sources"].add("candidate.json")
            protein["ec"].add("1.1.1.1" if n == 0 else "2.2.1.1")
        left, right = ("CCO",), ("CC=O",)
        rid = identifier(left, right)
        dataset = {"reactions": {rid: {"ec": {"1.1.1.1"}, "left": left, "right": right,
            "rhea_same_layout": {10}, "rhea_reverse_layout": set(), "licensed_brenda_reaction": False}},
            "positive_blocks": defaultdict(set, {rid: {sequence_ids[1]}}),
            "substrate_blocks": defaultdict(set), "ec_associations": defaultdict(set)}
        annotations = {0: {"rhea_master_id": 10, "sequence_id": sequence_ids[3]}}
        negatives = {(sequence_ids[2], rid): {"label": "N"}}
        with patch("enzyme_miner.compatibility.prepare.provenance"), patch("enzyme_miner.compatibility.prepare.rows", return_value=[]):
            result = frozen_pools(dataset, proteins, annotations, negatives)
            self.assertEqual(result, frozen_pools(dataset, proteins, annotations, negatives))
        unknown, pools, _, _, excluded = result
        self.assertEqual({row["sequence_id"] for row in unknown}, set(sequence_ids[4:]))
        self.assertEqual({row["label"] for row in unknown}, {"U"})
        self.assertEqual(len(pools[0]["selection"]), 6)
        self.assertEqual(sum(excluded.values()), 4)
