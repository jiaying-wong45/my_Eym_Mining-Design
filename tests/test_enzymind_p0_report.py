import csv
import io
import unittest

from enzyme_miner.enzymind_p0_report import candidate_family, decision_rows, decision_sets, family_counts, rows_csv
from enzyme_miner.multichannel import hydrolysis_expression
from tools.enzymind_p0_acceptance import historical_check, same_directed_assay


class P0ReportTests(unittest.TestCase):
    def test_family_counts_sequences_once_and_leaves_conflicts_ambiguous(self):
        candidates = {
            "a": {"pfam": ["PF00232.19", "PF00232"], "interpro": ["IPR001360"], "accessions": ["P1", "Q1"]},
            "b": {"pfam_full_domains": [{"pfam_accession": "PF00933"}]},
            "c": {"pfam": ["PF00232", "PF00933"]},
            "d": {"pfam": ["PF00001"]},
        }
        self.assertEqual(candidate_family(candidates["a"])["family_id"], "GH1")
        counts = family_counts(candidates, ["a", "b", "a", "c", "d"])
        self.assertEqual((counts["sequences"], counts["confirmed_sequences"], counts["unknown"], counts["ambiguous"]),
                         (4, 2, 1, 1))
        self.assertEqual(counts["families_by_scheme"]["CAZy GH / family"], {"GH1": 1, "GH3": 1})
        self.assertEqual(counts["families_by_scheme"]["InterPro / family"], {"IPR001360": 1})
        self.assertIsNone(counts["family_count"])

    def test_multi_mapping_and_independent_conflicts(self):
        from enzyme_miner.enzymind_p0_report import cross_family, confirmed_groups
        candidate = {"pfam": ["PF00232", "PF00933"], "interpro": ["IPR001360"]}
        result = candidate_family(candidate)
        self.assertEqual(list(confirmed_groups(result)), [(("InterPro", "family"), "IPR001360")])
        rows = {"a": {"interpro": ["IPR001360"]}, "b": {"pfam": ["PF00135"]}, "c": {"pfam": ["PF00657"]},
                "d": {"pfam": ["PF04616"]}}
        together = family_counts(rows, ["a", "a", "b"])
        self.assertEqual(together["confirmed_sequences"], 2)
        self.assertFalse(cross_family(together))
        self.assertTrue(cross_family(family_counts(rows, ["b", "c", "d"])))
        self.assertFalse(cross_family(family_counts(rows, ["a"])))
        self.assertEqual(candidate_family({"pfam_full_domains": [{"interpro": "IPR000653"}]})["family_status"], "unknown")
        self.assertEqual(candidate_family({"protein_name": "PF00155"})["family_reason"], "scan_unavailable")

    def test_two_scope_comparisons_and_missing_ranks(self):
        from enzyme_miner.enzymind_p0_report import compare_orders
        report = compare_orders(list("abcde"), list("cde"), ["e"], 5)
        self.assertEqual((report["returned"], report["overlap"]), (1, 1))
        report = compare_orders(list("abcde"), list("cde"), ["e", "d"], 2)
        self.assertEqual((report["eligible"], report["same_pool"]), (0, 1))
        with self.assertRaises(ValueError):
            compare_orders(["a", "a"], ["a"], [], 5)

    def test_exact_inputs_and_unavailable_model(self):
        from enzyme_miner.enzymind_p0 import ezspec_assets
        from enzyme_miner.enzymind_decision import percentiles
        request = {"candidates": [{"sequence_id": "a", "sequence": "A"}], "reaction": {"substrate_smiles": "CCO"}}
        self.assertEqual(ezspec_assets(request, None)[2]["a"], "native_runtime_not_configured")
        self.assertEqual(ezspec_assets(request, {})[2]["a"], "ezspec_inputs_not_configured")
        self.assertEqual(ezspec_assets(request, {"complex_manifest": "absent.csv"})[2]["a"], "ezspec_path_unreadable")
        self.assertFalse(percentiles(["a", "b"], {"a": 1}))
        self.assertFalse(percentiles(["a", "b"], {"a": 1, "b": 1}))

    def test_export_follows_current_ranks_and_retains_zero(self):
        candidates = {"a": {"accession": "A"}, "b": {"accession": "B"}}
        decision = {"k": 1, "candidate_ids": list(candidates), "rankings": {"V6": ["b", "a"], "V3": ["a", "b"]},
                    "trajectory_predictions": {"adaptive": {"EzHit": {"b": {"score": 0}}}}}
        exported, = csv.DictReader(io.StringIO(rows_csv(decision_rows(candidates, decision, "V6"))))
        self.assertEqual((exported["rank"], exported["sequence_id"], exported["EzHit"], exported["CatPred"]), ("1", "b", "0", ""))
        self.assertEqual(decision_sets(candidates, decision, "V3")["T"], ["a"])

    def test_unmeasured_candidates_do_not_increase_measured_or_negative_counts(self):
        labels = {"a": {"historic_family": "GH3", "historic_status": "detected"},
                  "b": {"historic_family": "GH1", "historic_status": "not_detected"}}
        counts, paths = historical_check(labels, {"U": ["a", "b", "unknown"], "D": ["a", "unknown"], "T": ["unknown"]},
                                         ["unknown", "a"])
        self.assertEqual((counts["U"]["measured"], counts["T"]["measured"], counts["T"]["detected"]), (2, 0, 0))
        self.assertEqual(paths["a"]["outcome"], "已排名但未进入 Top-K")

    def test_chinese_hydrolysis_and_direction(self):
        self.assertEqual(hydrolysis_expression("请找把麦芽糖水解为葡萄糖的酶。"), "麦芽糖 + H2O -> 葡萄糖")
        self.assertTrue(same_directed_assay("O.CC(=O)OC>>CC(=O)O.CO", "CC(=O)OC.O>>CO.CC(=O)O"))
        self.assertFalse(same_directed_assay("CO.CC(=O)O>>O.CC(=O)OC", "CC(=O)OC.O>>CO.CC(=O)O"))
