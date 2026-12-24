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
        self.assertEqual(family_counts(candidates, ["a", "b", "a", "c", "d"]),
                         {"sequences": 4, "confirmed_sequences": 2, "family_count": 2,
                          "families": {"GH1": 1, "GH3": 1}, "unknown": 1, "ambiguous": 1})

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
