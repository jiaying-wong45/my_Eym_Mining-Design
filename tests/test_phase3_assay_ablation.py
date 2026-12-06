from collections import defaultdict
import unittest

from tools.phase3_assay_evaluation import fixed_set_ablation


class FixedPanelAblationTests(unittest.TestCase):
    def test_unavailable_export_is_different_from_an_empty_candidate_set(self):
        tables = defaultdict(list)
        fixed_set_ablation(
            tables, {}, {"R0": set(), "R2": {"positive"}},
            {"R0": "R0", "R2": "R2"}, {"positive": {"status": "detected", "family": "GH1"}},
            {"positive"},
        )

        pairs = {row["pair"]: row for row in tables["fixed_panel_pairwise"]}
        self.assertEqual(pairs["R0+R2"]["status"], "estimable")
        self.assertEqual(pairs["R0+R2"]["detected"], 1)
        self.assertEqual(pairs["R0+R1"]["status"], "not_estimable_candidate_export_unavailable")
        self.assertNotIn("candidates", pairs["R0+R1"])

        removed = {row["removed_channel"]: row for row in tables["fixed_panel_leave_one_out"]}
        self.assertEqual(removed["R2"]["status"], "observed_channels_only")
        self.assertEqual(removed["R2"]["lost_detected"], 1)
        self.assertEqual(removed["R2"]["lost_positive_families"], "GH1")
        self.assertNotIn("lost_detected", removed["R1"])

    def test_removing_one_of_two_channels_that_share_a_positive_keeps_the_hit(self):
        tables = defaultdict(list)
        fixed_set_ablation(
            tables, {}, {"R0": {"positive"}, "R1": set(), "R2": {"positive", "unlabelled"}, "R3": set()},
            {code: code for code in ("R0", "R1", "R2", "R3")},
            {"positive": {"status": "detected", "family": "GH1"}}, {"positive"},
        )

        removed = {row["removed_channel"]: row for row in tables["fixed_panel_leave_one_out"]}
        self.assertEqual(removed[""]["status"], "estimable")
        self.assertEqual(removed[""]["unlabelled"], 1)
        self.assertEqual(removed["R2"]["lost_candidates"], 1)
        self.assertEqual(removed["R2"]["lost_detected"], 0)
        self.assertEqual(removed["R2"]["lost_positive_families"], "")
