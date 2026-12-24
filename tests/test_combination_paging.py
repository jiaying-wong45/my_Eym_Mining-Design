from itertools import product
from math import nextafter
import unittest
from unittest.mock import patch

from enzyme_miner import combination_paging
from enzyme_miner.review import METRICS


def pools_from_scores(groups):
    return [[{"accession": f"{stage}-{index}", "score": score, "coverage": coverage,
              "scores": dict.fromkeys(METRICS)} for index, (score, coverage) in enumerate(group)]
            for stage, group in enumerate(groups)]


def exhaustive_order(pools):
    order = []
    for positions in product(*(range(len(pool)) for pool in pools)):
        members = [pool[position] for pool, position in zip(pools, positions, strict=True)]
        priority = (-min(row["score"] for row in members), -sum(row["score"] for row in members),
                    -sum(row["coverage"] for row in members), positions)
        order.append((priority, tuple(row["accession"] for row in members)))
    return [accessions for _, accessions in sorted(order)]


def page_accessions(pools, start, limit):
    return [row["accessions"] for row in combination_paging.bottleneck_page(pools, start, limit)]


class CombinationPagingTests(unittest.TestCase):
    def test_pages_across_bottleneck_balance_coverage_and_position_ties(self):
        pools = pools_from_scores((((0.9, 0.5), (0.5, 1.0), (0.5, 1.0)),
                                   ((0.8, 0.8), (0.5, 1.0), (0.5, 0.7)),
                                   ((0.7, 0.9), (0.5, 0.9), (0.2, 1.0))))
        expected = exhaustive_order(pools)
        for start in range(len(expected) + 1):
            with self.subTest(start=start):
                self.assertEqual(page_accessions(pools, start, 5), expected[start:start + 5])

        row, = combination_paging.bottleneck_page(pools, 0, 1)
        self.assertEqual(row["bottleneck_members"], [2])
        self.assertEqual(row["bottleneck_score"], 0.7)

    def test_equal_rounded_totals_still_prioritize_coverage(self):
        pools = pools_from_scores((((0.0, 1.0),), ((1.0, 1.0),),
                                   ((nextafter(0.5, 1.0), 0.0), (0.5, 1.0))))
        self.assertEqual(page_accessions(pools, 0, 2), [("0-0", "1-0", "2-1"), ("0-0", "1-0", "2-0")])

    def test_large_band_spills_in_compact_runs_and_reads_from_either_end(self):
        pools = pools_from_scores((((0.7, 0.1),) * 2, ((0.5, 0.6),) * 4,
                                   ((0.3, 0.6), (0.3, 0.4), (0.3, 0.1), (0.3, 0.0))))
        expected = exhaustive_order(pools)
        with (patch.object(combination_paging, "MAX_BAND_ROWS", 5),
              patch.object(combination_paging, "RUN_ROWS", 3),
              patch.object(combination_paging, "_merge_runs", wraps=combination_paging._merge_runs) as merge):
            self.assertEqual(page_accessions(pools, 2, 6), expected[2:8])
            self.assertEqual(page_accessions(pools, len(expected) - 4, 6), expected[-4:])
        self.assertEqual([call.kwargs["reverse"] for call in merge.call_args_list], [False, True])

    def test_uniform_scores_support_the_last_ordinal_without_sorting(self):
        pools = pools_from_scores([[(0.5, 0.5)] * 10] * 7)
        with patch.object(combination_paging, "_sorted_band", side_effect=AssertionError("Unexpected sort")):
            self.assertEqual(page_accessions(pools, 9_999_999, 3), [tuple(f"{stage}-9" for stage in range(7))])


if __name__ == "__main__":
    unittest.main()
