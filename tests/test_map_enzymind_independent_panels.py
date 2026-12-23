from copy import deepcopy
import unittest
from unittest.mock import patch

from tools import map_enzymind_independent_panels as mapping


class SourceMappingTests(unittest.TestCase):
    def setUp(self):
        self.sources, self.labels, self.exposures, self.archive = [], {}, {}, []
        for ordinal, status, measurement in ((1, "detected", "0.22"), (2, "not_detected", "0.20")):
            enzyme = f"enzyme-{ordinal}"
            experiment = f"A02:D7:{enzyme}/D7"
            row = {
                "dataset_id": "A02", "experiment_id": experiment, "assay_id": "D7", "enzyme_id": enzyme,
                "sequence_sha256": str(ordinal) * 64, "source_file": "worksheet.xlsx",
                "source_record": f"{enzyme}/D7", "status": status, "measurement": measurement,
                "historical_subset": ordinal == 1, "historical_query": "prior-query" if ordinal == 1 else None,
            }
            self.sources.append(row)
            self.labels[experiment] = {**row, "units": "relative absorbance at 650 nm", "reaction_id": "reaction:A02:D7"}
            self.exposures[experiment] = {
                **row, "outcome": status, "training_exposure": "observed" if ordinal == 1 else "unknown",
                "exact_sequence_rows": "1" if ordinal == 1 else "0", "split": "retrospective",
            }
            self.archive.extend({
                "dataset_id": "A02", "group": "0", "sample_id": f"A02:{ordinal}:{enzyme}:{suffix}",
                "subtask": subtask, "sequence_hash": row["sequence_sha256"][:20],
                "label_binary": label, "label_continuous": observed,
            } for suffix, subtask, label, observed in (
                ("bin", "binary_A650_gt_0.2", str(int(status == "detected")), ""),
                ("cont", "continuous_A650", "", measurement),
            ))

    def mapped(self, archive=None):
        with patch.dict(mapping.DATASETS, {"A02": ("continuous_A650", 1, 2)}):
            return mapping.dataset_mapping("A02", archive or self.archive, self.sources, self.labels, self.exposures)

    def test_paired_views_and_measured_non_detection_remain_retrospective(self):
        rows, summary = self.mapped()
        self.assertEqual([row["label_binary"] for row in rows], [1, 0])
        self.assertEqual([row["source_measurement"] for row in rows], ["0.22", "0.20"])
        self.assertEqual([row["independent_eligible"] for row in rows], [0, 0])
        self.assertEqual(summary["queries_with_both_classes"], 1)
        self.assertEqual(summary["independent_query_count"], 0)
        self.assertEqual(summary["groups"][0]["historical_subset_matches"], 1)
        self.assertEqual(summary["groups"][0]["ezhit_exact_training_sequence_matches"], 1)

    def test_rejects_archive_view_group_or_label_disagreement(self):
        for column, value in (("group", "1"), ("sequence_hash", "0" * 20), ("label_continuous", "0.5")):
            with self.subTest(column=column):
                archive = deepcopy(self.archive)
                archive[1][column] = value
                with self.assertRaisesRegex(ValueError, "Archive views disagree"):
                    self.mapped(archive)

    def test_rejects_duplicate_archive_ordinal(self):
        with self.assertRaisesRegex(ValueError, "Unexpected archive sample ordinal"):
            self.mapped(self.archive + [self.archive[0]])
