import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np

from enzyme_miner.long_sequence import reconstruct_residues, residue_batches
from enzyme_miner.models import composition_eligibility, predict_baselines, predict_composition
from enzyme_miner.pipeline import retrieve
from enzyme_miner.sequence_validation import pilot_evaluation
from enzyme_miner.sources import digest, write_json


class LongSequenceTests(unittest.TestCase):
    def test_provider_records_retain_raw_short_fragment_and_long_sequence(self):
        ids = ("Q11111", "Q22222", "Q33333")
        sequences = ("MXAZ", "A" * 6001, "A*C")
        source = {"results": [
            {"primaryAccession": accession, "sequence": {"value": sequence},
             "proteinDescription": {"flag": "Fragment" if accession == ids[0] else "Complete"}}
            for accession, sequence in zip(ids, sequences, strict=True)
        ]}
        with TemporaryDirectory() as directory, patch("enzyme_miner.pipeline.RAW", Path(directory)):
            path = Path(directory) / "fixture_reaction_catalogue.json"
            write_json(path, source)
            write_json(path.with_name(path.name + ".meta.json"), {"sha256": digest(path)})
            rows, coverage = retrieve("fixture", {"id": "reaction", "rhea": [], "role": "core"}, {}, "")
        hits = {row["accession"]: row for row in rows}
        self.assertEqual(set(hits), set(ids[:2]))
        self.assertEqual(hits[ids[0]]["sequence"], sequences[0])
        self.assertTrue(hits[ids[0]]["fragment"])
        self.assertEqual(hits[ids[1]]["length"], 6001)
        self.assertEqual(hits[ids[1]]["sequence_completeness"], "complete")
        self.assertIsNone(composition_eligibility(hits[ids[0]]))
        self.assertIsNone(composition_eligibility(hits[ids[1]]))
        self.assertEqual(coverage["excluded_records"][0]["reason"], "invalid_residues")

    def test_reconstruction_averages_overlaps_at_original_coordinates(self):
        encoded = reconstruct_residues("ACDEFG", lambda s: np.arange(len(s))[:, None], width=4, overlap=2)
        np.testing.assert_array_equal(encoded[:, 0], [0, 1, 1, 2, 2, 3])
        with self.assertRaises(ValueError):
            reconstruct_residues("ACDEFG", lambda s: np.zeros((len(s) - 1, 4)), width=4, overlap=2)

    def test_ezhit_window_profile_preserves_all_positions_across_three_overlapping_windows(self):
        positions = np.arange(2515)
        received = []
        def encoder(window):
            received.append((int(window[0]), int(window[-1]) + 1))
            return np.stack((window, np.full_like(window, window[0])), axis=1)

        rebuilt = reconstruct_residues(positions, encoder, width=1022, overlap=128)
        self.assertEqual(received, [(0, 1022), (894, 1916), (1788, 2515)])
        np.testing.assert_array_equal(rebuilt[:, 0], positions)
        np.testing.assert_array_equal(rebuilt[894:1022, 1], np.full(128, 447))
        np.testing.assert_array_equal(rebuilt[1788:1916, 1], np.full(128, 1341))

    def test_token_budget_keeps_oversized_singleton_and_retries_failed_batch(self):
        self.assertEqual(list(residue_batches([("a", 4), ("b", 10), ("c", 3)], 8)), [["b"], ["a", "c"]])

        class OneAtATime:
            def predict(self, values):
                if len(values) > 1:
                    raise MemoryError()
                return np.array([1.0])

        inputs = [{"sequence": "AC" * 25}, {"sequence": "EF" * 30}]
        actual = {index: (value, reason) for index, value, reason in predict_composition(OneAtATime(), inputs, "tm")}
        self.assertEqual(actual, {0: (1.0, None), 1: (1.0, None)})

    def test_model_records_missing_scores_without_dropping_candidates(self):
        class Classifier:
            classes_ = [0, 1]

            def predict_proba(self, values):
                return np.tile([0.25, 0.75], (len(values), 1))

        candidates = [{"sequence": "AC" * 50, "performance": {}},
                      {"sequence": "EF" * 50, "fragment": True, "performance": {}},
                      {"sequence": "G" * 6000, "performance": {}},
                      {"sequence": "X", "performance": {}},
                      {"sequence": "T*", "performance": {}}]
        card = {"target": "solubility", "artifact_sha256": "fixture", "model_name": "fixture",
                "expression_host": "Escherichia coli"}
        with patch.dict("enzyme_miner.models.COMPOSITION_TRAINING_RANGES",
                        {"fixture": {"min_length": 49, "max_length": 810}}):
            predict_baselines(candidates, {"solubility": 1}, solubility_model=(Classifier(), card))
        self.assertEqual([row["performance"].get("solubility") for row in candidates], [0.75, 0.75, 0.75, 0.75, None])
        self.assertEqual([row["prediction_status"]["solubility"] for row in candidates],
                         ["predicted", "predicted", "predicted", "predicted", "unsupported_input"])
        self.assertEqual(candidates[1]["prediction_risks"]["solubility"], ["annotated_fragment"])
        self.assertEqual(candidates[1]["performance_evidence"]["solubility"]["sequence_scope"], "submitted_fragment")
        self.assertEqual(candidates[2]["prediction_risks"]["solubility"], ["length_outside_training_range"])
        self.assertEqual(candidates[3]["prediction_risks"]["solubility"],
                         ["length_outside_training_range", "noncanonical_residues", "no_dipeptides"])
        self.assertEqual(candidates[4]["prediction_missing_reasons"]["solubility"], "invalid_or_missing_protein_sequence")

    def test_ezhit_pilot_keeps_positive_only_measurements_out_of_discrimination_metrics(self):
        cases = [
            {"query_id": "short", "accession": "one", "score": 0.8, "experimental_observation": "detected"},
            {"query_id": "short", "accession": "two", "score": 0.2, "experimental_observation": "not_detected"},
            {"query_id": "long", "accession": "three", "score": 0.9, "experimental_observation": "detected_kcat"},
        ]
        metrics = pilot_evaluation(cases)
        self.assertEqual(metrics["short"]["AUROC"], 1)
        self.assertEqual(metrics["long"]["experimentally_negative"], 0)
        self.assertIsNone(metrics["long"]["AUROC"])
