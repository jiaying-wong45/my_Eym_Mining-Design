import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np

from enzyme_miner.long_sequence import reconstruct_residues, residue_batches
from enzyme_miner.models import composition_eligibility, predict_baselines, predict_composition
from enzyme_miner.pipeline import retrieve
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
        self.assertEqual(composition_eligibility(hits[ids[0]]), "annotated_fragment")
        self.assertEqual(composition_eligibility(hits[ids[1]]), "outside_frozen_model_length_policy")
        self.assertEqual(coverage["excluded_records"][0]["reason"], "invalid_residues")

    def test_reconstruction_averages_overlaps_at_original_coordinates(self):
        encoded = reconstruct_residues("ACDEFG", lambda s: np.arange(len(s))[:, None], width=4, overlap=2)
        np.testing.assert_array_equal(encoded[:, 0], [0, 1, 1, 2, 2, 3])
        with self.assertRaises(ValueError):
            reconstruct_residues("ACDEFG", lambda s: np.zeros((len(s) - 1, 4)), width=4, overlap=2)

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
                      {"sequence": "G" * 6000, "performance": {}}]
        card = {"target": "solubility", "artifact_sha256": "fixture", "model_name": "fixture",
                "expression_host": "Escherichia coli"}
        predict_baselines(candidates, {"solubility": 1}, solubility_model=(Classifier(), card))
        self.assertEqual([row["performance"].get("solubility") for row in candidates], [0.75, None, None])
        self.assertEqual([row["prediction_status"]["solubility"] for row in candidates],
                         ["predicted", "unsupported_input", "unsupported_input"])
        self.assertEqual(candidates[1]["prediction_missing_reasons"]["solubility"], "annotated_fragment")
