"""Regression tests for per-protein recovery and length-aware scheduling."""

import gzip
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from enzyme_miner.ezhit_full_store import ScoreStore, valid_scores
from enzyme_miner.ezhit_full_worker import dynamic_batches, scoring_sequences


CHECKPOINTS = tuple(f"checkpoint-{index}" for index in range(5))
CONTRACT = {"torch": "2.15.0", "queries": [{"id": "hydrolysis"}], "checkpoints": list(CHECKPOINTS)}


def score():
    return {"encoded_length": 17, "source": "test", "scores": {"hydrolysis": {
        "ensemble": 0.5, "std": 0.0, "mi": 0.0,
        "members": {name: {"logit": 0.0, "probability": 0.5} for name in CHECKPOINTS}}}}


class FullEzHitTests(unittest.TestCase):
    def test_scoring_load_keeps_sequence_and_verified_library_identity(self):
        sequence = "ACDEFGHIK"
        key = sha256(sequence.encode()).hexdigest()
        record = {"accession": "example", "sequence": sequence, "length": len(sequence)}
        library = {"schema": 1, "complete": True, "accessions": 1, "source": {"complete": True, "total": 1},
                   "excluded": [], "proteins": {key: {**record, "sequence_id": key,
                                                      "records": [{"accession": "example"}]}}}
        payload = json.dumps(library).encode()
        with TemporaryDirectory() as folder:
            path = Path(folder) / "library.json.gz"
            path.write_bytes(gzip.compress(payload))
            self.assertEqual(scoring_sequences(path), ({key: record}, True, sha256(payload).hexdigest()))

    def test_requires_all_five_finite_outputs_and_consistent_ensemble(self):
        record = score()
        self.assertTrue(valid_scores(record, ("hydrolysis",), CHECKPOINTS))
        del record["scores"]["hydrolysis"]["members"][CHECKPOINTS[0]]
        self.assertFalse(valid_scores(record, ("hydrolysis",), CHECKPOINTS))
        record = score()
        record["scores"]["hydrolysis"]["ensemble"] = 0.7
        self.assertFalse(valid_scores(record, ("hydrolysis",), CHECKPOINTS))

    def test_recovery_keeps_valid_scores_and_reschedules_only_corrupt_rows(self):
        with TemporaryDirectory() as folder:
            path = Path(folder) / "scores.sqlite"
            store = ScoreStore(path, CONTRACT, {"keep": 17, "replace": 17})
            store.save({"keep": score(), "replace": score()})
            with store.db:
                store.db.execute("UPDATE scores SET digest='damaged' WHERE sequence='replace'")
            store.close()
            store = ScoreStore(path, CONTRACT, {"keep": 17, "replace": 17})
            try:
                self.assertEqual(store.completed(), ({"keep"}, ["replace"]))
                self.assertEqual(list(store.score_rows()), [("keep", score())])
            finally:
                store.close()

    def test_incompatible_input_and_partial_length_do_not_reuse_cache(self):
        with TemporaryDirectory() as folder:
            path = Path(folder) / "scores.sqlite"
            store = ScoreStore(path, {**CONTRACT, "torch": "2.15.0+cpu"}, {"a": 17})
            store.save({"a": score()})
            store.close()
            store = ScoreStore(path, CONTRACT, {"a": 17})
            self.assertEqual(store.completed(), ({"a"}, []))
            store.close()
            with self.assertRaisesRegex(ValueError, "different protein library"):
                ScoreStore(path, {**CONTRACT, "libraries": "different"}, {"a": 17})
            store = ScoreStore(path, CONTRACT, {"a": 2070})
            try:
                self.assertEqual(store.completed(), (set(), ["a"]))
                with self.assertRaisesRegex(ValueError, "invalid or incomplete"):
                    store.save({"a": score()})
            finally:
                store.close()

    def test_interruptions_do_not_turn_into_scores(self):
        with TemporaryDirectory() as folder:
            store = ScoreStore(Path(folder) / "scores.sqlite", CONTRACT, {"a": 17})
            try:
                attempt = store.start_attempt({"sequences": ["a"]})
                store.mark_interrupted()
                self.assertIn('"status":"interrupted"', store.db.execute(
                    "SELECT json FROM attempts WHERE id=?", (attempt,)).fetchone()[0])
                self.assertEqual(store.completed(), (set(), []))
            finally:
                store.close()

    def test_dynamic_schedule_keeps_longest_and_decreases_when_memory_drops(self):
        proteins = {"long": {"length": 2070}, **{str(index): {"length": 170} for index in range(30)}}
        free = [4 * 1024**3]
        def memory():
            return {"available_ram": free[0], "system_commit_free": free[0], "gpu": {"free": None}}

        recovered_limit = [None]
        groups = dynamic_batches(proteins, proteins, 2000, memory, recovered_limit)
        self.assertEqual(next(groups), (["long"], 2000))
        free[0] = 1024**3
        blocks = list(groups)
        self.assertTrue(all(limit == 1000 and len(keys) * 171 <= limit for keys, limit in blocks))
        self.assertEqual({key for keys, _ in blocks for key in keys}, proteins.keys() - {"long"})
