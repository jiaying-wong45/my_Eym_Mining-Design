"""Regression tests for per-protein recovery and length-aware scheduling."""

import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

from enzyme_miner import ezhit_full_worker as worker
from enzyme_miner.ezhit_full_store import ScoreStore, valid_scores
from enzyme_miner.ezhit_full_worker import dynamic_batches, scoring_sequences


CHECKPOINTS = tuple(f"checkpoint-{index}" for index in range(5))
CONTRACT = {"torch": "2.15.0", "queries": [{"id": "hydrolysis"}], "checkpoints": list(CHECKPOINTS)}


def score():
    return {"encoded_length": 17, "source": "test", "scores": {"hydrolysis": {
        "ensemble": 0.5, "std": 0.0, "mi": 0.0,
        "members": {name: {"logit": 0.0, "probability": 0.5} for name in CHECKPOINTS}}}}


class FullEzHitTests(unittest.TestCase):
    def test_cpu_model_start_waits_for_more_headroom_then_retries(self):
        with TemporaryDirectory() as folder:
            steps = Mock(side_effect=[MemoryError("model allocation"), "ready"])
            headroom = Mock(side_effect=[700, 600, 800, 1100])
            report = Mock()
            with patch.object(worker, "sleep") as pause:
                result = worker.cpu_step(steps, Path(folder), lambda: headroom() * worker.MiB, report, "加载模型")
        self.assertEqual(result, "ready")
        self.assertEqual(steps.call_count, 2)
        self.assertEqual(pause.call_count, 2)
        self.assertEqual(report.call_args_list[0].kwargs, {"waiting": True})
        self.assertIn("加载模型 · 继续运行", report.call_args.args[0])

    def test_cpu_wait_honors_stop_and_does_not_retry_unrelated_errors(self):
        with TemporaryDirectory() as folder:
            output = Path(folder)
            untouched = Mock()
            with patch.object(worker, "sleep", side_effect=lambda _: (output / "request_stop").touch()):
                with self.assertRaises(worker.MemoryWaitStopped):
                    worker.cpu_step(untouched, output, lambda: 0, Mock(), "读取候选库")
            untouched.assert_not_called()
            (output / "request_stop").unlink()
            with patch.object(worker, "sleep") as pause:
                with self.assertRaisesRegex(ValueError, "checksum"):
                    worker.cpu_step(Mock(side_effect=ValueError("bad checksum")), output,
                                    lambda: 2 * worker.CPU_RETRY_RESERVE, Mock(), "读取候选库")
                pause.assert_not_called()

    def test_cpu_splits_batches_and_recovers_deferred_singletons_after_other_scores(self):
        for recovered in (True, False):
            with self.subTest(recovered=recovered), TemporaryDirectory() as folder:
                proteins = {key: {"length": 17, "accession": key, "sequence": key} for key in ("A", "B")}
                args = SimpleNamespace(output=Path(folder), model=Path(folder), weight_cache=None, device="cpu",
                                       recover_only=False, max_tokens=1000, queries=CONTRACT["queries"])
                encoder = Mock()
                encoder.encode.side_effect = [
                    MemoryError("batch allocation"), MemoryError("singleton allocation"), ["B"],
                    MemoryError("singleton allocation"), ["A"] if recovered else MemoryError("singleton allocation"),
                ]
                encoder_module = SimpleNamespace(FullEncoder=Mock(return_value=encoder))
                torch = SimpleNamespace(device=lambda _: SimpleNamespace(type="cpu"), __version__=CONTRACT["torch"])
                system = SimpleNamespace(available=4 * 1024**3)
                psutil = SimpleNamespace(virtual_memory=lambda: system,
                                         Process=lambda: SimpleNamespace(memory_info=lambda: SimpleNamespace(rss=0)))
                with (patch.dict(sys.modules, {"enzyme_miner.ezhit_full_encoder": encoder_module}),
                      patch.object(worker, "memory_sample", return_value={
                          "rss": 0, "available_ram": system.available, "gpu": {"free": None},
                      }),
                      patch.object(worker, "cpu_headroom", return_value=system.available),
                      patch.object(worker, "dynamic_batches", return_value=iter([(["A", "B"], 1000)])),
                      patch.object(worker, "export"), patch.object(worker, "sleep"), patch.object(worker, "progress")):
                    store = ScoreStore(args.output / "scores.sqlite3", CONTRACT, {"A": 17, "B": 17})
                    try:
                        worker.score_batches(args, store, proteins, lambda keys, _: {
                            key: score()["scores"] for key in keys
                        }, None, torch, psutil, True)
                        self.assertEqual([call.args[0] for call in encoder.encode.call_args_list],
                                         [["A", "B"], ["A"], ["B"], ["A"], ["A"]])
                        self.assertEqual(store.completed()[0], {"A", "B"} if recovered else {"B"})
                        failures = list(store.db.execute("SELECT sequence FROM failures"))
                        self.assertEqual(failures, [] if recovered else [("A",)])
                    finally:
                        store.close()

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
