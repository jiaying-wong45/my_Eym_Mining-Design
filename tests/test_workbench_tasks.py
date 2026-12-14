import subprocess
import sys
import tempfile
import unittest
from collections import Counter
from datetime import datetime
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock, patch

from enzyme_miner import history, workbench_tasks
from enzyme_miner.checkpoints import Checkpoints
from enzyme_miner.models import predict_composition
from enzyme_miner.multichannel import CHANNELS, dispatch, store_channel
from enzyme_miner.structures import StructureSearch


class WorkbenchCheckpointTests(unittest.TestCase):
    def test_confirmed_compound_aliases_follow_the_owner_and_are_frozen_per_run(self):
        alias = "样品俗名"
        options = {"request": f"chorismate -> {alias} + pyruvate"}
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            with (patch.object(history, "HISTORY_DB", root / "history.sqlite3"),
                  patch.object(workbench_tasks, "TASKS", root / "tasks"),
                  patch.object(workbench_tasks.subprocess, "Popen")):
                history.confirmed_compound_aliases("owner", {alias: 17879, "另一俗名": 16193})
                owner_run = workbench_tasks.submit_task("owner", options)
                other_run = workbench_tasks.submit_task("another", options)
                self.assertEqual(workbench_tasks.task_inputs(owner_run)["options"]["compound_aliases"], {alias: 17879})
                self.assertNotIn("compound_aliases", workbench_tasks.task_inputs(other_run)["options"])
                history.confirmed_compound_aliases("owner", {alias: 16193})
                self.assertEqual(workbench_tasks.task_inputs(owner_run)["options"]["compound_aliases"], {alias: 17879})

    def test_worker_exit_releases_lock_and_same_task_recovers_its_saved_stage(self):
        command = """
import os, sys
from pathlib import Path
from unittest.mock import patch
from enzyme_miner import history, workbench_tasks

root, run_id, ticket = Path(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
workbench_tasks.TASKS = root / 'tasks'
history.HISTORY_DB = root / 'history.sqlite3'

def execute(**options):
    assert options['request'] == 'reaction fixture'
    assert options['confirmed_rhea'] == 42
    checkpoint = options['checkpoints']
    if checkpoint.load('test_stage') is None:
        checkpoint.save('test_stage', ['saved candidate'])
        os._exit(19)
    return {'candidate_pool': {'reaction': checkpoint.load('test_stage')}}

with patch('enzyme_miner.agent.execute', execute):
    workbench_tasks.run_task(run_id, ticket)
"""
        popen = subprocess.Popen
        processes = []

        def launch(args, **options):
            process = popen([sys.executable, "-c", command, str(root), *args[-2:]], **options)
            processes.append(process)
            return process

        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            with (patch.object(history, "HISTORY_DB", root / "history.sqlite3"),
                  patch.object(workbench_tasks, "TASKS", root / "tasks"),
                  patch.object(workbench_tasks.subprocess, "Popen", side_effect=launch)):
                options = {"request": "reaction fixture", "confirmed_rhea": 42}
                run_id = history.save_search("owner", options, started=datetime.now(history.SHANGHAI))
                self.assertTrue(workbench_tasks.start_task("owner", run_id, options=options))
                self.assertFalse(workbench_tasks.start_task("owner", run_id, options=options))
                self.assertEqual(processes[-1].wait(timeout=25), 19)
                before = workbench_tasks.task_status(run_id)
                self.assertEqual(before["status"], "interrupted")
                self.assertTrue(workbench_tasks.start_task("owner", run_id))
                self.assertEqual(processes[-1].wait(timeout=25), 0)
                after = workbench_tasks.task_status(run_id)
                self.assertEqual(after["status"], "completed")
                self.assertEqual(after["signature"], before["signature"])
                saved = history.load_search("owner", run_id)
                self.assertEqual(saved["result"]["candidate_pool"], {"reaction": ["saved candidate"]})

    def test_completed_prediction_batch_is_reused_after_generator_interruption(self):
        inputs = [{"sequence": sequence} for sequence in ("AA", "AAA", "AAAA", "AAAAA")]
        estimator = Mock()
        estimator.predict.side_effect = ([1.0, 2.0], [3.0, 4.0])
        with (tempfile.TemporaryDirectory() as directory,
              patch("enzyme_miner.models.residue_batches", return_value=[[0, 1], [2, 3]]),
              patch("enzyme_miner.models.feature_matrix", side_effect=lambda rows, _kind: rows)):
            checkpoint = Checkpoints(Path(directory))
            first = predict_composition(estimator, inputs, "tm", checkpoints=checkpoint)
            self.assertEqual(next(first), (0, 1.0, None))
            first.close()
            self.assertEqual(list(predict_composition(estimator, inputs, "tm", checkpoints=checkpoint)),
                             [(0, 1.0, None), (1, 2.0, None), (2, 3.0, None), (3, 4.0, None)])
            self.assertEqual(estimator.predict.call_count, 2)
            (Path(directory) / "batch_1.json").write_text("[]", encoding="utf-8")
            estimator.predict.side_effect = ([1.0, 2.0],)
            self.assertEqual(len(list(predict_composition(estimator, inputs, "tm", checkpoints=checkpoint))), 4)
            self.assertEqual(estimator.predict.call_count, 3)

    def test_resume_reuses_verified_channels_and_reruns_interrupted_or_damaged_channels(self):
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory)
            args = SimpleNamespace(search_only=True, frozen_context=True, resume_channels=True)
            calls = Counter()

            def channel_worker(child, _config, _cases):
                channel = child.channel
                calls[channel] += 1
                if channel == "ezhit" and calls[channel] == 1:
                    raise OSError("interrupted")
                store_channel(output, channel, "fixture", lambda: {"status": "complete", "complete": True, "candidates": []})

            with patch("enzyme_miner.multichannel.run_channel", side_effect=channel_worker):
                self.assertFalse(dispatch(args, {}, {"fixture": {}}, output)["complete"])
                (output / "annotation" / "fixture" / "candidates.json").write_text("{}", encoding="utf-8")
                manifest = dispatch(args, {}, {"fixture": {}}, output)
            self.assertTrue(manifest["complete"])
            for channel in CHANNELS:
                self.assertEqual(calls[channel], 2 if channel in {"ezhit", "annotation"} else 1)

    def test_structure_alignment_restores_a_completed_batch_with_integer_site_positions(self):
        candidates = [{"accession": f"candidate_{index}", "sequence": "A"} for index in range(17)]
        reference = {"accession": "reference", "sequence": "S"}
        model = SimpleNamespace(source={"type": "fixture"}, positions=(1,), residues=[("ALA", (0, 0, 0), 100)])
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            search = StructureSearch(False)
            search.engine = str(root / "aligner")
            Path(search.engine).write_text("fixture", encoding="utf-8")
            search.models = {row["accession"]: model for row in [reference, *candidates]}
            search.checkpoints = Checkpoints(root / "alignments")
            calls = Counter()

            def compare(row, *_args):
                key = row["accession"]
                calls[key] += 1
                if key == "candidate_16" and calls[key] == 1:
                    raise RuntimeError("interrupted")
                row["structure_status"] = "eligible"
                row["residue_screen"] = {"coordinate_mapping": {1: {"candidate_position": 1}}}

            with patch.object(search, "align_candidate", side_effect=compare):
                with self.assertRaisesRegex(RuntimeError, "interrupted"):
                    search.align([dict(row) for row in candidates], [reference])
                search.align(candidates, [reference])
            self.assertEqual(calls["candidate_16"], 2)
            self.assertEqual(calls["candidate_0"], 1)
            self.assertEqual(candidates[0]["residue_screen"]["coordinate_mapping"][1]["candidate_position"], 1)
