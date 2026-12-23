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
from enzyme_miner.multichannel import REFERENCE_EVIDENCE_VERSION
from enzyme_miner.structures import StructureSearch
from enzyme_miner.sources import write_json


class WorkbenchCheckpointTests(unittest.TestCase):
    def test_stop_preserves_or_discards_only_the_selected_tasks_checkpoints(self):
        for keep_progress in (True, False):
            with self.subTest(keep_progress=keep_progress), tempfile.TemporaryDirectory() as directory:
                root = Path(directory)
                with (patch.object(history, "HISTORY_DB", root / "history.sqlite3"),
                      patch.object(workbench_tasks, "TASKS", root / "tasks"),
                      patch.object(workbench_tasks.subprocess, "Popen")):
                    run_id = workbench_tasks.submit_task("owner", {"request": "fixture"})
                    state = workbench_tasks.task_status(run_id)
                    ticket = state["ticket"]
                    checkpoint = Checkpoints(Path(state["artifact_directory"]))
                    other = Checkpoints(workbench_tasks.TASKS / "shared")
                    other.save("fixture", "shared reference")

                    def execute(**options):
                        checkpoint.save("fixture", "saved stage")
                        if not keep_progress:
                            nested = checkpoint.section("batches").section("x" * 100).section("y" * 50)
                            nested.save("fixture", "deep stage")
                        self.assertFalse(workbench_tasks.request_task_stop("other", run_id, ticket=ticket,
                                                                          keep_progress=keep_progress))
                        self.assertFalse(workbench_tasks.request_task_stop("owner", run_id, ticket="0" * 32,
                                                                          keep_progress=keep_progress))
                        self.assertTrue(workbench_tasks.request_task_stop("owner", run_id, ticket=ticket,
                                                                         keep_progress=keep_progress))
                        self.assertEqual(workbench_tasks.task_status(run_id)["status"], "stopping")
                        options["emit"]({"tool": "run_progress", "status": "working", "progress": 10,
                                         "message": "fixture"})
                        self.fail("A stopped search continued running")

                    with patch("enzyme_miner.agent.execute", side_effect=execute):
                        workbench_tasks.run_task(run_id, ticket)

                    self.assertEqual(workbench_tasks.task_status(run_id)["status"],
                                     "paused" if keep_progress else "cancelled")
                    self.assertEqual(checkpoint.load("fixture"), "saved stage" if keep_progress else None)
                    self.assertEqual(other.load("fixture"), "shared reference")
                    self.assertIsNone(history.load_search("owner", run_id)["result"])
                    if keep_progress:
                        self.assertTrue(workbench_tasks.start_task("owner", run_id))
                        self.assertNotEqual(workbench_tasks.task_status(run_id)["ticket"], ticket)
                    else:
                        with self.assertRaisesRegex(ValueError, "已放弃"):
                            workbench_tasks.start_task("owner", run_id)

    def test_legacy_windows_cpu_stop_only_targets_the_matching_monitor(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            with (patch.object(history, "HISTORY_DB", root / "history.sqlite3"),
                  patch.object(workbench_tasks, "ROOT", root),
                  patch.object(workbench_tasks, "TASKS", root / "tasks"),
                  patch.object(workbench_tasks.subprocess, "Popen")):
                run_id = workbench_tasks.submit_task("owner", {"request": "fixture"})
                state = workbench_tasks.task_status(run_id)
                job_id = "f" * 64
                bundle = root / "data" / "agent_multichannel" / "ezhit_checkpoints" / ("a" * 64)
                output = bundle / "cci_result"
                output.mkdir(parents=True)
                manifest = bundle / "cci_job.json"
                write_json(manifest, {"output": output.relative_to(root).as_posix()})
                write_json(root / ".cci-jobs" / job_id / "route.json", {"route": "local", "complete": False})
                live = bundle / "live_monitor.json"
                write_json(live, {"url": "http://127.0.0.1:60002/"})
                state.update(status="running", stop_control=False, cci_task_id=job_id,
                             monitor_url="http://127.0.0.1:60001/",
                             cci_manifest=manifest.relative_to(root).as_posix().replace("/", "\\"))
                write_json(workbench_tasks.task_directory(run_id) / "status.json", state)
                with self.assertRaisesRegex(ValueError, "旧版工作台"):
                    workbench_tasks.request_task_stop("owner", run_id, ticket=state["ticket"], keep_progress=True)
                marker = output / "request_stop"
                self.assertFalse(marker.exists())
                write_json(live, {"url": state["monitor_url"]})
                self.assertTrue(workbench_tasks.request_task_stop("owner", run_id, ticket=state["ticket"],
                                                                  keep_progress=True))
                self.assertTrue(marker.is_file())
                self.assertEqual(workbench_tasks.task_status(run_id)["status"], "paused")
                self.assertFalse(marker.exists())

    def test_saved_literature_submission_updates_only_selected_evidence(self):
        options = {"request": "maltodextrin → glucose-1-phosphate"}
        reaction = {"equation": options["request"]}
        example = {"accession": "TESTPROT", "sequence": "AKDT", "name": "Example phosphorylase"}
        paper = {"doi": "10.1234/model", "title": "Catalysis by the example phosphorylase",
                 "accession": "TESTPROT", "status": "unavailable", "source": ""}
        unrelated = {**paper, "doi": "10.1234/other", "title": "A separate paper"}
        literature = {"references": [], "paper_review": [paper, unrelated]}
        supplied = (f"{paper['title']}\nTESTPROT converts maltodextrin to glucose-1-phosphate. "
                    "The measurements were repeated to confirm the product identity.")
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            with (patch.object(history, "HISTORY_DB", root / "history.sqlite3"),
                  patch.object(workbench_tasks, "TASKS", root / "tasks"),
                  patch.object(workbench_tasks, "ROOT", root),
                  patch.object(workbench_tasks.subprocess, "Popen"),
                  patch("enzyme_miner.agent.execute", side_effect=AssertionError("Retrieval must not run again"))):
                run_id = history.save_search("owner", options, started=datetime.now(history.SHANGHAI))
                workbench_tasks.start_task("owner", run_id, options=options)
                state = workbench_tasks.task_status(run_id)
                output = Path(state["artifact_directory"]) / "mining_fixture"
                Checkpoints(output).save("reference_evidence", [None, reaction, [example], "database", literature, False],
                                         identity=REFERENCE_EVIDENCE_VERSION)
                result = {"workflow": "multichannel", "target_reaction": options["request"],
                          "multichannel": {"run_id": "mining", "artifact_directory": output.relative_to(root).as_posix(),
                                           "screening": {"literature": literature, "statuses": {"eligible": 1}},
                                           "overall_ranking": {"ranking": [{"rank": 1}]}}}
                history.finish_search(run_id, result=result)
                updated = workbench_tasks.recheck_saved_literature("owner", run_id, "mining", "doi:10.1234/model",
                                                                  text=supplied)
                self.assertEqual(history.load_search("owner", run_id)["result"], updated)
                reviews = updated["multichannel"]["screening"].pop("literature_recheck")["literature"]["paper_review"]
                self.assertEqual(reviews[0]["provider"], "用户提交")
                self.assertEqual(reviews[0]["status"], "site_missing")
                self.assertEqual(reviews[1], unrelated)
                self.assertEqual(updated, result)

    def test_structure_retry_reuses_predictions_and_updates_the_same_saved_task(self):
        options = {"request": "reaction fixture"}
        candidate = {"sequence_id": "seq", "accession": "candidate", "performance": {"tm": 53.0}}
        example = {"accession": "reference", "sequence": "ABC"}
        ranking = {"ranking": [{"rank": 1, "sequence_id": "seq"}]}

        def compare(rows, examples, step, weights, **kwargs):
            self.assertEqual(examples, [example])
            self.assertEqual(rows[0]["performance"], candidate["performance"])
            self.assertTrue(kwargs["structure_lookup_online"])
            rows[0]["structure_alignment"] = {"tm_score": 0.4}
            return rows, {"status": "no_eligible_alignment", "statuses": {"below_threshold": 1}}

        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            with (patch.object(history, "HISTORY_DB", root / "history.sqlite3"),
                  patch.object(workbench_tasks, "TASKS", root / "tasks"),
                  patch.object(workbench_tasks, "ROOT", root),
                  patch.object(workbench_tasks.subprocess, "Popen"),
                  patch("enzyme_miner.agent.execute", side_effect=AssertionError("retrieval already complete")),
                  patch("enzyme_miner.mining_evaluation.screen_candidates", side_effect=compare),
                  patch("enzyme_miner.mining_evaluation.integrated_rank", return_value=ranking)):
                run_id = history.save_search("owner", options, started=datetime.now(history.SHANGHAI))
                workbench_tasks.start_task("owner", run_id, options=options)
                state = workbench_tasks.task_status(run_id)
                output = Path(state["artifact_directory"]) / "mining_fixture"
                Checkpoints(output).save("reference_evidence", [None, None, [example], "database", {}, False],
                                         identity=REFERENCE_EVIDENCE_VERSION)
                result = {"workflow": "multichannel", "steps": [{"candidates": [candidate]}],
                          "candidate_pool": {"reaction": [candidate]},
                          "multichannel": {"artifact_directory": str(output.relative_to(root)), "union": [candidate],
                                           "r7_ranking": ranking, "property_prediction": {"status": "complete"},
                                           "screening": {"status": "no_reference_structure"}}}
                history.finish_search(run_id, result=result)
                state["status"] = "structure_pending"
                workbench_tasks.write_json(workbench_tasks.task_directory(run_id) / "status.json", state)
                self.assertTrue(workbench_tasks.start_structure_retry("owner", run_id))
                self.assertFalse(workbench_tasks.start_structure_retry("owner", run_id))
                workbench_tasks.run_task(run_id, workbench_tasks.task_status(run_id)["ticket"])
                saved = history.load_search("owner", run_id)["result"]
                self.assertEqual(saved["multichannel"]["property_prediction"], {"status": "complete"})
                changed = saved["candidate_pool"]["reaction"][0]
                self.assertEqual(changed["performance"], candidate["performance"])
                self.assertEqual(changed["structure_alignment"], {"tm_score": 0.4})
                self.assertEqual(workbench_tasks.task_status(run_id)["status"], "completed")

    def test_deep_prediction_batch_checkpoint_is_atomic_on_windows(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            deep = root / ("x" * (244 - len(str(root)) - 1))
            checkpoint = Checkpoints(deep)
            self.assertGreaterEqual(len(str(deep / "batch_1.sha256.json")), 260)
            try:
                checkpoint.save("batch_1", [[0, 1.0, None]])
                self.assertEqual(checkpoint.load("batch_1"), [[0, 1.0, None]])
                self.assertEqual(sorted(path.name for path in deep.iterdir()), ["batch_1.json", "batch_1.sha256.json"])
            finally:
                checkpoint._path("batch_1").with_suffix(".sha256.json").unlink(missing_ok=True)

    def test_progress_can_be_saved_while_a_windows_reader_releases_the_file(self):
        from enzyme_miner import sources

        replace = sources.os.replace
        sharing_violation = PermissionError("status is open in a reader")
        sharing_violation.winerror = 32
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "status.json"
            def retry(source, destination):
                if atomic.call_count == 1:
                    raise sharing_violation
                replace(source, destination)

            with patch.object(sources.os, "replace", side_effect=retry) as atomic:
                sources.write_json(path, {"completed": 1})
                self.assertEqual(atomic.call_count, 2)
            self.assertEqual(workbench_tasks.read_task_file(path), {"completed": 1})

    def test_completion_estimate_uses_measured_progress_and_comparable_runs(self):
        count = {"total": 100, "completed": 0, "started": 100, "updated": 100}
        comparable = {"total": 100, "started": 5, "finished": 105, "remaining": 50}
        unrelated = {"total": 1000, "started": 0, "finished": 70, "remaining": 500}
        self.assertEqual(workbench_tasks.estimate_completion(count, 110, [unrelated]), (None, None))
        self.assertEqual(workbench_tasks.estimate_completion(count, 110, [comparable]), (200, 250))
        self.assertEqual(workbench_tasks.estimate_completion(count, 225, [comparable]), (None, None))
        count.update(completed=25, updated=125)
        self.assertEqual(workbench_tasks.estimate_completion(count, 125, []), (200, None))
        self.assertEqual(workbench_tasks.estimate_completion(count, 125, [comparable, unrelated]), (200, 250))
        self.assertEqual(workbench_tasks.estimate_completion(count, 150, [comparable]), (300, 350))
        count["initial_completed"] = 20
        self.assertEqual(workbench_tasks.estimate_completion(count, 125, []), (500, None))

    def test_candidate_lookup_reports_cached_and_newly_checked_rows(self):
        search = StructureSearch(False)
        proteins = [{"accession": accession, "sequence": "A"} for accession in ("cached", "second", "third")]
        search.models["cached"] = None
        search.sequences["cached"] = "A"
        reports = []
        with patch("enzyme_miner.structures.find_coordinates", return_value=None) as lookup:
            search.find(proteins, report=lambda *event: reports.append(event))
        self.assertEqual(lookup.call_count, 2)
        self.assertEqual([(done, total) for _, done, total in reports], [(1, 3), (2, 3), (3, 3)])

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
                log = workbench_tasks.task_directory(run_id) / "worker.log"
                self.assertEqual(processes[-1].wait(timeout=25), 0, log.read_text(encoding="utf-8", errors="replace"))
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
            reports = []
            search.progress = lambda _, done, total: reports.append((done, total))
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
                reports.clear()
                search.align(candidates, [reference])
            self.assertEqual(calls["candidate_16"], 2)
            self.assertEqual(calls["candidate_0"], 1)
            self.assertEqual(reports, [(0, 17), (16, 17), (17, 17)])
            self.assertEqual(candidates[0]["residue_screen"]["coordinate_mapping"][1]["candidate_position"], 1)
