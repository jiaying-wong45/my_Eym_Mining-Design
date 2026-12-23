"""Regression tests for CCI routing and local SSH authorization failures."""

from contextlib import contextmanager
import json
from hashlib import sha256
import os
from pathlib import Path
import subprocess
import sys
import tarfile
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import MagicMock, patch

from enzyme_miner import ezhit_remote, multichannel
from enzyme_miner.sources import write_json
from tools import cci_job, publish_job_results


class CciConnectionTests(unittest.TestCase):
    def test_publication_reuses_checkout_proxy_and_retries_a_reset_directly(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            output = root / "output"
            output.mkdir()
            (output / "results.json").write_text("{}", encoding="utf-8")
            job = root / "job"
            job.mkdir()
            network_calls = []

            def git(repo, *args, proxy=None, **options):
                command = "commit-tree" if "commit-tree" in args else args[0]
                if command in {"clone", "push", "ls-remote"}:
                    network_calls.append((command, proxy))
                if command == "clone" and proxy:
                    raise OSError("git clone: Recv failure: Connection was reset")
                if command == "config" and args[-1] == "remote.origin.proxy":
                    return "http://127.0.0.1:7897"
                return {"remote": publish_job_results.ORIGIN, "rev-parse": "base", "hash-object": "object",
                        "write-tree": "new-tree", "config": "author", "commit-tree": "new-commit",
                        "ls-remote": "new-commit\trefs/heads/main"}.get(command, "")

            with patch.object(publish_job_results, "git", side_effect=git):
                result = publish_job_results.publish_results(root, output, job, "example", {})
            self.assertEqual(result["commit"], "new-commit")
            self.assertEqual(network_calls, [("clone", "http://127.0.0.1:7897"), ("clone", ""),
                                             ("push", ""), ("ls-remote", "")])

    def test_ezhit_cci_resume_preserves_cross_library_score_inputs(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            bundle = root / "work"
            bundle.mkdir()
            profile = root / "profile.json"
            profile.write_text(json.dumps({"python": "/python", "model": "/model", "weight_cache": "/weights"}))
            library, query = root / "library.json.gz", root / "query.json"
            archive = root / "fixed"
            log = bundle / "inference.log"
            with patch.object(ezhit_remote, "ROOT", root), patch.object(ezhit_remote.subprocess, "Popen") as launch:
                worker = launch.return_value.__enter__.return_value
                worker.wait.return_value = 0
                self.assertEqual(ezhit_remote.run_cci(profile, bundle, library, query, log, reuse_full=archive)[0], 0)
                manifest_path = bundle / "cci_job.json"
                original = manifest_path.read_bytes()
                manifest = json.loads(original)
                self.assertEqual(manifest["remote"][-2:], ["--reuse-full", "fixed"])
                self.assertIn("fixed/scores.sqlite3", manifest["inputs"])
                self.assertIn("cross_library_reuse.json", manifest["publish"]["files"])
                with self.assertRaisesRegex(ValueError, "original scoring and reuse inputs"):
                    ezhit_remote.run_cci(profile, bundle, library, query, log, reuse_full=root / "different")
                self.assertEqual(manifest_path.read_bytes(), original)
                launch.assert_called_once()

    def test_unexpanded_alias_never_starts_local_job(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            spec = self.write_spec(root)
            args = ["cci_job", str(spec), "--project", str(root), "--local-after-notice"]
            settings = subprocess.CompletedProcess([], 0, stdout=f"hostname {cci_job.HOST}\n")
            with (patch.object(sys, "argv", args), patch.object(cci_job.subprocess, "run", return_value=settings),
                  patch.object(cci_job, "ssh") as ssh, patch.object(cci_job, "run") as launch):
                with self.assertRaisesRegex(cci_job.LocalSSHError, "did not load"):
                    cci_job.main()
            ssh.assert_not_called()
            launch.assert_not_called()
            self.assertEqual(list((root / ".cci-jobs").glob("*/route.json")), [])

    def test_managed_job_never_starts_cpu_for_ssh_configuration_or_key_failure(self):
        alias_error = cci_job.LocalSSHError("OpenSSH did not load the configured alias")
        key_error = subprocess.CalledProcessError(255, "ssh", stderr="Permission denied (publickey)")
        for config_failure, ssh_failure in ((alias_error, None), (None, key_error)):
            with self.subTest(config_failure=config_failure), TemporaryDirectory() as directory:
                root = Path(directory)
                spec = self.write_spec(root, resume_local=True)
                argv = ["cci_job", str(spec), "--project", str(root)]
                with (patch.object(cci_job, "require_ssh_alias", side_effect=config_failure) as check,
                      patch.object(cci_job, "ssh", side_effect=ssh_failure),
                      patch.object(cci_job, "process_local") as cpu, patch.object(cci_job, "prepare") as upload):
                    with patch.object(sys, "argv", argv), self.assertRaises(cci_job.LocalSSHError):
                        cci_job.main()
                    cpu.assert_not_called()
                    self.assertEqual(list((root / ".cci-jobs").glob("*/route.json")), [])
                    with patch.object(sys, "argv", [*argv, "--local-after-notice"]), self.assertRaises(cci_job.LocalSSHError):
                        cci_job.main()
                    cpu.assert_not_called()
                    upload.assert_not_called()
                    self.assertEqual(check.call_count, 2)

    def test_active_connection_prefers_remote_even_with_notified_fallback(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            spec = self.write_spec(root)
            args = ["cci_job", str(spec), "--project", str(root), "--local-after-notice"]
            settings = subprocess.CompletedProcess([], 0, stdout="hostname configured.example\n")
            with (patch.object(sys, "argv", args), patch.object(cci_job.subprocess, "run", return_value=settings),
                  patch.object(cci_job, "ssh", side_effect=["", "NVIDIA H100 80GB HBM3\n"]),
                  patch.object(cci_job, "prepare") as upload, patch.object(cci_job, "process_remote") as track,
                  patch.object(cci_job, "finish_publication"), patch.object(cci_job, "run") as launch):
                cci_job.main()
            upload.assert_called_once()
            track.assert_called_once()
            launch.assert_not_called()
            route, = (root / ".cci-jobs").glob("*/route.json")
            self.assertEqual(json.loads(route.read_text())["route"], "cci")

    def test_managed_ezhit_notifies_then_retries_the_same_manifest_when_ssh_unavailable(self):
        with TemporaryDirectory() as directory:
            root, bundle, profile = self.ezhit_paths(directory)
            events = []
            library, queries = root / "library.json", root / "queries.json"

            def launch(command, **kwargs):
                events.append(("launch", list(command)))
                worker = MagicMock()
                if "--local-after-notice" in command:
                    worker.stdout = ["CCI monitor URL: http://127.0.0.1:32100/\n",
                                     "Verified GitHub result: https://example.test/result\n"]
                    worker.wait.return_value = 0
                else:
                    worker.stdout = ["CCI_UNREACHABLE: Connection timed out\n"]
                    worker.wait.return_value = 1
                worker.__enter__.return_value = worker
                return worker

            def report(tool, status, **details):
                events.append((status, details))

            cpu = ["local-python", "--device", "cpu", "--output", str(bundle / "cci_result")]
            with patch.object(ezhit_remote, "ROOT", root), patch.object(ezhit_remote.subprocess, "Popen", side_effect=launch):
                code, result, _ = ezhit_remote.run_cci(profile, bundle, library, queries, bundle / "log", report,
                                                        local_command=cpu)
            self.assertEqual(code, 0)
            self.assertEqual(result, bundle / "cci_result")
            self.assertEqual([item[0] for item in events], ["task_identity", "launch", "cpu_fallback", "launch", "monitor"])
            self.assertIn("Connection timed out", events[2][1]["message"])
            self.assertEqual(events[3][1], [*events[1][1], "--local-after-notice"])
            spec = json.loads((bundle / "cci_job.json").read_text(encoding="utf-8"))
            self.assertEqual(spec["local"], cpu)
            self.assertIn("cuda:0", spec["remote"])
            self.assertEqual(json.loads((bundle / "launch_status.json").read_text())["status"], "published")

    def test_managed_ezhit_does_not_retry_authorization_error_from_existing_remote_route(self):
        with TemporaryDirectory() as directory:
            root, bundle, profile = self.ezhit_paths(directory)
            with patch.object(ezhit_remote, "ROOT", root), patch.object(ezhit_remote.subprocess, "Popen") as launch:
                worker = launch.return_value.__enter__.return_value
                worker.stdout = ["CCI_SSH_AUTHORIZATION_REQUIRED: Permission denied (publickey)\n"]
                worker.wait.return_value = 1
                code, _, _ = ezhit_remote.run_cci(profile, bundle, root / "library", root / "query", bundle / "log",
                                                  local_command=["local-python", "--device", "cpu"])
            self.assertEqual(code, 1)
            launch.assert_called_once()
            self.assertNotIn("--local-after-notice", launch.call_args.args[0])
            receipt = json.loads((bundle / "launch_status.json").read_text(encoding="utf-8"))
            self.assertEqual(receipt["status"], "compute_pending")
            self.assertIn("Start-Agent.cmd", receipt["reason"])

    def test_managed_cpu_resume_uses_original_route_even_if_output_exists(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            spec = self.write_spec(root, resume_local=True)
            (root / "result").mkdir()
            self.write_route(root, spec, "local")
            argv = ["cci_job", str(spec), "--project", str(root)]
            with (patch.object(sys, "argv", argv), patch.object(cci_job, "ssh") as ssh,
                  patch.object(cci_job, "process_local") as local):
                cci_job.main()
            local.assert_called_once()
            ssh.assert_not_called()

    def test_cpu_worker_reports_progress_and_only_publishes_after_completion(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            target, folder = root / "result", root / "job"
            target.mkdir()
            folder.mkdir()
            page = folder / "monitor.html"
            worker = (
                "import json, os\n"
                "from pathlib import Path\n"
                "Path(os.environ['CCI_PROGRESS_FILE']).write_text(json.dumps({'completed': 1, 'total': 1}))\n"
                "Path('result/status.json').write_text(json.dumps({'complete': True}))\n"
                "print('worker finished')\n"
            )
            spec = {"local": [sys.executable, "-c", worker], "resume_local": True}
            with patch.object(cci_job, "serve_monitor"), patch.object(cci_job, "finish_publication") as publish:
                cci_job.process_local(root, target, folder, "task", spec, page)
            state = json.loads((folder / "route.json").read_text(encoding="utf-8"))
            self.assertEqual(state["route"], "local")
            self.assertTrue(state["complete"])
            self.assertEqual(json.loads(state["monitor_view"]["progress"]), {"completed": 1, "total": 1})
            self.assertIn("worker finished", state["monitor_view"]["log"])
            publish.assert_called_once_with(root, target, folder, "task", spec, page)

    def test_memory_wait_is_visible_before_candidate_total_is_known(self):
        with TemporaryDirectory() as directory:
            page = Path(directory) / "monitor.html"
            cci_job.render_monitor(page, "正在使用本机 CPU 计算", gpu="本机 CPU",
                                   progress=json.dumps({"phase": "waiting_memory", "message": "正在读取候选库"}))
            markup = page.read_text(encoding="utf-8")
            self.assertIn('class="state">等待内存释放', markup)
            self.assertIn("正在读取候选库", markup)

    def test_cpu_retries_recognized_native_memory_exit_only_from_current_worker(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            launch = (
                "from pathlib import Path\n"
                "marker = Path('started')\n"
                "if not marker.exists():\n"
                "    marker.touch()\n"
                "    print('OpenBLAS error: Memory allocation still failed')\n"
                "    raise SystemExit(1)\n"
                "raise SystemExit(2)\n"
            )
            with (patch.object(cci_job, "serve_monitor"), patch.object(cci_job.time, "sleep") as pause,
                  patch.object(cci_job, "render_monitor", wraps=cci_job.render_monitor) as render):
                with cci_job.monitor_local_command(
                    [sys.executable, "-c", launch], cwd=root, page=root / "monitor.html",
                    progress=root / "progress.json", log=root / "local.log", memory_retry_output=root,
                ) as (code, _):
                    self.assertEqual(code, 2)
                    self.assertTrue(any(call.args[1] == "等待内存释放" for call in render.call_args_list))
            pause.assert_called_once_with(5)

    def test_legacy_cpu_fallback_serves_progress_without_managed_status_file(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            worker = (
                "import os\n"
                "from pathlib import Path\n"
                "Path(os.environ['CCI_PROGRESS_FILE']).write_text('{\"completed\": 2, \"total\": 2}')\n"
                "Path('result').mkdir()\n"
            )
            spec = self.write_spec(root, local=[sys.executable, "-c", worker])
            argv = ["cci_job", str(spec), "--project", str(root), "--local-after-notice"]
            timeout = subprocess.CalledProcessError(255, "ssh", stderr="Connection timed out")
            with (patch.object(sys, "argv", argv), patch.object(cci_job, "require_ssh_alias"),
                  patch.object(cci_job, "ssh", side_effect=timeout), patch.object(cci_job, "serve_monitor") as monitor,
                  patch.object(cci_job, "finish_publication") as publish):
                cci_job.main()
            receipt, = (root / ".cci-jobs").glob("*/route.json")
            state = json.loads(receipt.read_text(encoding="utf-8"))
            self.assertTrue(state["complete"])
            self.assertEqual(state["route"], "local")
            self.assertEqual(json.loads(state["monitor_view"]["progress"]), {"completed": 2, "total": 2})
            monitor.assert_called_once()
            publish.assert_called_once()

    def test_direct_local_ezhit_reports_and_saves_cpu_monitor(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            output = root / "output"
            output.mkdir()
            options = multichannel.agent_options(output, False)
            options.ezhit_python = Path(sys.executable)
            options.device = "cpu"
            options.report = MagicMock()
            worker = (
                "import os\n"
                "from pathlib import Path\n"
                "Path(os.environ['CCI_PROGRESS_FILE']).write_text('{\"completed\": 3, \"total\": 3}')\n"
                "Path('output/status.json').write_text('{\"complete\": true}')\n"
                "Path('output/resume_validation.json').write_text('{}')\n"
            )

            @contextmanager
            def serve(page, *, report_url, wait_for_final_view):
                self.assertIn('aria-label="等待进度数据"', page.read_text(encoding="utf-8"))
                self.assertTrue(wait_for_final_view)
                report_url("http://127.0.0.1:32100/")
                yield

            with (patch.object(multichannel, "ROOT", root), patch.object(cci_job, "serve_monitor", serve),
                  patch.object(multichannel, "local_ezhit_command", return_value=[sys.executable, "-c", worker])):
                code = multichannel.run_local_ezhit(options, root / "library", root / "query", output, output / "log")
            self.assertEqual(code, 0)
            options.report.assert_called_once_with("ezhit", "monitor", url="http://127.0.0.1:32100/")
            page = (output / "monitor.html").read_text(encoding="utf-8")
            self.assertIn("本机 CPU", page)
            self.assertIn("本机 EzHit 计算已完成", page)
            self.assertIn('value="3" max="3"', page)
            self.assertNotIn('http-equiv="refresh"', page)

    def test_submitted_remote_route_cannot_start_cpu_on_retry(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            spec = self.write_spec(root, resume_local=True)
            write_json(spec, {**json.loads(spec.read_text()), "resume_remote": True})
            self.write_route(root, spec, "cci")
            argv = ["cci_job", str(spec), "--project", str(root), "--local-after-notice"]
            with (patch.object(sys, "argv", argv), patch.object(cci_job, "require_ssh_alias") as check,
                  patch.object(cci_job, "process_local") as local, patch.object(cci_job, "process_remote") as remote,
                  patch.object(cci_job, "serve_monitor"), patch.object(cci_job, "finish_publication")):
                check.side_effect = cci_job.LocalSSHError("OpenSSH did not load the configured alias")
                with self.assertRaises(cci_job.LocalSSHError):
                    cci_job.main()
                local.assert_not_called()
                remote.assert_not_called()
                check.side_effect = None
                cci_job.main()
            remote.assert_called_once()
            self.assertTrue(remote.call_args.kwargs["resume"])
            local.assert_not_called()

    def test_interactive_ezhit_cache_miss_runs_launcher_then_reads_verified_scores(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            options = multichannel.agent_options(root / "output", False)
            self.assertTrue(options.search_only)
            self.assertTrue(options.infer_missing_ezhit)
            options.score_cache = root / "cache"
            options.ezhit = root / "model"
            library = {"proteins": {"sample": {}}}

            def launch(profile, bundle, lib_path, query_path, log, report, *, local_command):
                target = bundle / "cci_result"
                self.assertEqual(local_command[local_command.index("--device") + 1], "cpu")
                self.assertEqual(local_command[local_command.index("--output") + 1], str(target))
                self.assertEqual(json.loads(query_path.read_text(encoding="utf-8"))[0]["id"], "test")
                write_json(target / "status.json", {"complete": True, "full_length_scored": 1, "failed": 0,
                                                     "config": {"device": "cuda:0"}})
                write_json(target / "resume_validation.json", {})
                (target / "scores.sqlite3").touch()
                write_json(bundle / "cci_job.json", {"output": str(target)})
                write_json(bundle / "launch_status.json", {"status": "published"})
                return 0, target, bundle / "monitor.html"

            query = {"id": "test", "reaction_smiles": "CCO>>CC=O"}
            with (patch.dict(os.environ, {"ENZYME_MINER_EZHIT_CACHE_ONLY": "0"}),
                  patch.object(ezhit_remote, "configured_profile", return_value=root / "profile"),
                  patch.object(ezhit_remote, "run_cci", side_effect=launch) as run,
                  patch("enzyme_miner.mining_ezhit_cache.reuse_full_scores",
                        return_value={"evaluated": 1, "complete": True}) as validate):
                first = multichannel.score_new_reaction(options, library, root / "lib", "unique-test-input", query,
                                                        root / "output", 0.5)
                second = multichannel.score_new_reaction(options, library, root / "lib", "unique-test-input", query,
                                                         root / "output", 0.5)
                run.assert_called_once()
                receipt, = options.score_cache.glob("*/launch_status.json")
                receipt.unlink()
                recovered = multichannel.score_new_reaction(options, library, root / "lib", "unique-test-input", query,
                                                             root / "output", 0.5)
            self.assertEqual(first["device"], "cuda:0")
            self.assertTrue(first["prediction_executed"])
            self.assertEqual(second["device"], "cuda:0")
            self.assertEqual(recovered["predictions_computed_this_run"], 0)
            self.assertEqual(run.call_count, 2)
            self.assertEqual(validate.call_count, 3)

    def test_below_threshold_lead_respects_the_requested_species(self):
        with TemporaryDirectory() as directory:
            output = Path(directory)
            write_json(output / "scores.json", {"a": {"probability": 0.4}, "b": {"probability": 0.3}})
            proteins = {"a": {"sequence_id": "a", "records": [{"organism": "other species"}]},
                        "b": {"sequence_id": "b", "records": [{"organism": "selected species"}]}}
            original = {"evaluated": 2, "candidates": []}
            result = multichannel.keep_best_unconfirmed_ezhit(original, {"proteins": proteins}, output, "selected species")
            lead, = result["candidates"]
            self.assertEqual(lead["sequence_id"], "b")
            self.assertTrue(lead["evidence"]["below_minimum_probability"])
            self.assertEqual(result["exploratory_candidate_count"], 1)

    def test_ssh_key_error_is_distinct_from_transport_timeout(self):
        for reason in ("Permission denied (publickey).", "Host key verification failed."):
            with self.subTest(reason=reason), self.assertRaises(cci_job.LocalSSHError):
                cci_job.connection_error(subprocess.CalledProcessError(255, "ssh", stderr=reason))
        error = subprocess.CalledProcessError(255, "ssh", stderr="Connection timed out")
        self.assertEqual(cci_job.connection_error(error), "Connection timed out")

    def test_configured_proxy_can_route_alias(self):
        settings = subprocess.CompletedProcess([], 0, stdout=f"hostname {cci_job.HOST}\nproxyjump bastion\n")
        with patch.object(cci_job.subprocess, "run", return_value=settings):
            cci_job.require_ssh_alias(cci_job.HOST)

    def test_result_extraction_does_not_duplicate_a_long_output_prefix(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / "remote_result"
            source.mkdir()
            (source / "status.json").write_text('{"complete": true}', encoding="utf-8")
            prefix = f"data/{'r' * 80}/{'s' * 70}/cci_result"
            package = root / "result.tar.gz"
            with tarfile.open(package, "w:gz") as archive:
                archive.add(source, arcname=prefix)
            target = root / ("t" * 105) / "cci_result"
            cci_job.extract_result(package, prefix, target)
            self.assertEqual((target / "status.json").read_bytes(), (source / "status.json").read_bytes())

    @staticmethod
    def write_spec(root, **options):
        spec = root / "job.json"
        spec.write_text(json.dumps({"output": "result", "local": ["cpu"], "remote": ["gpu"], **options}),
                        encoding="utf-8")
        return spec

    @staticmethod
    def write_route(root, spec, route):
        signature = [json.loads(spec.read_text()), cci_job.HOST, []]
        task = sha256(json.dumps(signature, sort_keys=True).encode()).hexdigest()
        folder = root / ".cci-jobs" / task
        folder.mkdir(parents=True)
        cci_job.save_state(folder, route=route, complete=False)

    @staticmethod
    def ezhit_paths(directory):
        root = Path(directory)
        bundle = root / "work"
        bundle.mkdir()
        profile = root / "profile.json"
        profile.write_text(json.dumps({"python": "/python", "model": "/model", "weight_cache": "/weights"}))
        return root, bundle, profile
