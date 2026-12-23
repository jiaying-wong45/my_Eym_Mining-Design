import json
from contextlib import closing, nullcontext
from hashlib import sha256
from pathlib import Path
import sqlite3
import subprocess
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from tools import cci_job, ezhit_dispatch, ezhit_gpu_config


CONTRACT = {"torch": "2.15.0", "transformers": "4.57.6", "queries": [{"id": "reaction"}]}


def write_scores(path, values):
    path.parent.mkdir(parents=True, exist_ok=True)
    with closing(sqlite3.connect(path)) as db, db:
        db.executescript("CREATE TABLE config(digest TEXT, json TEXT); "
                         "CREATE TABLE scores(sequence TEXT PRIMARY KEY, digest TEXT, json TEXT);")
        contract = json.dumps(CONTRACT)
        db.execute("INSERT INTO config VALUES (?, ?)", (sha256(contract.encode()).hexdigest(), contract))
        db.executemany("INSERT INTO scores VALUES (?, ?, ?)",
                       ((sequence, sha256(record.encode()).hexdigest(), record) for sequence, record in values))


class PortableEzHitTests(unittest.TestCase):
    def test_profile_accepts_console_command_but_rejects_arbitrary_ssh_options(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            profile = ezhit_gpu_config.save_profile(root, "ssh -p 11752 root@connect.example.com")
            self.assertEqual(profile["host"], "connect.example.com")
            self.assertEqual(profile["port"], 11752)
            self.assertEqual(ezhit_gpu_config.read_profile(root), profile)
            for bad in ("ssh -p 99999 root@example.com", "ssh -o ProxyCommand=evil root@example.com",
                        "ssh -p 11752 root@host;command", "ssh root@"):
                with self.subTest(command=bad), self.assertRaises(ValueError):
                    ezhit_gpu_config.parse_login(bad)

    def test_checkpoint_preserves_committed_wal_rows_and_rejects_rollback(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            source, snapshot = root / "source.sqlite3", root / "resume.sqlite3"
            write_scores(source, [("first", "original")])
            with closing(sqlite3.connect(source)) as db:
                db.execute("PRAGMA journal_mode=WAL")
                with db:
                    db.execute("INSERT INTO scores VALUES ('second', ?, 'new')", (sha256(b"new").hexdigest(),))
                ezhit_dispatch.snapshot_local(source, snapshot)
            self.assertEqual(ezhit_dispatch.check_snapshot(snapshot), 2)
            older = root / "older.sqlite3"
            write_scores(older, [("first", "original")])
            ezhit_dispatch.snapshot_local(older, snapshot, allow_older=True)
            self.assertEqual(ezhit_dispatch.check_snapshot(snapshot), 2)
            altered = root / "altered.sqlite3"
            write_scores(altered, [("first", "changed"), ("second", "new")])
            with self.assertRaisesRegex(ValueError, "旧分数被改动"):
                ezhit_dispatch.snapshot_local(altered, snapshot)

    def fixture(self, root):
        folder = root / ".job"
        folder.mkdir()
        target = root / "result"
        page = root / "monitor.html"
        spec = {"output": "result", "local": ["cpu"], "remote": [
            "env", "PYTHONPATH=.", "/cci/python", "-u", "-m", "enzyme_miner.ezhit_full_worker",
            "--model", "/cci/model", "--weight-cache", "/cci/fp32",
        ]}
        args = SimpleNamespace(spec=root / "cci_job.json", host=cci_job.HOST, local_after_notice=False)
        return spec, args, folder, target, page

    def returned_result(self, folder, values):
        folder.mkdir()
        write_scores(folder / ezhit_dispatch.SCORES, values)
        (folder / "status.json").write_text(json.dumps(
            {"complete": True, "database_complete": True, "pending": 0, "failed": 0, "proteins": len(values),
             "full_length_scored": len(values)}), encoding="utf-8")
        (folder / "resume_validation.json").write_text(json.dumps(
            {"sqlite_integrity_check": "ok", "sqlite_backup_sha256": cci_job.digest(folder / ezhit_dispatch.SCORES)}),
            encoding="utf-8")

    def test_cpu_checkpoint_continues_on_autodl_and_keeps_the_same_task(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            spec, args, folder, target, page = self.fixture(root)
            write_scores(target / ezhit_dispatch.SCORES, [("first", "original")])
            ezhit_gpu_config.save_profile(root, "ssh -p 11752 root@connect.example.com")

            def remote(host, path, work, output, returned, monitor, **options):
                self.assertEqual(host, "connect.example.com")
                self.assertIn("Port=11752", cci_job.OPTIONS)
                self.assertTrue(path.endswith("/same-task"))
                self.returned_result(returned, [("first", "original"), ("second", "new")])
                options["finalize"](returned, "archive-sha256", {})
                return "0", {}

            with (patch.object(cci_job, "preflight_connection_failure", side_effect=["SSH timeout", None]),
                  patch.object(cci_job, "available_gpu", return_value="RTX 5090"),
                  patch.object(cci_job, "ssh"), patch.object(cci_job, "prepare") as prepare,
                  patch.object(cci_job, "serve_monitor", return_value=nullcontext()),
                  patch.object(cci_job, "process_remote", side_effect=remote),
                  patch.object(cci_job, "finish_publication") as publish):
                ezhit_dispatch.dispatch(cci_job, args, root, spec, "same-task", folder, target, [], page,
                                       {"route": "local"})
            self.assertEqual(prepare.call_args.args[3][0][0], "result/scores.sqlite3")
            self.assertIn("/root/autodl-fs/ezhit-runtime/runtime/bin/python", prepare.call_args.args[4])
            self.assertEqual(ezhit_dispatch.check_snapshot(target / "scores.sqlite3"), 2)
            self.assertEqual(ezhit_dispatch.check_snapshot(folder / "previous-output" / "scores.sqlite3"), 1)
            self.assertEqual(publish.call_args.args[3], "same-task")

    def test_active_remote_connection_loss_never_launches_another_worker(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            spec, args, folder, target, page = self.fixture(root)
            args.local_after_notice = True
            ssh_failure = subprocess.TimeoutExpired("ssh", 8)
            with (patch.object(cci_job, "ssh", side_effect=ssh_failure),
                  patch.object(cci_job, "serve_monitor", return_value=nullcontext()),
                  patch.object(cci_job, "preflight_connection_failure") as new_route,
                  patch.object(cci_job.time, "sleep", side_effect=KeyboardInterrupt),
                  self.assertRaises(KeyboardInterrupt)):
                ezhit_dispatch.dispatch(cci_job, args, root, spec, "same-task", folder, target, [], page,
                                       {"route": "cci"})
            new_route.assert_not_called()
            self.assertFalse(target.exists())

    def test_confirmed_retired_host_switches_to_new_instance_from_checkpoint(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            spec, args, folder, target, page = self.fixture(root)
            write_scores(folder / "resume.sqlite3", [("first", "original")])
            old = {**ezhit_gpu_config.validate_profile({"host": "same.example.com", "port": 1111}), "provider": "AutoDL"}
            ezhit_gpu_config.save_profile(root, "ssh -p 2222 same.example.com")
            state = {"route": "autodl", "endpoint": old, "remote": "/old/same-task"}
            (root / "retired_gpu.json").write_text(json.dumps(
                {"host": old["host"], "remote": state["remote"]}), encoding="utf-8")

            def remote(host, where, work, output, returned, monitor, **options):
                if options["released"]():
                    return "retired", {"log": ""}
                self.assertEqual(host, "same.example.com")
                self.assertIn("Port=2222", cci_job.OPTIONS)
                self.assertIn("same-task-", where)
                self.returned_result(returned, [("first", "original"), ("second", "new")])
                options["finalize"](returned, "archive-sha256", {})
                return "0", {}

            with (patch.object(cci_job, "preflight_connection_failure", side_effect=["CCI timeout", None]),
                  patch.object(cci_job, "available_gpu", return_value="GPU"),
                  patch.object(cci_job, "ssh"), patch.object(cci_job, "prepare"),
                  patch.object(cci_job, "serve_monitor", return_value=nullcontext()),
                  patch.object(cci_job, "process_remote", side_effect=remote),
                  patch.object(cci_job, "finish_publication")):
                ezhit_dispatch.dispatch(cci_job, args, root, spec, "same-task", folder, target, [], page, state)
            self.assertFalse((root / "retired_gpu.json").exists())
            self.assertEqual(ezhit_dispatch.check_snapshot(target / "scores.sqlite3"), 2)

    def test_remote_stop_tracks_the_same_worker_and_saves_its_last_snapshot(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            spec, args, folder, target, page = self.fixture(root)
            state = {"route": "cci", "endpoint": {"provider": "CCI", "host": cci_job.HOST},
                     "remote": "/private/jobs/same-task"}
            snapshots = []

            def remote(host, path, job_folder, output, returned, monitor, **options):
                self.assertEqual(path, state["remote"])
                self.assertTrue(options["stop_requested"]())
                poll = options["on_poll"]
                poll("disconnected", {})
                ssh.assert_not_called()
                poll("running", {})
                poll("running", {})
                poll("0", {})

            with (patch.object(cci_job, "workbench_stop_requested", return_value=True),
                  patch.object(cci_job, "ssh") as ssh,
                  patch.object(cci_job, "serve_monitor", return_value=nullcontext()),
                  patch.object(cci_job, "process_remote", side_effect=remote),
                  patch.object(ezhit_dispatch, "snapshot_remote", side_effect=lambda *args: snapshots.append(args)),
                  patch.object(ezhit_dispatch, "run_cpu") as cpu, self.assertRaises(cci_job.JobStopped)):
                ezhit_dispatch.dispatch(cci_job, args, root, spec, "same-task", folder, target, [], page, state)
            ssh.assert_called_once()
            self.assertIn("work/result/request_stop", ssh.call_args.args[1])
            self.assertEqual(len(snapshots), 1)
            self.assertEqual(json.loads((folder / "route.json").read_text())["route"], "ready")
            cpu.assert_not_called()

    def test_primary_ssh_authorization_failure_does_not_change_backend(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            spec, args, folder, target, page = self.fixture(root)
            args.local_after_notice = True
            ezhit_gpu_config.save_profile(root, "ssh -p 11752 root@connect.example.com")
            error = cci_job.LocalSSHError("OpenSSH did not load the configured alias")
            with (patch.object(cci_job, "require_ssh_alias", side_effect=error) as check,
                  patch.object(cci_job, "ssh") as ssh, patch.object(ezhit_dispatch, "run_cpu") as cpu,
                  self.assertRaisesRegex(cci_job.LocalSSHError, "did not load")):
                ezhit_dispatch.dispatch(cci_job, args, root, spec, "same-task", folder, target, [], page, {})
            check.assert_called_once_with(cci_job.HOST)
            ssh.assert_not_called()
            cpu.assert_not_called()
            self.assertFalse((folder / "route.json").exists())

    def test_failed_cpu_waits_with_a_score_snapshot_and_never_publishes(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            spec, args, folder, target, page = self.fixture(root)
            write_scores(target / "scores.sqlite3", [("first", "original")])
            args.local_after_notice = True
            with (patch.object(cci_job, "preflight_connection_failure", return_value="SSH timeout"),
                  patch.object(cci_job, "monitor_local_command", return_value=nullcontext((1, {}))),
                  patch.object(cci_job, "finish_publication") as publish, self.assertRaises(SystemExit)):
                ezhit_dispatch.dispatch(cci_job, args, root, spec, "same-task", folder, target, [], page, {})
            publish.assert_not_called()
            self.assertEqual(ezhit_dispatch.check_snapshot(folder / "resume.sqlite3"), 1)


if __name__ == "__main__":
    unittest.main()
