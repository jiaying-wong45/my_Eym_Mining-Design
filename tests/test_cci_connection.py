"""Regression tests for CCI routing and local SSH authorization failures."""

import json
from pathlib import Path
import subprocess
import sys
import tarfile
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from enzyme_miner import ezhit_remote
from tools import cci_job


class CciConnectionTests(unittest.TestCase):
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
    def write_spec(root):
        spec = root / "job.json"
        spec.write_text(json.dumps({"output": "result", "local": ["cpu"], "remote": ["gpu"]}), encoding="utf-8")
        return spec
