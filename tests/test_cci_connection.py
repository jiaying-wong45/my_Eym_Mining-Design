"""Regression tests for CCI routing and local SSH authorization failures."""

import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from tools import cci_job


class CciConnectionTests(unittest.TestCase):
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

    @staticmethod
    def write_spec(root):
        spec = root / "job.json"
        spec.write_text(json.dumps({"output": "result", "local": ["cpu"], "remote": ["gpu"]}), encoding="utf-8")
        return spec
