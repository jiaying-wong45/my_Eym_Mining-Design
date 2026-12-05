from contextlib import nullcontext
from hashlib import md5
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from tools import download_pfam_ranges, scan_pfam_release


class PfamReleaseTransferTests(unittest.TestCase):
    def test_retries_missing_ranges_without_restarting_finished_ranges(self):
        payload = b"complete pinned archive"
        attempts = {}

        def transfer(folder, number, start, stop, proxy):
            attempts[number] = attempts.get(number, 0) + 1
            if number == 1 and attempts[number] == 1:
                raise OSError("temporary network outage")
            result = folder / f"{number:04d}.chunk"
            result.write_bytes(payload[start:stop + 1])
            return result

        with TemporaryDirectory() as directory, patch.multiple(
            download_pfam_ranges, TOTAL=len(payload), CHUNK=10, PFAM_MD5=md5(payload).hexdigest(),
            fetch_chunk=transfer, https_proxy=lambda: None, render_monitor=lambda *args, **kwargs: None,
            serve_monitor=lambda path: nullcontext(), sleep=lambda seconds: None,
        ):
            output = Path(directory)
            archive = download_pfam_ranges.fetch(output, output / "monitor.html", 1)
            self.assertEqual(archive.read_bytes(), payload)
            self.assertEqual(attempts, {0: 1, 1: 2, 2: 1})
            receipt = json.loads((output / "transfer_receipt.json").read_text(encoding="utf-8"))
            self.assertTrue(receipt["complete"])
            self.assertEqual(receipt["bytes"], len(payload))

    def test_corrupt_archive_cannot_enter_scan(self):
        with TemporaryDirectory() as directory, patch.object(scan_pfam_release, "PFAM_BYTES", 7):
            cache = Path(directory)
            archive = cache / f"Pfam-A-{scan_pfam_release.PFAM_VERSION}-{scan_pfam_release.PFAM_MD5}.hmm.gz"
            (archive.with_suffix(".gz.part")).write_bytes(b"partial")
            with self.assertRaises(FileNotFoundError):
                scan_pfam_release.fetch_pfam(cache, require_cached=True)
            archive.write_bytes(b"corrupt")
            with self.assertRaises(ValueError):
                scan_pfam_release.fetch_pfam(cache, require_cached=True)
