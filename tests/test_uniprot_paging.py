import json
import unittest
from email.message import Message
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import MagicMock, patch
from urllib.error import HTTPError
from urllib.parse import parse_qs, urlsplit

from enzyme_miner.sources import fetch, queries
from enzyme_miner.uniprot_paging import collect_pages, json_records, request_page


class UniProtPaginationTests(unittest.TestCase):
    url = "https://rest.uniprot.org/uniprotkb/search?query=ec%3A3.2.1.21&size=2"

    def run_search(self, cache, pages, visited):
        def request(url, _):
            visited.append(url)
            rows, link = pages[url]
            if rows is None:
                raise OSError("temporary interruption")
            headers = {"x-uniprot-release": "fixture", "x-total-results": "5"}
            if link:
                headers["Link"] = f'<{link}>; rel="next"'
            return json.dumps({"results": [{"primaryAccession": key} for key in rows]}).encode(), headers

        return collect_pages(self.url, Path(cache), "application/json", json_records,
                             lambda row: row["primaryAccession"], request=request)

    def test_resume_reads_saved_pages_and_follows_every_cursor(self):
        second, third = (self.url + "&cursor=" + cursor for cursor in ("a", "b"))
        pages = {self.url: (["A", "B"], second), second: (["C", "D"], third), third: (None, None)}
        with TemporaryDirectory() as cache:
            visited = []
            first = self.run_search(cache, pages, visited)
            self.assertFalse(first["complete"])
            self.assertEqual(len(first["records"]), 4)
            self.assertEqual(visited, [self.url, second, third])
            pages[third] = (["E"], None)
            visited.clear()
            resumed = self.run_search(cache, pages, visited)
            self.assertTrue(resumed["complete"])
            self.assertEqual(len(resumed["records"]), 5)
            self.assertEqual(resumed["cached_pages"], 2)
            self.assertEqual(visited, [third])

    def test_early_terminal_page_is_incomplete_and_retried(self):
        second = self.url + "&cursor=a"
        pages = {self.url: (["A", "B"], None)}
        with TemporaryDirectory() as cache:
            first = self.run_search(cache, pages, [])
            self.assertFalse(first["complete"])
            self.assertEqual(len(first["records"]), 2)
            visited = []
            pages = {self.url: (["A", "B"], second), second: (["C", "D", "E"], None)}
            self.assertTrue(self.run_search(cache, pages, visited)["complete"])
            self.assertEqual(visited, [self.url, second])

    def test_duplicate_record_prevents_marking_search_complete(self):
        second = self.url + "&cursor=a"
        pages = {self.url: (["A", "B"], second), second: (["B", "D", "E"], None)}
        with TemporaryDirectory() as cache:
            result = self.run_search(cache, pages, [])
        self.assertFalse(result["complete"])
        self.assertIn("duplicate", result["error"]["reason"])

    def test_catalogue_query_uses_reaction_and_ec_without_review_filters(self):
        (label, url), = queries({"role": "core", "rhea": [30679], "ec": ["3.2.1.21"]}, 500)
        query, = parse_qs(urlsplit(url).query)["query"]
        self.assertEqual(label, "catalogue")
        self.assertIn("rhea:30679", query)
        self.assertIn("ec:3.2.1.21", query)
        self.assertNotIn("reviewed", query)
        self.assertNotIn("fragment", query)

    def test_rate_limit_waits_for_retry_after(self):
        headers = Message()
        headers["Retry-After"] = "3"
        limited = HTTPError(self.url, 429, "rate limited", headers, None)
        response = MagicMock()
        response.__enter__.return_value.read.return_value = b"ok"
        opener = MagicMock()
        opener.open.side_effect = [limited, response]
        with patch("enzyme_miner.uniprot_paging.build_opener", return_value=opener), \
                patch("enzyme_miner.uniprot_paging.monotonic", side_effect=[0, 0, 3]), \
                patch("enzyme_miner.uniprot_paging.sleep") as pause, \
                patch("enzyme_miner.uniprot_paging._retry_after", 0):
            self.assertEqual(request_page(self.url, "application/json")[0], b"ok")
        pause.assert_called_once_with(3)

    def test_large_seed_list_is_split_into_complete_queries(self):
        seeds = [f"Q1A{index:03d}" for index in range(123)]
        urls = queries({"role": "core", "rhea": [30679], "seed_homolog_accessions": seeds}, 500)
        parsed = [parse_qs(urlsplit(url).query)["query"][0] for _, url in urls]
        self.assertEqual(len(parsed), 4)
        self.assertTrue(all(sum(f"accession:{key}" in query for query in parsed) == 1 for key in seeds))

    def test_multiple_query_batches_merge_overlaps_and_track_completeness(self):
        first = self.url
        second = first.replace("3.2.1.21", "3.2.1.22")
        pages = [{"release": "r1", "total": 2, "complete": True, "pages": [url], "cached_pages": 0,
                  "error": None, "records": [{"primaryAccession": label} for label in labels]}
                 for url, labels in ((first, ("A", "B")), (second, ("B", "C")))]
        with TemporaryDirectory() as folder, patch("enzyme_miner.sources.RAW", Path(folder)), \
                patch("enzyme_miner.uniprot_paging.collect_pages", side_effect=pages):
            passed = fetch("fixture_catalogue.json", [first, second], "CC BY 4.0")
            snapshot = json.loads((Path(folder) / "fixture_catalogue.json").read_bytes())
        self.assertTrue(passed["complete"])
        self.assertEqual(passed["downloaded"], 3)
        self.assertEqual(snapshot["retrieval"]["batch_downloaded"], 4)
        self.assertEqual(snapshot["retrieval"]["overlap_accession_records"], 1)
        self.assertEqual(snapshot["results"][1]["_retrieval_batches"], [1, 2])
