"""Offline fixtures for Rhea-derived ECs at the provider query boundary."""

import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
from urllib.parse import parse_qs, urlsplit

from enzyme_miner.ncbi_candidates import search_routes
from enzyme_miner.pipeline import ec_retrieval_plan, retrieve
from enzyme_miner.sources import candidate_catalogue_job, digest, write_json


class RheaEcIntegrationTests(unittest.TestCase):
    def setUp(self):
        folder = self.enterContext(tempfile.TemporaryDirectory())
        self.raw = Path(folder)
        self.enterContext(patch("enzyme_miner.pipeline.RAW", self.raw))

    def cache(self, filename, content):
        path = self.raw / filename
        if isinstance(content, str):
            path.write_text(content, encoding="utf-8")
        else:
            write_json(path, content)
        write_json(path.with_name(filename + ".meta.json"), {
            "sha256": digest(path), "requested_url": "https://example.org/" + filename,
        })

    def test_merges_direct_and_curated_ecs_into_both_queries(self):
        header = "RHEA_ID\tDIRECTION\tMASTER_ID\tID\n"
        self.cache("rhea-directions.tsv", "RHEA_ID_MASTER\tRHEA_ID_LR\tRHEA_ID_RL\tRHEA_ID_BI\n"
                  "90000\t90001\t90002\t90003\n90004\t90005\t90006\t90007\n")
        self.cache("rhea2ec.tsv", header + "90002\tRL\t90000\t1.2.3.4\n")
        self.cache("rhea2kegg_reaction.tsv", header + "90003\tBI\t90000\tR90000\n90007\tBI\t90004\tR90001\n")
        step = {"id": "reaction", "role": "core", "rhea": [90001, 90005], "ec": ["1.2.3.4"],
                "lookup": ["2.3.4.5"], "related_ec": ["2.3.4.5"]}
        with patch("enzyme_miner.kegg.reaction_records", return_value=[("R90001", {"ENZYME": "3.4.5.6 invalid"})]) as kegg:
            plan = ec_retrieval_plan(step)
        kegg.assert_called_once_with(["R90001"], False)
        self.assertEqual(step["ec"], ["1.2.3.4"])
        self.assertEqual(plan["original_ec"], ["1.2.3.4"])
        self.assertEqual(plan["rhea_mapped_ec"], ["1.2.3.4", "3.4.5.6"])
        self.assertEqual(plan["used_ec"], ["2.3.4.5", "1.2.3.4", "3.4.5.6"])
        self.assertEqual([row["mapping"] for row in plan["sources"]],
                         ["rhea_direct_ec", "rhea_curated_kegg_reaction_ec"])
        step["ec_retrieval"] = plan
        _, (url,), _ = candidate_catalogue_job("fixture", step)
        query, = parse_qs(urlsplit(url).query)["query"]
        for ec in plan["used_ec"]:
            self.assertEqual(query.count(f"ec:{ec}"), 1)
            self.assertEqual(search_routes(step)["ec"].count(f'"{ec}"[EC/RN Number]'), 1)

    def test_old_provider_snapshots_do_not_claim_ec_coverage(self):
        step = {"id": "reaction", "role": "core", "rhea": [90000], "ec": []}
        _, (old_url,), _ = candidate_catalogue_job("fixture", step)
        old_ncbi = search_routes(step)
        step["ec_retrieval"] = {"rhea_mapped_ec": ["1.2.3.4"]}
        _, (new_url,), _ = candidate_catalogue_job("fixture", step)
        new_ncbi = search_routes(step)
        for url, routes, complete in ((old_url, old_ncbi, False), (new_url, new_ncbi, True)):
            with self.subTest(complete=complete):
                self.cache("fixture_reaction_catalogue.json", {"results": [], "retrieval": {
                    "complete": True, "channels": [{"query_url": url}],
                }})
                self.cache("fixture_reaction_ncbi_retrieval.json", {
                    "search_complete": True, "channels": {key: {"query": value} for key, value in routes.items()},
                })
                _, receipt = retrieve("fixture", step, {}, .95, "")
                self.assertEqual(receipt["retrieval_complete"], complete)
                self.assertEqual(receipt["ncbi_search_complete"], complete)
                self.assertEqual(set(receipt["ec_query_cache_mismatches"]), set() if complete else {"uniprot", "ncbi"})
