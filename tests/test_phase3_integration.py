"""Regression checks for verified EzHit reuse and independent channel dispatch."""

from pathlib import Path
import json
from tempfile import TemporaryDirectory
from threading import Barrier
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from enzyme_miner.compatibility.inputs import read_json
from enzyme_miner.mining_ezhit_cache import reuse_full_scores
from enzyme_miner.multichannel import (dispatch, independently_cited_seeds, plan_agent_target, run_channel,
                                       select_targets, store_channel)
from enzyme_miner.online_proteins import query_frozen_annotations, query_protein


class PhaseThreeIntegrationTests(unittest.TestCase):
    def test_protein_lookup_checks_independent_public_records(self):
        doc = {"primaryAccession": "P27550", "sequence": {"value": "ACDF"}, "uniProtKBCrossReferences": [
            {"database": "RefSeq", "id": "NP_418493.1"},
        ]}

        def service(url, _accept):
            if "ncbi.nlm.nih.gov" in url:
                return b">NP_418493.1 example\nACDF\n", {}
            return json.dumps(doc).encode(), {}

        with patch("enzyme_miner.online_proteins.pull", side_effect=service) as query:
            row = query_protein("P27550")
        self.assertEqual(query.call_count, 3)
        self.assertEqual(row["sequence"], "ACDF")
        self.assertTrue(all(path["matches_selected_sequence"] for path in row["sequence_lookups"]))

    def test_online_annotation_only_reuses_matching_frozen_sequence_versions(self):
        records = [("known", {"accession": "P27550", "taxonomy_id": "83333", "sequence_version": "1"}),
                   ("previous", {"accession": "P37877", "taxonomy_id": "83333", "sequence_version": "1"})]
        body = b"Entry\tSequence version\tRhea ID\nP27550\t1\t23177\nP37877\t2\t23177\n"
        headers = {"X-Total-Results": "2", "X-UniProt-Release": "fixture"}
        with patch("enzyme_miner.online_proteins.pull", return_value=(body, headers)) as query:
            receipt, hits = query_frozen_annotations(records, (23177, 23175), ("6.2.1.1",), 23176)
        self.assertEqual(receipt["status"], "complete")
        self.assertEqual(hits, [("known", "P27550", True)])
        self.assertNotIn("fields=sequence", query.call_args.args[0])

    def test_ezhit_reuses_matching_rows_and_exposes_unscored_proteins(self):
        library = {"complete": True, "proteins": {
            "known": {"length": 3, "sequence_id": "known"},
            "new": {"length": 5, "sequence_id": "new"}}}
        score = {"ensemble": 0.9, "std": 0.1, "mi": 0.01, "members": {"head": {"logit": 2.0, "probability": 0.9}}}
        cache = {"queries": {"30680": "verified"}, "provenance": {},
                 "rows": {"known": {"encoded_length": 3, "source": "native", "scores": {"30680": score}}}}
        with TemporaryDirectory() as folder:
            output = Path(folder)
            result = reuse_full_scores(library, {"id": "30680", "reaction_smiles": "verified"},
                                       output, output, cache, 0.5)
            self.assertFalse(result["complete"])
            self.assertEqual(result["evaluated"], 1)
            self.assertEqual(result["unscored_sequence_ids"], ["new"])
            self.assertEqual(read_json(output / "scores.json")["known"]["checkpoint_outputs"], score["members"])
            with self.assertRaisesRegex(ValueError, "reaction input differs"):
                reuse_full_scores(library, {"id": "30680", "reaction_smiles": "changed"}, output, output, cache, 0.5)

    def test_failed_channel_does_not_override_other_channel_receipts(self):
        with TemporaryDirectory() as folder:
            output = Path(folder)

            def fake_channel(args, _config, _cases):
                if args.channel == "reaction_similarity":
                    raise ValueError("missing index")
                store_channel(output, args.channel, "30680",
                              lambda: {"status": "complete", "complete": True, "candidates": []})

            with patch("enzyme_miner.multichannel.run_channel", side_effect=fake_channel):
                dispatch(SimpleNamespace(channel="all"), {}, {"30680": {}}, output)
            report = read_json(output / "run_manifest.json")
            self.assertFalse(report["complete"])
            self.assertEqual(report["channels"]["reaction_similarity"]["targets"]["30680"]["status"], "failed")
            self.assertTrue(report["channels"]["ezhit"]["targets"]["30680"]["complete"])

    def test_interactive_dispatch_starts_all_channels_before_collecting(self):
        with TemporaryDirectory() as folder:
            output = Path(folder)
            all_started = Barrier(4)

            def fake_channel(args, _config, _cases):
                all_started.wait(timeout=4)
                if args.channel == "reaction_similarity":
                    raise ValueError("missing index")
                store_channel(output, args.channel, "30680",
                              lambda: {"status": "complete", "complete": True, "candidates": []})

            with patch("enzyme_miner.multichannel.run_channel", side_effect=fake_channel):
                report = dispatch(SimpleNamespace(channel="all", search_only=True, frozen_context=(None, {})),
                                  {}, {"30680": {}}, output)
            self.assertEqual(report["execution"], "parallel")
            statuses = {name: result["targets"]["30680"]["status"] for name, result in report["channels"].items()}
            self.assertEqual(statuses, {"annotation": "complete", "reaction_similarity": "failed",
                                        "homology": "complete", "ezhit": "complete"})

    def test_complete_new_reaction_preserves_smiles_and_does_not_invent_an_assay(self):
        reaction = "COC(C)=O.O>>CC(=O)O.CO"
        args = SimpleNamespace(target=[reaction], drfp_index=Path("index.json"))
        config = {"targets": {}, "protein_library_query": "organism_id:590998"}
        with patch("enzyme_miner.multichannel.read_json", return_value={
                "schema": 2, "scope": "industrial_hydrolysis_and_commodity_sugar_isomerization", "reactions": []}):
            target, = select_targets(args, config).values()
        self.assertTrue(target["dynamic"])
        self.assertEqual(target["index_query"], reaction)
        self.assertIn("COC(C)=O", target["reaction_smiles"])
        self.assertNotIn("audit_case", target)
        self.assertIsNone(target["reaction_record"])

    def test_seed_discovery_requires_direct_citation_and_compatible_direction(self):
        record = {"master": 300, "rhea": 301, "opposite": 302, "bidirectional": 303}
        response = {"complete": True, "records": [
            {"Entry": "example_a", "Rhea ID": "300; 301",
             "Catalytic activity": "CATALYTIC ACTIVITY: Xref=Rhea:RHEA:300; Evidence={ECO:0000269|PubMed:1};"},
            {"Entry": "example_b", "Rhea ID": "300; 302",
             "Catalytic activity": "CATALYTIC ACTIVITY: Xref=Rhea:RHEA:300; Evidence={ECO:0000269|PubMed:2};"},
            {"Entry": "example_c", "Rhea ID": "300",
             "Catalytic activity": "CATALYTIC ACTIVITY: Xref=Rhea:RHEA:300; Evidence={ECO:0000250|PubMed:3};"},
        ]}
        with patch("enzyme_miner.screening_retrieval.fetch_channel", return_value=response):
            seeds, receipt = independently_cited_seeds(record, Path("cache"), refresh=False)
        self.assertEqual([row["accession"] for row in seeds], ["example_a"])
        self.assertTrue(receipt["complete"])

    def test_agent_uses_exact_rhea_and_preserves_direction_for_smiles(self):
        index, config = self.agent_reaction_fixture()
        key, target = plan_agent_target("CCOC(C)=O.O>>CC(=O)O.CCO", "", index, {}, config,
                                        self.resolver, strict=False)
        self.assertEqual(key, "58149")
        self.assertEqual(target["reaction"]["direction"], "LR")
        self.assertEqual(target["reaction"]["structures"]["products"][0]["parser"], "RDKit")
        self.assertEqual(target["blocked_channels"], {})

    def test_agent_never_uses_forward_scores_for_reverse_hydrolysis(self):
        index, config = self.agent_reaction_fixture()
        key, target = plan_agent_target("RHEA:58150", "", index, {}, config, self.resolver, strict=True)
        self.assertEqual(key, "58150")
        self.assertEqual(set(target["blocked_channels"]), {"reaction_similarity", "homology", "ezhit"})
        self.assertIsNone(target["reaction_smiles"])
        self.assertIn("相反方向", target["blocked_channels"]["ezhit"])

    def test_agent_resolves_new_directed_reaction_outside_legacy_index(self):
        index, config = self.agent_reaction_fixture()
        reaction = "O=C([O-])/C=C/C(=O)[O-].[NH4+]>>[NH3+][C@@H](CC(=O)[O-])C(=O)[O-]"
        row = {"rhea": 16603, "master": 16601, "opposite": 16602, "bidirectional": 16604,
               "direction": "RL", "reaction_smiles": reaction}
        plan = ("test", [{"rhea": [16601], "ec": ["4.3.1.1"], "equation": "fumarate + NH4(+) => L-aspartate"}], "rhea")
        with patch("enzyme_miner.drfp_catalogue.query_catalogue", return_value=({16603: row}, {})):
            key, target = plan_agent_target("RHEA:16603", "", index, {}, config, lambda _: plan, strict=True)
        self.assertEqual(key, "16603")
        self.assertEqual(target["reaction"]["direction"], "RL")
        self.assertEqual(target["reaction_smiles"], reaction)
        self.assertFalse(target["blocked_channels"])

    def test_agent_reports_missing_rhea_structures_without_hiding_annotation(self):
        index, config = self.agent_reaction_fixture()
        index["reactions"].clear()
        inventory = {"58148": {"reason": "missing_or_generic_structure", "participants": ["CHEBI:1"]}}
        with patch("enzyme_miner.drfp_catalogue.resolve_catalogued_query", return_value=None):
            _, target = plan_agent_target("RHEA:58149", "", index, inventory, config, self.resolver, strict=True)
        self.assertNotIn("annotation", target["blocked_channels"])
        self.assertIn("CHEBI:1", target["blocked_channels"]["reaction_similarity"])

        with TemporaryDirectory() as folder, patch("enzyme_miner.multichannel.annotation_retrieval") as retrieve:
            output = Path(folder)
            args = SimpleNamespace(channel="annotation", sources=output, output=output, refresh=False, online=False)
            retrieve.return_value = {"status": "complete", "complete": True, "candidates": []}
            run_channel(args, config, {"58149": target})
            self.assertEqual(retrieve.call_args.kwargs["resolved"], target["annotation_plan"])
            self.assertTrue(read_json(output / "annotation" / "58149" / "status.json")["complete"])

    @staticmethod
    def resolver(identifier):
        return "rhea", [{"equation": "ethyl acetate + H2O = ethanol + acetate", "rhea": [58148],
                        "rhea_url": "https://www.rhea-db.org/rhea/" + identifier.split(":")[-1],
                        "ec": ["3.1.1.113"]}], "catalog_match"

    @staticmethod
    def agent_reaction_fixture():
        row = {"master": 58148, "rhea": 58149, "opposite": 58150, "bidirectional": 58151, "direction": "LR",
               "equation": "ethyl acetate + H2O = ethanol + acetate", "family": "short_chain_ester",
               "reaction_smiles": "CCOC(C)=O.O>>CC(=O)O.CCO", "source_reaction_smiles": "CCOC(C)=O.O>>CC(=O)O.CCO"}
        index = {"schema": 2, "scope": "industrial_hydrolysis_and_commodity_sugar_isomerization", "reactions": [row]}
        return index, {"targets": {"58149": {"seeds": []}}, "protein_library_query": "organism_id:590998"}
