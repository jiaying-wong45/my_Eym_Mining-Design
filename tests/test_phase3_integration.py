"""Regression checks for verified EzHit reuse and independent channel dispatch."""

from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from enzyme_miner.compatibility.inputs import read_json
from enzyme_miner.mining_ezhit_cache import reuse_full_scores
from enzyme_miner.multichannel import dispatch, independently_cited_seeds, select_targets, store_channel


class PhaseThreeIntegrationTests(unittest.TestCase):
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
