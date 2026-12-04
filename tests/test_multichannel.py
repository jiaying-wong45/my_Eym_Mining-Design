"""Regression tests for the independent retrieval adapters."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from enzyme_miner.compatibility.inputs import read_json
from enzyme_miner.mining_ezhit import model_retrieval
from enzyme_miner.mining_library import library_from_uniprot, verify_library
from enzyme_miner.mining_similarity import matching_reactions, normalized_reaction, pack_fingerprints, reaction_retrieval
from enzyme_miner.screening_retrieval import TSV_FIELDS


def row(accession, sequence, *, rhea="", fragment="", reviewed="unreviewed"):
    row = dict.fromkeys(TSV_FIELDS, "")
    row.update({"Entry": accession, "Sequence": sequence, "Rhea ID": rhea, "Fragment": fragment, "Reviewed": reviewed})
    return row


def source(*records, complete=True):
    return {"complete": complete, "total": len(records) if complete else len(records) + 1, "records": list(records)}


def encoded(identifier, master, reaction, *, opposite=None):
    smiles, blocks = normalized_reaction(reaction)
    return {"rhea": identifier, "master": master, "reaction_smiles": smiles, "opposite": opposite,
            "bidirectional": identifier + 10, "source": f"Rhea:{identifier}",
            **pack_fingerprints(blocks)}


class MultichannelTests(unittest.TestCase):
    def test_freeze_groups_aliases_and_keeps_all_lengths(self):
        long = "ACD" * 2000 + "BZUOXJ"
        manifest = verify_library(library_from_uniprot(source(
            row("long", long, fragment="fragment"), row("alias", long), row("short", "AC"),
            row("invalid", "A*"),
        )))
        self.assertEqual(len(manifest["proteins"]), 2)
        self.assertEqual(manifest["excluded"], [{"accession": "invalid", "reason": "missing_or_invalid_protein_sequence"}])
        full, = [item for item in manifest["proteins"].values() if item["sequence"] == long]
        self.assertEqual(full["length"], 6006)
        self.assertEqual([alias["accession"] for alias in full["records"]], ["long", "alias"])
        self.assertTrue(full["records"][0]["fragment"])
        self.assertFalse(full["records"][0]["reviewed"])

    def test_library_rejects_repeated_accession_with_conflicting_sequence(self):
        manifest = library_from_uniprot(source(row("A", "ACD"), row("A", "ACE")))
        with self.assertRaises(ValueError):
            verify_library(manifest)

    def test_drfp_preserves_direction_and_excludes_exact_master(self):
        query = encoded(1, 100, "CCOC(C)=O.O>>CCO.CC(=O)O")
        exact = encoded(2, 100, query["reaction_smiles"])
        forward = encoded(3, 101, "COC(C)=O.O>>CO.CC(=O)O", opposite=4)
        reverse = encoded(4, 101, "CO.CC(=O)O>>COC(C)=O.O", opposite=3)
        matches = matching_reactions(query, {"reactions": [exact, forward, reverse]}, 0.20)
        self.assertEqual([hit["rhea"] for hit in matches], [3])
        self.assertGreater(matches[0]["forward_side_similarity"], matches[0]["reverse_side_similarity"])

    def test_missing_or_incomplete_reaction_never_calls_provider(self):
        with patch("enzyme_miner.mining_similarity.fetch_channel") as fetch:
            for smiles in ("O>>", "CC", "CC.*>>O", None):
                result = reaction_retrieval({"reaction_smiles": smiles}, {"reactions": []}, 0.3, Path("."))
                self.assertFalse(result["complete"])
                self.assertEqual(result["candidates"], [])
            fetch.assert_not_called()

    def test_similarity_preserves_unreviewed_and_excludes_explicit_reverse(self):
        query = encoded(1, 100, "CCOC(C)=O.O>>CCO.CC(=O)O")
        neighbor = encoded(3, 101, "COC(C)=O.O>>CO.CC(=O)O", opposite=4)
        index = {"reactions": [neighbor], "complete": True, "scope": {}, "excluded": [], "versions": {}}
        data = source(row("forward", "ABC", rhea="RHEA:3"), row("unknown", "ABC", rhea="RHEA:101"),
                      row("reverse", "ACC", rhea="RHEA:101;RHEA:4"), complete=False)
        with patch("enzyme_miner.mining_similarity.fetch_channel", return_value=data) as fetch:
            result = reaction_retrieval(query, index, 0.20, Path("."))
        self.assertFalse(result["complete"])
        self.assertNotIn("reviewed:", fetch.call_args.args[0])
        distinct, = result["candidates"]
        self.assertEqual({record["accession"] for record in distinct["records"]}, {"forward", "unknown"})
        self.assertEqual({item["direction_support"] for item in distinct["evidence"]}, {"explicit", "unspecified"})
        self.assertEqual(result["excluded"][0]["reason"], "opposite_direction_only")

    def test_model_full_library_and_resume_preserve_original_inputs(self):
        library = library_from_uniprot(source(row("long", "S" * 5400), row("fragment", "XAU"), row("other", "V")))
        queries = [{"id": "pilot", "reaction_smiles": "CCOC(C)=O.O>>CCO.CC(=O)O"}]
        submitted = []

        def mock_author(panel, proteins, *_args, **_options):
            submitted.extend(row["sequence"] for row in proteins.values())
            return {(query["id"], key): (0.75 if row["accession"] == key else 0.25, 0.1)
                    for query in panel["queries"] for key, row in proteins.items()}, {"runtime": "mock"}

        with TemporaryDirectory() as tmp:
            work = Path(tmp)
            args = (library, queries, work, Path("model"), Path("python"))
            model_retrieval(*args, minimum=0.5, batch_size=2, scorer=mock_author)
            self.assertEqual(sorted(submitted), sorted(row["sequence"] for row in library["proteins"].values()))
            status = read_json(work / "pilot/status.json")
            self.assertTrue(status["complete"])
            self.assertEqual(status["candidate_count"], 3)
            self.assertEqual(status["evaluated"], 3)
            hits = read_json(work / "pilot/candidates.json")
            self.assertEqual(sum(hit["evidence"]["author_encoder_truncated"] for hit in hits), 1)
            model_retrieval(*args, minimum=0.9, batch_size=2, scorer=lambda *_a, **_k: self.fail("cache not reused"))
            status = read_json(work / "pilot/status.json")
            self.assertEqual(status["cache_batches"], 2)
            self.assertEqual(status["candidate_count"], 0)
            self.assertEqual(status["evaluated"], 3)

    def test_author_worker_failure_stays_incomplete(self):
        library = library_from_uniprot(source(row("A", "ACDE")))

        def unavailable(*_args, **_options):
            raise ValueError("simulated runtime unavailable")

        with TemporaryDirectory() as tmp:
            work = Path(tmp)
            model_retrieval(library, [{"id": "pilot", "reaction_smiles": "CC>>O"}], work, Path("model"),
                            Path("python"), minimum=0.5, scorer=unavailable)
            report = read_json(work / "pilot/status.json")
            self.assertFalse(report["complete"])
            self.assertEqual(report["evaluated"], 0)
            self.assertEqual(report["unevaluated"], 1)
            self.assertEqual(report["errors"][0]["reason"], "simulated runtime unavailable")

    def test_model_memory_retry_does_not_reduce_candidate_count(self):
        library = library_from_uniprot(source(row("A", "ACDE"), row("B", "QWERTY")))
        requested = []

        def scorer(panel, proteins, _model, _python, _device, _precision, tokens, _linear, *, run_log, **_kwargs):
            requested.append((tokens, set(proteins)))
            if tokens > 1024:
                run_log.write_text("RuntimeError: CPU allocation: not enough memory", encoding="utf-8")
                raise ValueError("author predictor failed")
            run_log.write_text("author prediction completed", encoding="utf-8")
            return {(panel["queries"][0]["id"], key): (0.8, 0.1) for key in proteins}, {"max_tokens": tokens}

        with TemporaryDirectory() as tmp:
            work = Path(tmp)
            model_retrieval(library, [{"id": "pilot", "reaction_smiles": "CC>>O"}], work, Path("model"),
                            Path("python"), minimum=0.5, scorer=scorer)
            report = read_json(work / "pilot/status.json")
            self.assertTrue(report["complete"])
            self.assertEqual(report["evaluated"], 2)
            self.assertEqual([tokens for tokens, _ in requested], [2200, 1024])
            self.assertEqual(requested[0][1], requested[1][1])
