"""Test source evidence consolidation and incremental sequence version preservation."""

import unittest

from enzyme_miner.benchmarks import fingerprint
from enzyme_miner.mining_expansion import merge_additions
from enzyme_miner.mining_union import candidate_union


class CandidateUnionTests(unittest.TestCase):
    def test_merge_exact_sequences_and_keep_different_versions(self):
        sequence, alternate = "ACDE", "ACDF"
        sha = fingerprint(sequence)
        records = {
            "annotation": {"complete": True, "candidates": [
                {"sequence": sequence, "sequence_id": sha, "accession": "P00123", "reviewed": True,
                 "source": "https://www.uniprot.org/uniprotkb/P00123/entry", "ncbi": ["WP_000001.1"],
                 "pubmed": ["12345"], "ec": ["5.3.1.15"], "retrieval_evidence": [{"channels": ["exact"]}]},
                {"sequence": alternate, "sequence_id": fingerprint(alternate), "accession": "P00123", "version": "2"},
            ]},
            "reaction_similarity": {"complete": True, "candidates": []},
            "homology": {"complete": True, "candidates": [{"sequence": sequence, "sequence_id": sha,
                         "accession": "P00123", "evidence": [{"type": "MMseqs2", "evalue": 1e-12}]}]},
            "ezhit": {"complete": False, "candidates": []},
        }
        first, second = candidate_union(records)
        self.assertEqual(first["identifiers"]["RefSeq"], ["WP_000001.1"])
        self.assertEqual(first["channels"], ["annotation", "homology"])
        self.assertEqual(first["channel_evidence"]["homology"][0]["evalue"], 1e-12)
        self.assertEqual(first["evidence_status"]["ezhit"], "channel_incomplete")
        self.assertEqual(first["evidence_status"]["reaction_similarity"], "not_detected")
        self.assertNotEqual(first["sequence_sha256"], second["sequence_sha256"])
        self.assertEqual(first["sequence"], sequence)

    def test_checked_hash_rejects_sequence_mismatch(self):
        receipt = {"annotation": {"complete": True, "candidates": [
            {"sequence": "ACDE", "sequence_id": fingerprint("ACDF"), "accession": "P00123"},
        ]}}
        with self.assertRaisesRegex(ValueError, "integrity"):
            candidate_union(receipt)

    def test_increment_preserves_other_assemblies_and_versions(self):
        parent = {"proteins": {}, "excluded": []}
        original = {"accession": "WP_000001.1", "database": "RefSeq", "assembly": "first"}
        overlap = {**original, "assembly": "second"}
        changed = {**original, "database_release": "new-archive", "sequence_version": "2"}
        delta = merge_additions(parent, [("ACDE", original), ("ACDE", overlap), ("ACDF", changed)], [])
        self.assertEqual(len(parent["proteins"]), 2)
        self.assertEqual(parent["proteins"][fingerprint("ACDE")]["records"][0]["additional_sources"],
                         [{"assembly": "second"}])
        self.assertEqual(len(delta["accessions_with_multiple_sequences"]), 1)


if __name__ == "__main__":
    unittest.main()
