from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from enzyme_miner.mining_frozen import in_library, similarity_candidates
from enzyme_miner.mining_pfam_cache import search_scan


class FrozenRetrievalTests(unittest.TestCase):
    def test_annotation_projection_uses_exact_sequence_and_preserves_both_sources(self):
        frozen = {"accession": "Frozen1", "sequence_id": "one", "records": [{"accession": "RefSeq1"}]}
        candidates = [{"accession": "Observed1", "sequence_id": "one", "records": [{"accession": "Seen1"}]},
                      {"accession": "Frozen1", "sequence_id": "different"}]
        result = in_library({"candidates": candidates, "complete": True}, {"proteins": {"one": frozen}}, {"sequences": 1})
        self.assertEqual(result["out_of_scope_records"], 1)
        self.assertEqual(result["candidates"][0]["retrieval_accession"], "Observed1")
        self.assertEqual(result["candidates"][0]["records"], [{"accession": "RefSeq1"}, {"accession": "Seen1"}])

    def test_similarity_keeps_structure_and_direction_separate_from_frozen_association(self):
        match = {"rhea": 301, "master": 300, "bidirectional": 303, "opposite": 302, "direction": "LR",
                 "ec": ["3.1.1.17"], "drfp_tanimoto": .4, "source": "rhea.example", "reaction_smiles": "CO>>C=O"}
        refs = {300: [("accepted", {"accession": "allowed", "rhea": "RHEA:300"})],
                301: [("opposite", {"accession": "excluded", "rhea": "RHEA:302"})]}
        library = {"proteins": {"accepted": {"sequence_id": "accepted"}, "opposite": {"sequence_id": "opposite"}}}
        rows, _ = similarity_candidates([match], library, (refs, {}), {301})
        self.assertEqual([row["sequence_id"] for row in rows], ["accepted"])
        self.assertEqual(rows[0]["evidence"][0]["match_type"], "rhea_annotation")
        rows, status = similarity_candidates([match], library, (refs, {}), set())
        self.assertFalse(rows)
        self.assertEqual(status[0]["status"], "structure_only")

    def test_cached_hmmer_reference_links_match_by_profile_and_keep_coordinates(self):
        domain = {"profile": "PF00001.2", "pfam_accession": "PF00001", "start": 5, "end": 10, "hmm_coverage": .8}
        library = {"proteins": {"candidate": {"length": 50}}}
        scan = ({"reference": [domain], "candidate": [domain]}, {"profiles": 53275, "cached_full_scan": True})
        library["proteins"]["reference"] = {"length": 80}
        with TemporaryDirectory() as folder, patch("enzyme_miner.mining_pfam_cache.interpro_crosswalk",
                                                   return_value={"PF00001": ["IPR000001"]}):
            matches, receipt = search_scan(library, {"seed": {"sequence_sha256": "reference"}}, {}, Path(folder), scan)
        self.assertEqual(matches["candidate"][0]["seed_accessions"], ["seed"])
        self.assertEqual(matches["candidate"][0]["sequence_coverage"], .12)
        self.assertEqual(matches["candidate"][0]["interpro_accessions"], ["IPR000001"])
        self.assertFalse(receipt["family_match_is_catalytic_evidence"])
