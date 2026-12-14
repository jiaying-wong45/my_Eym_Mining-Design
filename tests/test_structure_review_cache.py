import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from enzyme_miner import site_comparison, structure_cache
from enzyme_miner.structures import AMINO_ACIDS, Coordinates, StructureSearch, alignment_summary


class StructureReviewCacheTests(unittest.TestCase):
    def setUp(self):
        self.folder = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.enterContext(patch.object(structure_cache, "CACHE", self.folder / "cache"))
        self.ref = {"accession": "P01234", "sequence": "ACDE"}
        self.candidate = {"accession": "Q01234", "sequence": "AKDE"}
        self.site = {"accession": self.ref["accession"], "position": 2, "reference": "C"}
        self.ref_model = self.model(self.ref, 6)
        self.candidate_model = self.model(self.candidate, 6)
        self.candidate["coordinate_source"] = self.candidate_model.source
        self.mining = {
            "site_inspection_references": [self.ref],
            "screening": {"references": [{"accession": self.ref["accession"], "structure": self.ref_model.source}]},
        }

    def model(self, protein, version):
        accession, sequence = protein["accession"], protein["sequence"]
        residue_codes = {letter: code for code, letter in AMINO_ACIDS.items()}
        source = {"type": "AlphaFold DB 预测结构", "chain": "A", "id": f"AF-{accession}-F1",
                  "file": f"AF-{accession}-F1-model_v{version}.pdb", "sha256": str(version) * 64}
        atoms = tuple((residue_codes[letter], (i, 0, 0), 90) for i, letter in enumerate(sequence))
        return Coordinates(atoms, source, tuple(range(1, len(sequence) + 1)))

    def test_normal_alignment_saves_mapped_sites_and_replays_without_network_or_aligner(self):
        search = StructureSearch(False)
        search.cache_alignment_inputs = True
        search.models = {self.ref["accession"]: self.ref_model, self.candidate["accession"]: self.candidate_model}
        paths = {key: self.folder / f"{key}.pdb" for key in search.models}
        fixture = {**alignment_summary(0.85001, 0.85001, 1, 4, 4, 4),
                   "alignment_columns": ("ACDE", "::::", "AKDE")}
        with patch("enzyme_miner.structures.compare_pair", return_value=fixture) as aligner:
            search.align_candidate(self.candidate, [self.ref], paths)
        self.assertTrue(aligner.call_args.kwargs["detailed"])
        self.assertEqual(self.candidate["structure_alignment"]["tm_score"], 0.85)
        self.assertEqual(structure_cache.load_model(self.ref["sequence"], self.ref_model.source), self.ref_model)
        self.assertEqual(len(list((structure_cache.CACHE / "models").glob("*.json.gz"))), 2)
        self.assertIsNone(structure_cache.load_model(self.candidate["sequence"], self.ref_model.source))
        self.assertIsNone(structure_cache.load_model(self.ref["sequence"], {**self.ref_model.source, "chain": "B"}))
        with (patch.object(site_comparison, "aligner_path", side_effect=AssertionError("aligner was accessed")),
              patch.object(site_comparison, "recorded_model", side_effect=AssertionError("coordinates were requested"))):
            item, = site_comparison.inspect_selected_sites(self.mining, [self.candidate], [self.site])
        self.assertEqual((item["candidate_position"], item["candidate_residue"], item["status"]), (2, "K", "局部重合"))
        self.assertEqual(item["basis"], "原始结构比对记录")

        key = self.candidate["structure_alignment"]["site_correspondences"][self.ref["accession"]]
        (structure_cache.CACHE / "alignments" / f"{key}.json.gz").write_bytes(b"damaged")
        with patch.object(site_comparison, "aligner_path", return_value=None):
            item, = site_comparison.inspect_selected_sites(self.mining, [self.candidate], [self.site])
        self.assertIn("结构比对程序不可用", item["status"])

    def test_historical_task_tries_recorded_version_first_and_labels_new_version(self):
        structure_cache.save_model(self.ref["sequence"], self.ref_model)
        original = self.candidate_model
        revised = self.model(self.candidate, 7)
        engine = self.folder / "engine"
        engine.write_bytes(b"fixture")
        with (patch.object(site_comparison, "aligner_path", return_value=engine),
              patch.object(site_comparison, "original_alphafold", return_value=None) as archived,
              patch.object(site_comparison, "alphafold_model", return_value=revised),
              patch.object(site_comparison, "compare_pair",
                           return_value={"alignment_columns": ("ACDE", "::::", "AKDE")})):
            item, = site_comparison.inspect_selected_sites(self.mining, [self.candidate], [self.site])
        archived.assert_called_once_with(self.candidate["sequence"], original.source)
        self.assertTrue(item["revised"])
        self.assertEqual(item["basis"], "新版结构复查")
        self.assertIn("model_v6.pdb", item["version_change"])
        self.assertIn("model_v7.pdb", item["version_change"])
        self.assertEqual(self.candidate["coordinate_source"], original.source)
        self.assertIsNone(structure_cache.load_model(self.candidate["sequence"], original.source))

    def test_historical_task_recovers_exact_models_and_reuses_manual_alignment(self):
        engine = self.folder / "engine"
        engine.write_bytes(b"fixture")
        with (patch.object(site_comparison, "aligner_path", return_value=engine),
              patch.object(site_comparison, "original_alphafold", side_effect=[self.ref_model, self.candidate_model]) as archive,
              patch.object(site_comparison, "compare_pair",
                           return_value={"alignment_columns": ("ACDE", "::::", "AKDE")}) as aligner):
            first = site_comparison.inspect_selected_sites(self.mining, [self.candidate], [self.site])
            with patch.object(site_comparison, "aligner_path", side_effect=AssertionError("aligner was accessed")):
                again = site_comparison.inspect_selected_sites(self.mining, [self.candidate], [self.site])
        self.assertEqual(first, again)
        self.assertEqual(first[0]["basis"], "原版结构复查")
        self.assertEqual(archive.call_count, 2)
        aligner.assert_called_once()

    def test_different_reference_uses_cached_coordinates_for_new_pair(self):
        alternate = {"accession": "P01235", "sequence": "ACDE"}
        alternate_model = self.model(alternate, 6)
        self.mining["site_inspection_references"].append(alternate)
        self.mining["screening"]["references"].append(
            {"accession": alternate["accession"], "structure": alternate_model.source}
        )
        structure_cache.save_model(alternate["sequence"], alternate_model)
        structure_cache.save_model(self.candidate["sequence"], self.candidate_model)
        site = {**self.site, "accession": alternate["accession"]}
        with (patch.object(site_comparison, "aligner_path", return_value=self.folder / "engine"),
              patch.object(site_comparison, "original_alphafold", side_effect=AssertionError("network was accessed")),
              patch.object(site_comparison, "compare_pair",
                           return_value={"alignment_columns": ("ACDE", "::::", "AKDE")}) as aligner):
            item, = site_comparison.inspect_selected_sites(self.mining, [self.candidate], [site])
        self.assertEqual(item["candidate_residue"], "K")
        self.assertEqual(item["basis"], "原版结构复查")
        aligner.assert_called_once()
