import os
import unittest
from unittest.mock import patch

from enzyme_miner import structure_cache, structures


class RestrictedSourcesTests(unittest.TestCase):
    def test_no_af3_in_public_lookup_or_retries(self):
        self.enterContext(patch.dict(os.environ, ENZYME_MINER_EXCLUDE_AF3="1"))
        for name in ("af3_coordinates", "predict_missing", "cached_prediction"):
            self.enterContext(patch.object(structures, name, side_effect=AssertionError(name)))
        for name in ("supplement_models", "supplement_regional_models", "supplement_alternatives"):
            self.enterContext(patch.object(structures.StructureSearch, name))
        self.enterContext(patch.object(structures, "pdbe_structures", return_value=([], "no_records")))
        self.enterContext(patch.object(structures, "template_coordinates", return_value=None))
        self.enterContext(patch.object(structures, "pdb_sequence_matches", return_value=[]))
        query = self.enterContext(patch.object(structures, "alphafold_model", return_value=None))
        seed = {"accession": "P00330", "name": "ref", "sequence": "AAAA", "evidence": "A"}
        row = {"accession": "P06150", "sequence": "ACDE", "evidence": "C"}
        for _ in range(2):
            s = structures.StructureSearch(sync=structures.QUERY_ONLY)
            result = s.score([row], [seed], cached_only=True, fill_missing=True)
            self.assertEqual(result["af3"], "excluded")
        self.assertTrue(any(a.args[2] == structures.QUERY_ONLY for a in query.call_args_list))
        with patch.object(structure_cache, "_read", side_effect=AssertionError("blocked cache used")):
            self.assertIsNone(structure_cache.load_model("AAAA", {"type": "AlphaFold 3 本地预测"}))
            self.assertIsNone(structure_cache.load_model("AAAA", {"file": "af3/x.cif"}))
        self.assertTrue(structure_cache.permitted_source({"type": "AlphaFold DB"}))


class LongInputs(unittest.TestCase):
    def test_boundaries_interrupt_and_resume(self):
        import numpy as np
        from tempfile import TemporaryDirectory
        from pathlib import Path
        from tools.enzymind_full_inputs import merge_hidden, identity
        from enzyme_miner.long_sequence import aligned_windows, covered_residues

        for n in (999, 1000, 1001, 1022, 1023, 1745, 2510, 2511, 5488):
            for width in (1000, 2510):
                self.assertEqual(covered_residues(n, aligned_windows(n, width)), n)
        seq = "A" * 1745
        calls = []

        def encode(s):
            calls.append(s)
            if len(calls) == 2:
                raise InterruptedError
            return np.array([[ord(x)] for x in s], dtype=np.float32)

        with TemporaryDirectory() as d:
            p = Path(d)
            with self.assertRaises(InterruptedError):
                merge_hidden(seq, encode, p)
            self.assertEqual({x.name for x in p.iterdir()}, {"0.npz"})
            matrix, plan = merge_hidden(seq, encode, p)
            self.assertEqual(len(calls), 4)
            self.assertEqual(plan, [(0, 1000), (373, 1373), (745, 1745)])
            mutant = seq[:873] + "C" + seq[874:]
            self.assertNotEqual(identity(seq), identity(mutant))
            changed, _ = merge_hidden(mutant, encode, p)
            self.assertNotEqual(float(changed[873, 0]), float(matrix[873, 0]))
            self.assertEqual(len(calls), 7)

    def test_no_legacy_or_incomplete_branch(self):
        import json
        from tempfile import TemporaryDirectory
        from pathlib import Path
        from enzyme_miner.enzymind_p2 import validated_coverage, cache_hit, prediction_key

        n = 1745
        ok = dict(spans=[[0, n]], windows=1, covered=n)
        proof = dict(
            sequence_id="x",
            branches=dict(
                ProtT5=dict(ok, hidden_rows=n, features=1024),
                DEKP_graph=dict(ok, nodes=n),
                DEKP_tokens=dict(ok, token_count=n),
            ),
        )
        self.assertEqual(validated_coverage("DEKP", "x", n, proof)["encoded_length"], n)
        proof["branches"]["ProtT5"]["spans"] = [[0, 500], [1245, n]]
        for model in ("DEKP", "UniKP"):
            with self.assertRaises(ValueError):
                validated_coverage(model, "x", n, proof)
        with TemporaryDirectory() as d:
            f = Path(d) / "legacy.json"
            entry = dict(prediction_key="legacy", model="UniKP", status="truncated")
            f.write_text(json.dumps(entry))
            self.assertIsNone(cache_hit(f, entry, None))
            self.assertEqual(json.loads(f.read_text()), entry)
        self.assertEqual(
            len(
                {
                    prediction_key({k: "x"}, "task")
                    for k in ("sequence_id", "structure_sha256", "model_signature")
                }
            ),
            3,
        )


class ExactSources(unittest.TestCase):
    def test_exact_taxon_version(self):
        from enzyme_miner.mining_frozen import link_exact, apply_overlay
        from tempfile import TemporaryDirectory
        from pathlib import Path
        import json

        row = dict(accession="old", sequence_id="s", sequence="AC")
        lib = {
            "proteins": {
                "s": {
                    "sequence": "AC",
                    "records": [dict(accession=k, taxonomy_id=i) for k, i in [("a", 1), ("b", 2)]],
                }
            }
        }
        self.assertEqual(
            [a["accession"] for a in link_exact(row, lib, lambda r: r["taxonomy_id"] == 2)["records"]], ["b"]
        )
        self.assertNotIn("records", link_exact(dict(row, sequence="CA"), lib))
        with TemporaryDirectory() as d:
            f = Path(d) / "overlay.json"
            f.write_text(json.dumps(dict(schema=1, base_sha256="old")))
            with self.assertRaises(ValueError):
                apply_overlay(lib, "new", f)

    def test_cif_chain_and_missing_backbone(self):
        from enzyme_miner.enzymind_p2_structures import coordinate_input

        header = "loop_\n" + "".join(
            "_atom_site." + x + "\n"
            for x in "group_PDB label_atom_id label_comp_id label_asym_id label_seq_id Cartn_x Cartn_y Cartn_z".split()
        )
        atoms = [
            f"ATOM {atom} {aa} {chain} {i} 1.2 2.2 3.4"
            for chain in ("A", "BB")
            for i, aa in enumerate(["ALA"] if chain == "A" else ["ALA", "CYS"], 1)
            for atom in ("N", "CA", "C", "O")
        ]
        body = (header + "\n".join(atoms)).encode()
        self.assertEqual(coordinate_input(body, "AC")[0], "BB")
        with self.assertRaises(ValueError):
            coordinate_input(body, "AC", "A")
        with self.assertRaises(ValueError):
            coordinate_input((header + "\n".join(atoms[:-1])).encode(), "AC")

    def test_unranked_union_is_also_scanned(self):
        from pathlib import Path
        from tempfile import TemporaryDirectory
        from tools.enzymind_longseq_external import observed_candidates
        import json

        with TemporaryDirectory() as d:
            root = Path(d)
            folder = root / "sample/workbench/unranked"
            folder.mkdir(parents=True)
            rows = [dict(sequence_id="a", sequence="AC")]
            (folder / "result.json").write_text(json.dumps({"multichannel": {"union": rows}}))
            self.assertEqual(list(observed_candidates(root)), [])
            (folder / "flow.json").write_text(json.dumps({"status": "insufficient_candidates"}))
            self.assertEqual(list(observed_candidates(root)), rows)
            (folder / "exports").mkdir()
            (folder / "exports/candidate_overall_ranking.json").write_text(json.dumps({"candidates": rows}))
            self.assertEqual(list(observed_candidates(root)), rows)

    def test_scope_uses_strain_and_does_not_infer_from_genus(self):
        from tools.enzymind_longseq_report import scope_state

        names = {"Bacillus subtilis (strain 168)"}
        self.assertEqual(scope_state("Bacillus subtilis", 224308, {"224308"}, names), "missing")
        self.assertEqual(scope_state("Bacillus", None, {"224308"}, names), "unknown")
        self.assertEqual(scope_state("Undetermined", None, {"224308"}, names), "unknown")
        self.assertEqual(scope_state("Candida", None, {"224308"}, names), "outside")

    def test_explicit_multi_substrate_requires_a_verified_left_side_identity(self):
        from enzyme_miner.enzymind_p2 import directed_input

        rx = dict(
            original_input="以L-丙氨酸为目标底物。",
            equation="L-alanine + 2-oxoglutarate => pyruvate + L-glutamate",
            rhea_masters=[19453],
            smiles="O=C([O-])CCC(=O)C(=O)[O-].C[C@H]([NH3+])C(=O)[O-]>>CC(=O)C(=O)[O-].[NH3+][C@@H](CCC(=O)[O-])C(=O)[O-]",
        )
        self.assertEqual(directed_input(rx), "C[C@H]([NH3+])C(=O)[O-]")
        self.assertNotIn("substrate_smiles", rx)
        self.assertIsNone(directed_input(dict(rx, original_input="以丙酮酸为目标底物。")))
        self.assertIsNone(directed_input(dict(rx, original_input="没有指定")))
        self.assertIsNone(directed_input(dict(rx, smiles=rx["smiles"].replace("C[C@H]", "C[C@@H]"))))
        with patch("enzyme_miner.compatibility.inputs.provenance", side_effect=ValueError):
            self.assertIsNone(directed_input(rx))

    def test_workbench_pair_status_preserves_old_rows(self):
        from streamlit.testing.v1 import AppTest
        from pathlib import Path

        app = Path(__file__).resolve().parents[1] / "app.py"
        source = app.read_text(encoding="utf8").split("st.set_page_config(", 1)[0]
        probe = """
for statuses in ([], ["below_fragment_minimum"], ["insufficient_common_coordinates"],
                 ["below_fragment_minimum", "alignment_failed"]):
    old = dict(structure_status="alignment_failed",structure_pairs=[dict(status=x) for x in statuses])
    st.text(STRUCTURE_STATUS[structure_outcome(old)])
    assert old["structure_status"] == "alignment_failed"
"""
        at = AppTest.from_string(source + "\n" + probe).run(timeout=30)
        self.assertFalse(at.exception)
        self.assertEqual(
            [v.value for v in at.text],
            ["结构比对未完成", "比对已执行，片段过短", "共同坐标不足，无法比对", "结构比对未完成"],
        )

    def test_public_retry_only_resolves_matching_negative_evidence(self):
        from tools.enzymind_longseq_retry import retry_attempt, merge_diagnostics
        from enzyme_miner.mining_evaluation import structure_pending
        import hashlib

        sid = hashlib.sha256(b"AC").hexdigest()
        before = dict(source="PDBe", id="old", status="source_unavailable")
        lookup = dict(attempts=[before])
        row = dict(accession="x", sequence="AC", sequence_id=sid, structure_lookup=lookup)
        mining = dict(
            union=[row], screening=dict(status="ok", structure_gaps=[dict(accession="x", lookup=lookup)])
        )
        with patch("enzyme_miner.structures.pdbe_structures", return_value=([], "source_unavailable")):
            self.assertIsNone(retry_attempt(before, row))
        with patch("enzyme_miner.structures.pdbe_structures", return_value=(["1AAA"], "ok")):
            self.assertEqual(retry_attempt(before, row)["status"], "requires_alignment")
        with patch("enzyme_miner.structures.pdbe_structures", return_value=([], "no_records")):
            item = dict(before=before, after=retry_attempt(before, row), accession="x", sequence_id=sid)
        fresh = merge_diagnostics(mining, [item])
        self.assertTrue(structure_pending(mining["screening"]))
        self.assertFalse(structure_pending(fresh["screening"]))
        with self.assertRaises(ValueError):
            merge_diagnostics(mining, [dict(item, after=dict(item["after"], id="wrong"))])

    def test_alignment_counters_keep_ineligible_and_failures_separate(self):
        from tools.enzymind_longseq_report import structures

        pool = {
            str(i): dict(coordinate_source={"coordinate_coverage": 1.0}, structure_pairs=[pair])
            for i, pair in enumerate(
                [
                    dict(status="aligned", eligible=False),
                    dict(status="below_fragment_minimum"),
                    dict(status="alignment_failed"),
                    dict(status="insufficient_common_coordinates"),
                ]
            )
        }
        pool["not_available"] = {}
        data = structures(pool, dict(references=["R"]))
        self.assertEqual(
            [
                data[x]
                for x in (
                    "expected",
                    "completed",
                    "usable",
                    "passes_alignment_thresholds",
                    "failed",
                    "insufficient",
                    "missing",
                )
            ],
            [3, 2, 1, 0, 1, 1, 1],
        )
        self.assertEqual(structures(pool, {})["expected"], 0)
        self.assertEqual(structures(pool, {})["no_reference"], 5)

    def test_pair_retry(self):
        from enzyme_miner.structures import StructureSearch, Coordinates, alignment_summary
        from pathlib import Path

        engine = StructureSearch(False)
        a, b = [dict(sequence=s, accession=s) for s in ("AA", "CA")]
        files = {s: Path(s) for s in ("AA", "CA")}
        for s in files:
            engine.models[s] = Coordinates(
                [("ALA", (0, 0, 0), 90)] * 2, dict(type="local", id=s, chain="A"), [1, 2]
            )
        with patch(
            "enzyme_miner.structures.compare_pair",
            side_effect=[None, alignment_summary(0.8, 0.8, 1.2, 2, 2, 2)],
        ):
            engine.align_candidate(a, [b], files)
            self.assertEqual(a["structure_pairs"][0]["status"], "alignment_failed")
            engine.align_candidate(a, [b], files)
            self.assertEqual(a["structure_pairs"][0]["aligned_residues"], 2)
            self.assertEqual(len(a["structure_pairs"]), 1)

    def test_family_interval_and_conflict(self):
        from enzyme_miner.enzymind_p0_report import (
            candidate_family,
            reference_family_relation,
            confirmed_groups,
        )

        f = dict(id="a", scheme="s", level="family", name="name", source="db", version="1")
        mappings = {"PF00001": [f, dict(f, id="b"), dict(f, id="c", scheme="other")]}
        result = candidate_family(
            {"length": 120, "pfam_full_domains": [dict(profile="PF00001.1", start=5, end=75)]}, mappings
        )
        self.assertEqual(list(confirmed_groups(result)), [(("other", "family"), "c")])
        self.assertIn("5–75", result["family_source"])
        self.assertIn("ambiguous", result["family_groups"])
        self.assertEqual(reference_family_relation(result, {}), "")

    def test_local_sugar_stereochemistry_and_existing_alias(self):
        from enzyme_miner.reactions import normalize

        self.assertEqual(normalize("乙酸乙酯"), "ethyl acetate")
        self.assertEqual(normalize("β-D-半乳糖"), "beta-d-galactose")
        self.assertEqual(normalize("α-L-半乳糖"), "alpha-l-galactose")
        self.assertNotEqual(normalize("乳糖"), normalize("半乳糖"))
