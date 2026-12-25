"""Regression checks for open-v4. Fixtures never reach a live model or database."""
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from enzyme_miner.enzymind_p0 import ezspec_assets, resource_signature
from enzyme_miner.enzymind_p0_report import candidate_family, family_counts, cross_family
from enzyme_miner.sources import ROOT, digest, write_json
from tools.enzymind_ezspec_worker import FEATURE_FILES
from tools.enzymind_p0_v4 import (assess_methods, member, member_detail, stage, unique,
                                  model_counts, run_v4)


class OpenV4Tests(unittest.TestCase):
    def test_library_identity_is_independent_of_path(self):
        library = {"a": {"records": [{"accession": "new"}]}}
        self.assertEqual(member_detail("a", ["old"], library, {"new"}), ("全长相同，编号不同", ["new"]))
        self.assertEqual(member_detail("b", ["new"], library, {"new"})[0], "同编号但全长不同")
        self.assertEqual(member("b", None), "未知")
        self.assertEqual(member("b", library), "库外")
        pools = {"U": list("bcdef"), "S": list("bdef"), "R": list("bef")}
        self.assertEqual([stage(key, pools, ["b", "e"], 1) for key in "abcdef"],
                         ["未进入检索结果", "推荐命中", "筛选未保留", "未进 R7 短名单", "已排名，未进前五", "缺少可用排序依据"])
        with self.assertRaises(ValueError):
            unique([{"sequence_id": "a"}, {"sequence_id": "a"}])

    def test_no_padding_and_unmeasured_denominators(self):
        ids = list("abcdefg")
        labels = {sid: {"historic_status": "detected"} for sid in "fg"}
        decision = {"candidate_ids": ids, "k": 5, "rankings": {"V6": ids, "V3": ["f"]},
                    "trajectory_predictions": {"fixed": {"EzHit": {"a": {"score": 0.0}}}}}
        orders, stats, info = assess_methods(decision, ["x", *ids], labels)
        self.assertEqual(orders["O_D"], ids)
        self.assertEqual((stats["V3"]["returned"], stats["EzHit"]["returned"], info["common_rankable"]), (1, 1, 0))
        self.assertEqual([stats["V6"][name] for name in ("positive", "positive_in_d", "measured", "returned")],
                         [0, 2, 0, 5])
        self.assertIsNone(assess_methods(decision, ids, {})[1]["V6"]["recall"])

    def test_valid_and_participating_are_independent(self):
        ids = ["a", "b"]
        decision = {"candidate_ids": ids, "rankings": {"V3": ids}, "model_requests": {"fixed": [{"model": "EZSpecificity"}]},
                    "trajectory_predictions": {"fixed": {"EZSpecificity": {key: {"score": 1.0} for key in ids}}}}
        counts = model_counts(dict.fromkeys(ids), decision, "V3", True)["breakdown"]
        self.assertEqual(counts["CatPred"]["not_requested"], 2)
        self.assertEqual([counts["EZSpecificity"][k] for k in ("valid", "participating", "not_discriminating")], [2, 0, 2])

    def test_multi_mapping_keeps_groups_separate(self):
        rows = [{"scheme": group, "level": "family", "id": name, "name": name, "source": "fixture", "version": "1"}
                for group, name in (("A","a"), ("A","b"), ("B","c"), ("B","c"))]
        item = candidate_family({"pfam": "PF00155"}, {"PF00155": rows})
        self.assertEqual(item["family_id"], "c")
        groups = json.loads(item["family_groups"])
        self.assertEqual([len(g["families"]) for g in groups], [2, 1])
        self.assertEqual(len(groups[1]["families"][0]["evidence"]), 1)
        candidates = {x: {"pfam": [x]} for x in ("PF00135", "PF00657", "PF04616")}
        counts = family_counts(candidates, list(candidates))
        self.assertTrue(cross_family(counts))
        self.assertIsNone(counts["family_count"])
        self.assertEqual(sorted(len(g) for g in counts["families_by_scheme"].values()), [1, 2])

    def test_mixed_real_inputs_use_one_adapter_batch_and_recheck_files(self):
        with TemporaryDirectory() as temp, patch("enzyme_miner.enzymind_p0.ROOT", Path(temp).resolve()):
            root = Path(temp)
            def create(name, content="fixture"):
                path = root / name
                path.parent.mkdir(exist_ok=True, parents=True)
                path.write_text(content, encoding="utf8")
                return digest(path)
            profile = {"prepared_bundles": ["bundle"], "complex_adapter": "adapter.py", "complex_manifest": "manifest.csv"}
            create("adapter.py")
            candidates = [{"sequence": seq, "sequence_id": sha256(seq.encode()).hexdigest()} for seq in ("MAK", "MPK")]
            request = {"reaction": {"substrate_smiles": "OCC"}, "candidates": candidates}
            pdb = create("bundle/Structure/complex/0.pdb")
            create("bundle/Structure/str_tmp_data/pocket/0.pdb")
            create("bundle/Structure/str_tmp_data/ligand/0.sdf")
            inputs = {"Enzymes.csv": "Protein sequence\nMAK", "Substrates.csv": "Substrate_SMILES\nCCO",
                      "testing_datas.csv": "Enzyme Index,Substrate Index,Dock Index,Label,positive_reactions\n0,0,0,1,0",
                      "prepare.json": json.dumps({"complex_hashes": {"0": pdb}})}
            files = {f: create("bundle/" + f, inputs.get(f, "fixture")) for f in [*inputs, "high_quality_id.txt", *FEATURE_FILES]}
            write_json(root / "bundle/prepared_inputs.json", {"files": files})
            other = create("second.pdb", "other")
            header = "structure_sequence,structure_smiles,complex_pdb,complex_sha256\n"
            create("manifest.csv", header + "MPK,CC[O-],second.pdb," + other)
            signature = resource_signature(profile)
            first, second = [c["sequence_id"] for c in candidates]
            self.assertEqual(ezspec_assets(request, profile)[2], {first: "native_minimum_two_complexes",
                                                                 second: "missing_exact_enzyme_substrate_complex"})
            create("manifest.csv", header + "MPK,CCO,second.pdb," + other)
            self.assertNotEqual(signature, resource_signature(profile))
            bundles, pairs, gaps = ezspec_assets(request, profile)
            self.assertFalse(bundles)
            self.assertFalse(gaps)
            self.assertEqual({r["structure_sequence"] for r, _ in pairs}, {"MAK", "MPK"})
            create("second.pdb", "changed")
            self.assertEqual(ezspec_assets(request, profile)[2][second], "ezspec_inputs_incomplete")
            create("manifest.csv", "malformed")
            self.assertEqual(ezspec_assets(request, profile)[2][second], "ezspec_manifest_invalid")

    def test_failed_retry_preserves_primary_and_suite_isolation(self):
        from tools import enzymind_p0_v4 as suite
        with TemporaryDirectory() as tmp, patch.object(suite, "baseline", return_value={}), \
                patch.object(suite, "prepare_workbench", return_value=Path(tmp)/"workbench"), \
                patch.object(suite, "summarize"), patch.object(suite, "seed_coordinates"), \
                patch.object(suite, "isolated_case", return_value=({"state": "failed"}, None, {})):
            output = Path(tmp)
            marker = output / "run.json"
            write_json(marker, {"run_id": output.name, "suite": "open-v4", "baseline_only": False,
                                "queries": suite.REQUESTS, "attempts": {"C2": ["C2"]}, "primary": {"C2": "C2"}})
            run_v4(output, baseline_only=False, retry_case="C2")
            record = json.loads(marker.read_text(encoding="utf8"))
            self.assertEqual(record["primary"], {"C2": "C2"})
            self.assertEqual(record["attempts"]["C2"], ["C2", "C2_retry1"])
            with self.assertRaises(ValueError):
                run_v4(output, baseline_only=True, retry_case=None)

    def test_read_only_history_keeps_overall_view_and_original_ranks(self):
        from streamlit.testing.v1 import AppTest
        source = (ROOT / "app.py").read_text(encoding="utf8").split("st.set_page_config(", 1)[0]
        rows = [{"sequence_id": key, "accession": key, "length": 3, "performance_score": i}
                for i, key in enumerate("ab")]
        record = {"reaction": {"input": "fixture", "ec": []}, "run_id": "archived", "union": rows,
                  "overall_ranking": {"ranking": [{"sequence_id": r["sequence_id"]} for r in rows]}}
        at = AppTest.from_string(source + f"\nshow_multichannel({record!r}, username='test', options={{}})", default_timeout=30)
        at.run()
        self.assertFalse(at.exception)
        self.assertTrue(any("联合推荐暂不可用" in item.value for item in at.info))
        self.assertEqual([item.label for item in at.get("download_button")], ["下载综合排名及证据"])
        at.selectbox(key="test_archived_candidate_sort_metric").select("综合性质分").run()
        self.assertFalse(at.exception)
        self.assertEqual(at.dataframe[0].value["名次"].tolist(), [2, 1])
