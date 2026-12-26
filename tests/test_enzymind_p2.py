import copy
import csv
import unittest
from hashlib import sha256
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from enzyme_miner import enzymind_p2 as p2
from enzyme_miner.enzymind_p2_structures import chain_input
from tools.run_enzymind_p2 import compare, verify_repeat


def candidate(sequence):
    return {
        "accession": "test-" + str(len(sequence)),
        "sequence": sequence,
        "sequence_id": sha256(sequence.encode()).hexdigest(),
        "performance_score": 0.0,
    }


def native(model, key, raw=0):
    return dict(
        model_name=model,
        endpoint="kcat",
        prediction_key=key,
        prediction_status="OK",
        raw_scale=p2.SCALES[model],
        y_pred_score=-999,
        prediction_unit="s^-1",
        y_pred_raw=raw,
        y_pred_value=(2.0 if model == "DLKcat" else 10.0) ** raw,
        checkpoint_id="frozen",
    )


def fake_dispatch(folder, model, profile, inputs):
    values = [native(model, item["prediction_key"], i) for i, item in enumerate(inputs)]
    for item,value in zip(inputs,values):
        n=len(item["sequence"])
        fields=dict(spans=[[0,n]],windows=1,covered=n,network_words=n,hidden_rows=n,features=1024,nodes=n,token_count=n)
        value["residue_proof"]=dict(sequence_id=item["sequence_id"],branches={k:fields for k in ("3mer","DEKP_tokens","DEKP_graph","ProtT5")})
    return list(reversed(values)), dict(calculation=p2.input_signature(inputs), origin="test", reused=False)


def pdb(letters, chain="A", atoms=("N", "CA", "C", "O")):
    lines = []
    for i, aa in enumerate(letters, 1):
        for j, atom in enumerate(atoms, 1):
            lines.append(
                f"ATOM  {len(lines) + 1:5} {atom:>4} {aa:3} {chain}{i:4}    "
                f"{i:8.3f}{j:8.3f}{0:8.3f}  1.00 10.00           C"
            )
    return ("\n".join(lines) + "\n").encode()


class AdapterTests(unittest.TestCase):
    def test_unit_and_raw(self):
        for model, expected in zip(p2.MODELS, (4, 100, 100)):
            row = native(model, "id", 2)
            self.assertEqual(p2.native_values(model, row)["kcat"], expected)
            self.assertEqual(p2.native_values(model, native(model, "id", 0))["raw"], 0)
            for key, value in (
                ("endpoint", "km"),
                ("prediction_unit", "min^-1"),
                ("raw_scale", "score"),
                ("y_pred_raw", float("nan")),
                ("y_pred_value", float("inf")),
                ("y_pred_value", expected**2),
            ):
                with self.assertRaises(ValueError):
                    p2.native_values(model, {**row, key: value})
            del row["y_pred_value"]
            self.assertEqual(p2.map_answers(model, ["id"], [row])["id"]["status"], "invalid_output")

    def test_ineligible_candidate_has_no_success_cache(self):
        verify_repeat({"missing": {"status": "structure_missing"}}, {})
        with self.assertRaises(KeyError):
            verify_repeat({"present": {"status": "ok"}}, {})

    def test_join_by_unique_key(self):
        model = "DLKcat"
        a, b = native(model, "A", 0), native(model, "B", 1)
        result = p2.map_answers(model, ["A", "B"], [b, a])
        self.assertEqual([r["kcat"] for r in result.values()], [1, 2])
        for answers in ([a, a], [b], [a, b, b]):
            with self.assertRaises(ValueError):
                p2.map_answers(model, ["A", "B"], answers)

    def test_directed_target(self):
        rx = {"smiles": "CC.CCO>>C"}
        self.assertIsNone(p2.directed_input(rx))
        for invalid in ("C", "CC.CCO", "CC.CCO>>C", "N"):
            self.assertIsNone(p2.directed_input({**rx, "substrate_smiles": invalid}))
        self.assertEqual(p2.directed_input({**rx, "substrate_smiles": "OCC"}), "CCO")
        self.assertEqual(p2.directed_input({"smiles": "O.CC>>CCO"}), "CC")

    def test_structure_identity(self):
        ref = pdb(["ALA", "GLY"])
        chain, clean = chain_input(pdb(["ASP"], "B") + ref, "AG", "A")
        self.assertEqual(chain, "A")
        self.assertEqual(clean, ref + b"TER\nEND\n")
        for body, sequence, chain in (
            (ref, "AGA", "A"),
            (ref, "AG", "B"),
            (ref, "AA", "A"),
            (pdb(["ALA"], atoms=["CA"]), "A", "A"),
            (b"invalid", "AG", "A"),
            (ref.replace(b"   1.000", b"     NaN"), "AG", "A"),
        ):
            with self.assertRaises(ValueError):
                chain_input(body, sequence, chain)

    def test_independent_control(self):
        baseline = dict(
            answer=native("DLKcat", "A"),
            sequence_id="seq",
            substrate_smiles="C",
            smiles="C>>CC",
            meta=dict(origin="old", calculation="X"),
        )
        value = dict(
            sequence_id="seq",
            substrate_smiles="C",
            reaction="C>>CC",
            raw=0,
            kcat=1,
            status="ok",
            origin="new",
            calculation="Y",
        )
        self.assertTrue(compare("DLKcat", baseline, value)["matched"])
        with self.assertRaises(ValueError):
            compare("DLKcat", baseline, {**value, "origin": "old"})

    def test_csv_zero_and_blank(self):
        text = p2.csv_bytes([{"raw": 0, "kcat": 1}, {"raw": None, "kcat": None, "reason": "=test"}])
        a, b = list(csv.DictReader(StringIO(text.decode("utf-8-sig"))))
        self.assertEqual((a["raw"], b["kcat"], b["reason"]), ("0", "", "'=test"))


class PipelineTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.enterContext(patch.object(p2, "P2", self.root))
        self.calls = self.enterContext(patch.object(p2, "dispatch", side_effect=fake_dispatch))
        self.profile = {
            name: dict(version="1", weight_source="test", assets={"model": "v1"}, units_verified=True)
            for name in p2.MODELS
        }
        self.m = dict(
            run_id="r1",
            union=[candidate("AA"), candidate("AGA")],
            p2_context={"task_id": 1},
            overall_ranking={"ranking": [1, 2]},
            decision_ranking={"rankings": {"V6": [2, 1]}},
        )
        self.ids = [r["sequence_id"] for r in self.m["union"]]
        self.rx = dict(smiles="CC.CCO>>C", substrate_smiles="CC")

    def run_model(self, models=("DLKcat",), **kw):
        return p2.predict_p2(self.m, self.ids, self.rx, self.profile, self.root, models=models, **kw)

    def test_cache_reuse_task_and_weight(self):
        first = self.run_model()["DLKcat"]
        self.ids.reverse()
        second = self.run_model()["DLKcat"]
        verify_repeat(first, second)
        self.assertEqual(self.calls.call_count, 1)
        self.assertEqual(first[self.ids[0]]["kcat"], 2)
        self.rx["substrate_smiles"] = "CCO"
        changed = self.run_model()["DLKcat"]
        self.assertNotEqual(first[self.ids[0]]["prediction_key"], changed[self.ids[0]]["prediction_key"])
        self.profile["DLKcat"]["assets"]["model"] = "v2"
        self.run_model()
        self.m["p2_context"]["task_id"] = 2
        self.run_model()
        self.rx["direction"] = "other"
        self.run_model()
        self.run_model(force=True)
        self.assertEqual(self.calls.call_count, 6)

    def test_structure_cache(self):
        matched = {
            k: dict(structure_sha256="sha", source_sha256="file", chain="A", structure_status="exact_chain")
            for k in self.ids
        }
        with patch.object(p2, "match_batch", return_value=matched):
            self.run_model(["DEKP"])
            self.run_model(["DEKP"])
            self.assertEqual(self.calls.call_count, 1)
            matched[self.ids[0]]["structure_sha256"] = "change"
            self.run_model(["DEKP"])
            self.assertEqual(len(self.calls.call_args.args[-1]), 1)
            matched[self.ids[0]]["chain"] = "B"
            self.run_model(["DEKP"])
            self.assertEqual(self.calls.call_count, 3)
            matched[self.ids[1]] = dict(structure_status="partial_chain")
            failed = self.run_model(["DEKP"])["DEKP"][self.ids[1]]
            self.assertFalse(failed["submitted"])
            self.assertIsNone(failed["kcat"])

    def test_model_failure_does_not_change_either_ranking(self):
        before = copy.deepcopy(self.m)

        def flaky(*args):
            if args[1] == "DLKcat":
                raise RuntimeError("temporary failure")
            return fake_dispatch(*args)

        self.calls.side_effect = flaky
        values = self.run_model(["DLKcat", "UniKP"])
        key = self.ids[0]
        self.assertEqual(values["DLKcat"][key]["status"], "execution_error")
        self.assertEqual(values["UniKP"][key]["status"], "ok")
        self.calls.side_effect = fake_dispatch
        self.assertEqual(self.run_model()["DLKcat"][key]["source"], "live")
        self.assertEqual(self.m, before)

    def test_missing_and_cropped(self):
        self.m["union"] = [candidate("X"), candidate("A" * 1001)]
        self.ids = [r["sequence_id"] for r in self.m["union"]]
        result = self.run_model(["UniKP"])["UniKP"]
        self.assertEqual(result[self.ids[0]]["status"], "invalid_input")
        self.assertEqual(result[self.ids[1]]["status"], "ok")
        self.assertEqual(result[self.ids[1]]["encoded_length"], 1001)
        self.assertEqual(len(self.calls.call_args.args[-1][0]["sequence"]), 1001)
        self.rx.pop("substrate_smiles")
        self.assertEqual(self.run_model()["DLKcat"][self.ids[0]]["status"], "input_pending")
        self.assertEqual(self.calls.call_count, 1)

    def test_tampered_metadata_never_reassigns_a_record(self):
        answers = self.run_model()["DLKcat"]
        key = answers[self.ids[0]]["prediction_key"]
        sidecar = self.root / "cache/DLKcat" / (key + ".json")
        p2.write_json(sidecar, {**p2.read(sidecar), "sequence_id": self.ids[1]})
        self.run_model()
        self.assertEqual(self.calls.call_count, 2)
        self.assertEqual([r["sequence_id"] for r in self.calls.call_args.args[-1]], self.ids[:1])

    def test_local_structure_replacement_and_unavailable_chain(self):
        from enzyme_miner import enzymind_p2_structures as structures

        self.enterContext(patch.object(structures, "P2", self.root))
        row = {**candidate("AG"), "coordinate_source": {"file": "structure_pdb_1aaa.pdb", "chain": "A"}}

        def resolve():
            return structures.resolve(row, self.root / "structures", roots=[self.root], online=False)

        path = self.root / "structure_pdb_1aaa.pdb"
        with patch.object(structures, "relative", side_effect=lambda p: p.name):
            body = pdb(["ALA", "GLY"])
            path.write_bytes(body)
            first = resolve()
            path.write_bytes(body.replace(b"   1.000", b"   2.500"))
            second = resolve()
            self.assertNotEqual(first["structure_sha256"], second["structure_sha256"])
            path.write_bytes(pdb(["ALA", "ALA"]))
            self.assertEqual(resolve()["structure_status"], "sequence_mismatch")

    def test_ui_opt_in_and_unambiguous_choice(self):
        from streamlit.testing.v1 import AppTest

        from enzyme_miner import enzymind_p2_ui as ui

        mining = {
            **self.m,
            "reaction": {"smiles": "CC.CCO>>C"},
            "p0_decision_input": {"candidate_ids": self.ids},
        }
        self.enterContext(patch.object(ui, "directory", return_value=self.root / "test"))
        submit = self.enterContext(patch.object(ui, "submit"))
        at = AppTest.from_string(
            "import streamlit as st\nfrom enzyme_miner.enzymind_p2_ui import show_p2\n"
            "st.session_state.mining_task=('demo',17)\nshow_p2(" + repr(mining) + ",'demo')",
            default_timeout=30,
        )
        at.run()
        self.assertFalse(at.exception)
        self.assertTrue(at.button[0].disabled)
        self.assertFalse(submit.called)
        at.selectbox(key="p2_target_test").select("CCO")
        at.multiselect(key="p2_models_test").set_value(["UniKP"])
        at.multiselect(key="p2_candidates_test").set_value([self.ids[1]])
        at.run()
        self.assertFalse(at.exception)
        self.assertFalse(at.button[0].disabled)
        self.assertFalse(submit.called)
        at.button[0].click().run()
        self.assertFalse(at.exception)
        submit.assert_called_once()
        self.assertEqual(submit.call_args.args[2:], ([self.ids[1]], ["UniKP"], "CCO"))
        self.assertFalse(self.calls.called)

    def test_tampered_sequence(self):
        self.m["union"][0]["sequence"] = "AAAG"
        with self.assertRaises(ValueError):
            self.run_model()
        self.calls.assert_not_called()
