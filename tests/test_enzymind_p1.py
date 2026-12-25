"""Policy, export and independent adapter contracts. Production checks use the real CLIs."""
from concurrent.futures import CancelledError
from copy import deepcopy
import csv
import hashlib
import io
from pathlib import Path
import tempfile
import unittest
from unittest.mock import Mock, patch

from enzyme_miner.enzymind_decision import AUX_POLICY, C, E, ORDER, PRIMARY, S, T, decisions, replay
from enzyme_miner.enzymind_experts import workbench_decision
from enzyme_miner.enzymind_p0 import attach_auxiliary
from enzyme_miner.enzymind_p0_report import auxiliary_scores, decision_rows, rows_csv
from enzyme_miner.enzymind_p1 import MODELS, predict_p1
from tools.cci_job import JobStopped
from tools.enzymind_p1_worker import compare_author, parse_output


class AuxiliaryTest(unittest.TestCase):
    ids = "abcde"

    def fetch(self, name, ids):
        return dict(zip(ids, [0, 1, 3, 2, 4] if name == T else range(5)))

    def setUp(self):
        self.base = decisions(self.ids, 2, self.fetch, self.fetch, eligible=PRIMARY)
        self.base.update(policy=AUX_POLICY, candidate_ids=list(self.ids), k=2)
        self.pool = {k: {"sequence_id": k} for k in self.ids}

    def test_adaptive_third_and_stable_stop(self):
        historical = replay(self.ids, 2, self.fetch, True)
        self.assertEqual([t[0] for t in historical["trace"]], [E, T, S, C])
        self.assertEqual(historical, replay(self.ids, 2, self.fetch, True, eligible=ORDER))
        for group in ("fixed", "adaptive"):
            record = self.base[group]
            self.assertEqual([x[0] for x in record["trace"]], list(PRIMARY))
            self.assertEqual(record["runs"], 3)
        early = replay(self.ids, 2, lambda m, ids: self.fetch(E, ids), True, eligible=PRIMARY)
        self.assertEqual((early["stop"], len(early["trace"])), ("stable", 2))

    def test_auxiliary_never_changes_votes_or_rankings(self):
        original = deepcopy(self.base)
        for value in (0, -1.25, 1.5, float("nan"), float("inf"), False):
            result = {"a": dict(status="ok", source="live", score=value),
                      "b": dict(status="error", source="live", score=3),
                      "c": dict(status="ok", source="unknown", score=0),
                      "outside": dict(status="ok", source="live", score=1)}
            fetch = Mock(return_value=(result, {}))
            updated = attach_auxiliary(self.base, fetch)
            self.assertEqual(auxiliary_scores(updated), {"a": value} if type(value) != bool and value in (0,-1.25,1.5) else {})
            self.assertEqual(original, {k: updated[k] for k in original})
            self.assertIs(attach_auxiliary(updated, fetch), updated)
            fetch.assert_called_once_with(tuple(self.ids))
        for fetch in (Mock(side_effect=RuntimeError("unavailable")), Mock(return_value=({}, {}))):
            saved = attach_auxiliary(self.base, fetch)
            self.assertEqual(auxiliary_scores(saved), {})
            self.assertEqual(original, {k: saved[k] for k in original})
        self.assertEqual(original, self.base)
        for exc in (JobStopped, CancelledError):
            with self.assertRaises(exc):
                attach_auxiliary(self.base, Mock(side_effect=exc("stop")))

    def test_export_only_current_range_and_no_auxiliary_diagnostics(self):
        for method in ("V3", "V4", "V5", "V6"):
            order = self.base["rankings"][method]
            for pos in (1, 3):
                item = {order[pos]: dict(score=-2.0, status="ok", source="receipt")}
                saved = attach_auxiliary(self.base, lambda ids: (item, {"error": "private detail"}))
                text = rows_csv(decision_rows(self.pool, saved, method))
                self.assertNotIn("private detail", text)
                self.assertNotIn("EZSpecificity_reason", text)
                self.assertIn("CatPred_reason", text)
                if pos == 1:
                    rows = list(csv.DictReader(io.StringIO(text)))
                    self.assertEqual([r["EZSpecificity_aux_logit"] for r in rows], ["", "-2.0"])
                else:
                    self.assertNotIn(S, text)

    def test_app_only_shows_valid_detail_even_when_outside_top(self):
        from streamlit.testing.v1 import AppTest
        from enzyme_miner.sources import ROOT
        app = (ROOT/"app.py").read_text(encoding="utf8").split("st.set_page_config(", 1)[0]
        outside = self.base["rankings"]["V6"][-1]
        with tempfile.TemporaryDirectory() as folder:
            mining = {"artifact_directory":folder, "p0_decision_input":{"candidate_ids":list(self.ids)},
                      "reaction":{"input":"fixture"}}
            for present in (False, True):
                values = {outside:dict(score=0, status="ok", source="archive")} if present else {}
                decision = attach_auxiliary(self.base, lambda ids: (values, {"error":"private detail"}))
                source = app + f"\nshow_live_decision_preview({decision!r}, {self.pool!r}, key='check', mining={mining!r})"
                at = AppTest.from_string(source, default_timeout=30).run()
                self.assertFalse(at.exception)
                text = "\n".join(str(x.value) for group in (at.text,at.caption,at.warning) for x in group)
                self.assertNotIn("private detail", text)
                self.assertEqual(S in text, present)
                self.assertEqual(any("底物特异性参考" in e.label for e in at.expander), present)
                if present:
                    self.assertIn(outside + " · 底物特异性参考 · EZSpecificity · 0 logit", text)
                self.assertTrue(all(S not in str(frame.value.columns) for frame in at.dataframe))

    def test_legacy_snapshot_cannot_supply_new_ranks(self):
        mining = {"union": list(self.pool.values()), "channels": {}, "structure_review": {}}
        fake = {**self.base, "policy": None, "rounds": 3, "adaptive": {"fixed":["z"], "robust":["z"]}}
        with patch("enzyme_miner.mining_ranking.load_ezhit_scores", return_value=({}, {})):
            updated = workbench_decision(mining, "unused", method="V6", k=2, policy=AUX_POLICY, previous=fake)
        self.assertNotIn("z", updated["rankings"]["V6"])
        self.assertNotIn(S, updated["model_evidence"])
        self.assertNotIn(S, updated["missing_models"])
        self.assertEqual(fake["adaptive"]["robust"], ["z"])


class IndependentPredictionTest(unittest.TestCase):
    def test_cli_id_mapping_range_and_precision(self):
        ids = {"a":{"sequence":"M" * 1745}, "b":{"sequence":"C"}}
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "out.csv"
            header = "sid,fasta,predicted_solubility\n"
            path.write_text(header + "b,C,0\na," + "M"*1022 + ",0.34567891456789\n")
            self.assertEqual(parse_output("NetSolP", path, ids), {"b":0, "a":0.34567891456789})
            for line in ("b,A,0", "b,C,1.1", "b,C,nan", "b,C,-1", "b,C,0\nb,C,1", "c,C,0"):
                path.write_text(header + line + "\n")
                with self.assertRaises(ValueError):
                    parse_output("NetSolP", path, ids)
            path.write_text("ID\tPredicted Tm [°C]\nb\t42.12\na\t65.01\n", encoding="utf8")
            self.assertEqual(parse_output("TmProt", path, ids), {"a":65.01, "b":42.12})
        compare_author("NetSolP", {"a":0.5}, {"a":0.50000001})
        for name, value in (("TmProt", 0.50000001), ("NetSolP", 0.5001)):
            with self.assertRaises(ValueError):
                compare_author(name, {"a":0.5}, {"a":value})

    def test_isolated_combined_reordered_cached_and_changed_weights(self):
        rows = [dict(sequence=s, sequence_id=hashlib.sha256(s.encode()).hexdigest())
                for s in ("A"*1745,"M"*12)]
        ids = [r["sequence_id"] for r in rows]
        mining = {"union":rows + [dict(rows[0], accession="alias")], "performance": 5,
                  "overall_ranking":{"ranking":list(reversed(ids))}, "decision_ranking":{"rankings":{"V6":ids}}}
        before = deepcopy(mining)
        config = {m:dict(assets={"weight":"1"*64}, version="v1", threads=1, batch_size=39) for m in MODELS}

        def dispatch(name, batch, *args):
            self.assertEqual(len(batch), 2)
            return {"results":{r["sequence_id"]:dict(status="ok", score=(51 if name=="TmProt" else 0.25),
                    input_length=min(1022,len(r["sequence"]))) for r in reversed(batch)}}

        with tempfile.TemporaryDirectory() as tmp, patch("enzyme_miner.enzymind_p1._dispatch", side_effect=dispatch) as call:
            for name in MODELS:
                group = predict_p1(mining, ids+ids, {name:config[name]}, tmp)[name]
                self.assertEqual(group[ids[0]]["input_length"], 1022)
                self.assertEqual(group[ids[1]]["source"], "native")
                self.assertEqual(mining, before)
            combined = predict_p1(mining, ids[::-1], config, tmp)
            self.assertEqual(call.call_count, 2)
            self.assertEqual(combined["NetSolP"][ids[0]]["host"], "E. coli")
            for group in combined.values():
                self.assertTrue(all(r["source"] == "exact_cache" for r in group.values()))
            config["TmProt"]["assets"]["weight"] = "2"*64
            predict_p1(mining, ids, config, tmp)
            self.assertEqual(call.call_count, 3)
            config["NetSolP"]["version"] = "v2"
            predict_p1(mining, ids, config, tmp)
            self.assertEqual(call.call_count, 4)
            self.assertEqual(mining, before)
