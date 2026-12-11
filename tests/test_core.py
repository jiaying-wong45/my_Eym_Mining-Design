import asyncio
import json
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import joblib
from sklearn.ensemble import ExtraTreesClassifier

from enzyme_miner.agent import ReactionChoicesRequired, interpret
from enzyme_miner.api import app
from enzyme_miner.models import feature_matrix, predict_baselines, solubility_artifact
from enzyme_miner.pipeline import resolve, score, weights_valid
from enzyme_miner.sources import digest


class AgentTests(unittest.TestCase):
    def test_chinese_request_parameters(self):
        request = "请分析胞苷 → CTP，活性权重 0.7，可溶性权重 0.3，前 10 个"
        reaction, weights, limit = interpret(request)
        self.assertEqual(resolve(reaction)[0], "ctp")
        self.assertEqual(weights, {"kcat": 0.7, "solubility": 0.3})
        self.assertEqual(limit, 10)

    def test_reversible_lookup(self):
        _key, steps, _route = resolve("UTP + ADP -> UDP + ATP")
        self.assertEqual(steps[0]["id"], "ndk")

    def test_pareto_and_reweighting(self):
        evidence = {"evidence": "A", "reviewed": True, "exact_reaction_annotation": True}
        candidates = [
            {**evidence, "accession": "E1", "performance": {"kcat": 10, "km": 10}},
            {**evidence, "accession": "E2", "performance": {"kcat": 5, "km": 1}},
            {**evidence, "accession": "E3", "performance": {"kcat": 4, "km": 12}},
            {**evidence, "accession": "E4", "performance": {"kcat": 11}},
        ]
        result = score(candidates, weights_valid({"kcat": 9, "km": 1}))
        self.assertEqual(result[0]["accession"], "E1")
        result = score(candidates, weights_valid({"kcat": 1, "km": 9}))
        self.assertEqual(result[0]["accession"], "E2")
        self.assertEqual([row["pareto"] for row in result], [True, True, False, None])

    def test_solubility_artifact_requires_the_requested_host(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            ecoli = root / "solubility"
            yeast = root / "solubility_hosts" / "yeast"
            for folder, host in ((ecoli, "Escherichia coli"), (yeast, "Saccharomyces cerevisiae")):
                folder.mkdir(parents=True)
                (folder / "metrics.json").write_text(
                    json.dumps({"kind": "solubility", "expression_host": host}), encoding="utf-8",
                )
                (folder / "model.joblib").touch()
            self.assertEqual(solubility_artifact(root, "Escherichia coli")[0], ecoli / "model.joblib")
            self.assertEqual(solubility_artifact(root, " SACCHAROMYCES  CEREVISIAE ")[0], yeast / "model.joblib")
            self.assertIsNone(solubility_artifact(root, "Bacillus subtilis"))
            self.assertIsNone(solubility_artifact(root, ""))

    def test_unusable_artifact_does_not_mask_next_model_for_requested_host(self):
        rows = [{"sequence": "MACDEFGHI" * 4, "performance": {}},
                {"sequence": "MWVTSRQPN" * 4, "performance": {}}]
        features = feature_matrix(rows, "solubility")
        classifier = ExtraTreesClassifier(n_estimators=2, random_state=1).fit(features, [0, 1])
        with TemporaryDirectory() as directory:
            root = Path(directory)
            base = root / "results" / "models"
            for name, host in (
                ("solubility", "Escherichia coli"),
                ("solubility_hosts/01-yeast-invalid", "Saccharomyces cerevisiae"),
                ("solubility_hosts/02-yeast-working", "Saccharomyces cerevisiae"),
            ):
                folder = base / name
                folder.mkdir(parents=True)
                artifact = folder / "model.joblib"
                if name.endswith("invalid"):
                    artifact.write_bytes(b"invalid artifact")
                else:
                    joblib.dump(classifier, artifact)
                (folder / "metrics.json").write_text(json.dumps({
                    "kind": "solubility", "encoder": "composition", "expression_host": host,
                    "artifact_sha256": digest(artifact), "model_name": name, "target": "Soluble expression",
                }), encoding="utf-8")
            with patch("enzyme_miner.models.ROOT", root):
                matched = predict_baselines(rows, {"solubility": 1}, expression_host="酿酒酵母")["solubility"]
                self.assertEqual(matched["expression_host"], "Saccharomyces cerevisiae")
                self.assertEqual(matched["model_name"], "solubility_hosts/02-yeast-working")
                self.assertFalse(matched["fallback"])
                self.assertEqual([row["performance"]["solubility"] for row in rows], [0.0, 1.0])
                fallback = predict_baselines(rows, {"solubility": 1}, expression_host="Bacillus subtilis")["solubility"]
                self.assertEqual(fallback["expression_host"], "Escherichia coli")
                self.assertTrue(fallback["fallback"])

    def test_local_api(self):
        async def request(method, path, body=b""):
            messages = []

            async def receive():
                return {"type": "http.request", "body": body, "more_body": False}

            async def send(message):
                messages.append(message)

            scope = {
                "type": "http", "method": method, "scheme": "http", "path": path,
                "query_string": b"", "headers": [], "server": ("localhost", 8765),
                "client": ("127.0.0.1", 1234), "root_path": "",
            }
            await app(scope, receive, send)
            return messages[0]["status"], json.loads(messages[1]["body"])

        status, health = asyncio.run(request("GET", "/health"))
        self.assertEqual(status, 200)
        self.assertEqual(len(health["cases"]), 2)
        status, result = asyncio.run(request(
            "POST", "/research", b'{"request":"uridine + ATP -> UMP + ADP","limit":4}',
        ))
        self.assertEqual(status, 200)
        self.assertEqual(result["steps"][0]["id"], "nk")
        self.assertLessEqual(len(result["steps"][0]["candidates"]), 4)
        status, error = asyncio.run(request("POST", "/research", b'{"request":"unsupported"}'))
        self.assertEqual(status, 422)
        self.assertIn("error", error)
        choices = [{"rhea_id": 16603}]
        with patch("enzyme_miner.api.execute",
                   side_effect=ReactionChoicesRequired.for_multichannel("target", choices)) as run:
            status, pending = asyncio.run(request("POST", "/research", b'{"request":"target","seed_examples":"P04807"}'))
        self.assertEqual(status, 409)
        self.assertEqual(pending["status"], "reaction_confirmation_required")
        self.assertEqual(pending["steps"][0]["choices"], choices)
        self.assertTrue(run.call_args.kwargs["require_reaction_choices"])


if __name__ == "__main__":
    unittest.main()
