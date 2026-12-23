import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

from tools.cci_job import JobStopped

from enzyme_miner.benchmarks import fingerprint
from enzyme_miner.enzymind_experts import workbench_decision
from enzyme_miner.enzymind_runtime import (
    ExactScoreCache, ModelIdentity, ModelProvider, RuntimeExperts, make_request, make_response,
    validate_request,
)


class EnzyMindRuntimeTests(unittest.TestCase):
    reaction = {"rhea_direction": 12, "smiles": "CCO>>CC=O", "lab_label": "private-label"}
    identity = ModelIdentity("EzHit", "test-1", "a" * 64, "reaction_match", "model_score")
    candidates = [
        {"sequence_id": fingerprint(sequence), "sequence": sequence, "accession": "example", "lab_label": 1}
        for sequence in ("AAAA", "TTTT", "GGGG")
    ]

    def setUp(self):
        self.ids = tuple(row["sequence_id"] for row in self.candidates)

    def runtime(self, worker=None, *, identity=None, reaction=None, source="live", cache=None, batch_size=256):
        identity = self.identity if identity is None else identity
        return RuntimeExperts(
            self.reaction if reaction is None else reaction, self.candidates,
            {identity.name: ModelProvider(identity, worker, source=source, batch_size=batch_size)}, cache=cache,
        )

    def test_request_contains_only_verified_identity_and_requested_sequences(self):
        request = make_request(self.identity, self.reaction, reversed(self.candidates))
        self.assertEqual(request, make_request(self.identity, self.reaction, self.candidates))
        self.assertEqual(validate_request(json.loads(json.dumps(request))), request)
        self.assertNotIn("lab_label", json.dumps(request))
        self.assertNotIn("accession", json.dumps(request))
        reversed_reaction = {"rhea_direction": 13, "smiles": "CC=O>>CCO"}
        self.assertNotEqual(request["request_id"],
                            make_request(self.identity, reversed_reaction, self.candidates)["request_id"])
        request["candidates"][0]["sequence"] = "CCCC"
        with self.assertRaises(ValueError):
            validate_request(request)

    def test_worker_and_cache_metrics_preserve_partial_outcomes(self):
        calls = []

        def worker(request):
            keys = [row["sequence_id"] for row in request["candidates"]]
            calls.append(keys)
            return make_response(request, {key: 0 for key in keys if key != self.ids[0]}, source="live",
                                 failures={self.ids[0]: "unsupported_input"} if self.ids[0] in keys else None)

        with TemporaryDirectory() as temporary:
            cache = ExactScoreCache(Path(temporary) / "scores.sqlite")
            runtime = self.runtime(worker, cache=cache, batch_size=2)
            self.assertEqual(runtime.fetch("EzHit", self.ids), {self.ids[1]: 0, self.ids[2]: 0})
            trace = runtime.trace[-1]
            self.assertEqual([trace["logical_requests"], trace["actual_predictions"], trace["cache_hits"],
                              trace["failed_candidates"], trace["provider_calls"]], [3, 2, 0, 1, 2])
            self.assertEqual(trace["failure_reasons"], {"unsupported_input": 1})
            self.assertEqual(runtime.outcomes["EzHit"][self.ids[0]]["source"], "unavailable")

            reused = self.runtime(cache=cache)
            self.assertEqual(reused.fetch("EzHit", self.ids), {self.ids[1]: 0, self.ids[2]: 0})
            trace = reused.trace[-1]
            self.assertEqual([trace["source"], trace["actual_predictions"], trace["cache_hits"],
                              trace["failed_candidates"], trace["provider_calls"]], ["archive", 0, 2, 1, 0])
            self.assertEqual(reused.outcomes["EzHit"][self.ids[1]]["origin_source"], "live")
            self.assertIsNone(trace["actual_seconds"])
            self.assertEqual(len(calls), 2)

    def test_workbench_fixed_and_adaptive_decisions_reuse_the_same_live_batch(self):
        calls = []

        def worker(request):
            calls.append(request["request_id"])
            return make_response(request, {key: rank / 3 for rank, key in enumerate(self.ids)}, source="live")

        mining = {"reaction": self.reaction, "union": self.candidates, "channels": {}, "structure_review": {}}
        with TemporaryDirectory() as temporary:
            result = workbench_decision(mining, Path(temporary) / "absent.json", k=2,
                                        model_providers={"EzHit": ModelProvider(self.identity, worker)})
        self.assertEqual(len(calls), 1)
        self.assertEqual(result["model_evidence"]["EzHit"]["actual_predictions"], 3)
        adaptive = result["model_requests"]["adaptive"][0]
        self.assertEqual((adaptive["source"], adaptive["actual_predictions"], adaptive["cache_hits"]),
                         ("same_run_reuse", 0, 3))
        self.assertEqual(result["rankings"]["V6"][:2], [self.ids[2], self.ids[1]])

    def test_cache_does_not_cross_model_version_or_reaction_direction(self):
        def worker(request):
            return make_response(request, {row["sequence_id"]: 0.25 for row in request["candidates"]},
                                 source="archive")

        with TemporaryDirectory() as temporary:
            cache = ExactScoreCache(Path(temporary) / "scores.sqlite")
            archived = self.runtime(worker, source="archive", cache=cache)
            self.assertEqual(len(archived.fetch("EzHit", self.ids)), 3)
            self.assertEqual(archived.trace[-1]["actual_batches"], 0)
            self.assertEqual(archived.trace[-1]["archive_predictions"], 3)
            self.assertEqual(archived.trace[-1]["cache_hits"], 3)

            bumped = ModelIdentity("EzHit", "test-2", "a" * 64, "reaction_match", "model_score")
            cases = (
                self.runtime(identity=bumped, cache=cache),
                self.runtime(reaction={"rhea_direction": 13, "smiles": "CC=O>>CCO"}, cache=cache),
                self.runtime(reaction={"rhea_direction": 12, "smiles": "CC=O>>CCO"}, cache=cache),
            )
            for runtime in cases:
                self.assertEqual(runtime.fetch("EzHit", self.ids), {})
                self.assertEqual(runtime.trace[-1]["source"], "unavailable")

    def test_wrong_source_or_score_identity_is_rejected_as_a_batch(self):
        def response(request):
            return make_response(request, {row["sequence_id"]: 0.125 for row in request["candidates"]}, source="live")

        def wrong_source(request):
            return {**response(request), "source": "archive"}

        def wrong_candidate(request):
            result = response(request)
            result["predictions"][0]["sequence_id"] = "3" * 64
            return result

        def wrong_score(request):
            result = response(request)
            result["predictions"][0]["score"] = float("nan")
            return result

        def wrong_provenance(request):
            result = response(request)
            result["model"]["revision"] = "other"
            return result

        for worker in (wrong_source, wrong_candidate, wrong_score, wrong_provenance):
            with self.subTest(worker=worker.__name__):
                runtime = self.runtime(worker)
                self.assertEqual(runtime.fetch("EzHit", self.ids), {})
                self.assertEqual(runtime.trace[-1]["reason"], "invalid_worker_response")
                self.assertEqual(runtime.trace[-1]["provider_calls"], 1)
                self.assertEqual(runtime.trace[-1]["actual_batches"], 0)

    def test_worker_failure_and_cancellation_are_distinct(self):
        def failed(request):
            raise RuntimeError("operator-private-diagnostic")

        runtime = self.runtime(failed)
        self.assertEqual(runtime.fetch("EzHit", self.ids), {})
        self.assertEqual(runtime.trace[-1]["reason"], "worker_failed")
        self.assertNotIn("operator-private-diagnostic", json.dumps(runtime.trace))

        def cancelled(request):
            raise JobStopped

        with self.assertRaises(JobStopped):
            self.runtime(cancelled).fetch("EzHit", self.ids)

    def test_json_worker_can_run_in_an_isolated_trusted_process(self):
        command = [
            sys.executable, "-c",
            "import json,sys; r=json.load(sys.stdin); "
            "o={k:r[k] for k in ('schema','model','reaction','request_id')}; "
            "o.update(source='live',predictions=[dict(sequence_id=x['sequence_id'],status='ok',score=0.5) "
            "for x in r['candidates']]); print(json.dumps(o))",
        ]

        def worker(request):
            result = subprocess.run(command, input=json.dumps(request), text=True, capture_output=True,
                                    check=True, timeout=10)
            return json.loads(result.stdout)

        runtime = self.runtime(worker)
        self.assertEqual(runtime.fetch("EzHit", self.ids), dict.fromkeys(self.ids, 0.5))
        self.assertEqual(runtime.trace[-1]["actual_batches"], 1)


if __name__ == "__main__":
    unittest.main()
