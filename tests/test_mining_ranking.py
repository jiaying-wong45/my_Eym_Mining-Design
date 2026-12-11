import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch

from enzyme_miner.agent import ReactionChoicesRequired, execute
from enzyme_miner.benchmarks import fingerprint
from enzyme_miner.compatibility.inputs import read_json
from enzyme_miner.mining_ranking import rank_scores, rerank_prefix, rerank_shortlist
from enzyme_miner.multichannel import store_channel
from enzyme_miner.reactions import ReactionAmbiguous
from enzyme_miner.sources import digest, write_json


class MiningRankingTests(unittest.TestCase):
    def test_reaction_confirmation_resumes_multichannel_with_adaptive_default(self):
        text = "D-木糖 → D-木酮糖"
        choices = [{"rhea_id": 22817}]
        report = {"workflow": "multichannel"}
        with patch("enzyme_miner.multichannel.execute_multichannel",
                   side_effect=[ReactionAmbiguous("suggestion", choices), report]) as mining:
            with self.assertRaises(ReactionChoicesRequired) as waiting:
                execute(text, require_reaction_choices=True)
            self.assertTrue(waiting.exception.steps[0]["resume_multichannel"])
            result = execute(text, confirmed_rhea=22817, require_reaction_choices=True)
        self.assertEqual(mining.call_args.args[0], "RHEA:22817")
        self.assertEqual(mining.call_args.kwargs["reranker"], "adaptive")
        self.assertTrue(mining.call_args.kwargs["strict"])
        self.assertFalse(mining.call_args.kwargs["confirm_reaction"])
        self.assertEqual(result["target_reaction"], text)
        self.assertEqual(result["trace"][0]["rhea_id"], 22817)

    def test_default_reranker_allows_auto_to_fall_through_to_analysis(self):
        with (patch("enzyme_miner.multichannel.execute_multichannel", return_value=None) as mining,
              patch("enzyme_miner.agent.interpret", side_effect=RuntimeError("analysis entered"))):
            with self.assertRaisesRegex(RuntimeError, "analysis entered"):
                execute("example")
            self.assertEqual(mining.call_args.kwargs["reranker"], "adaptive")
            with self.assertRaisesRegex(ValueError, "未进入多通道"):
                execute("example", r7_reranker="adaptive")

    def test_reranking_retains_protected_candidates(self):
        scores = {"R0": {"a": 2, "b": 1}, "R1": {"a": 0.9}, "R2": {"b": 20, "a": 10, "c": 5}}
        original = rank_scores(scores, protected_k=2)
        reranked = rank_scores(scores, "mmseqs2", protected_k=2)
        self.assertEqual([row["sequence_id"] for row in original["ranking"]], ["a", "b"])
        self.assertEqual([row["sequence_id"] for row in reranked["ranking"]], ["b", "a"])
        self.assertEqual([row["original_r7_rank"] for row in reranked["ranking"]], [2, 1])

    def test_tied_group_at_cutoff_stays_outside_protected_pool(self):
        ranking = rank_scores({"R0": dict.fromkeys(("c", "d", "e"), 1)}, "ezhit", protected_k=2)
        self.assertEqual(ranking["scored_count"], 3)
        self.assertEqual(ranking["ranking"], [])

    def test_prefix_refinement_changes_order_only_inside_first_three(self):
        scores = {"R4": {str(i): 1 / i for i in range(1, 103)}}
        ranking = rank_scores(scores)["ranking"]
        targets = {row["sequence_id"] for row in ranking if row["rank"] <= 10}
        with patch("enzyme_miner.mining_ranking.prefix_probabilities", return_value={"1": 0.5, "2": 0.8, "3": 0.2}):
            refinements = rerank_prefix(ranking, scores)
        self.assertTrue(refinements["applied"])
        self.assertEqual([(row["sequence_id"], row["rank"]) for row in ranking[:4]],
                         [("2", 1), ("1", 2), ("3", 3), ("4", 4)])
        self.assertEqual(targets, {row["sequence_id"] for row in ranking if row["rank"] <= 10})

    def test_specialist_tie_is_resolved_without_changing_the_first_candidate(self):
        specialist = {10: 2, 17: 3, 20: 1, 23: 3}
        ranking = [{"sequence_id": str(rank), "rank": rank,
                    "channel_ranks": {"R2": specialist[rank]} if rank in specialist else {}}
                   for rank in range(1, 26)]
        result = rerank_shortlist(ranking)
        self.assertTrue(result["applied"])
        self.assertEqual(ranking[0]["sequence_id"], "1")
        self.assertEqual(ranking[5]["sequence_id"], "17")
        self.assertEqual(result["admitted"], ["20", "17"])
        self.assertEqual(sum(row["rank"] <= 10 for row in ranking), 10)

    def test_specialist_agreement_keeps_current_shortlist(self):
        specialist = {1: 1, 10: 2, 17: 3}
        ranking = [{"sequence_id": str(rank), "rank": rank,
                    "channel_ranks": {"R2": specialist[rank]} if rank in specialist else {}}
                   for rank in range(1, 21)]
        result = rerank_shortlist(ranking)
        self.assertEqual(result, {"applied": False, "reason": "head_agreement"})
        self.assertEqual([row["rank"] for row in ranking], list(range(1, 21)))

    def test_agent_returns_shortlist_and_falls_back_on_unverified_model_scores(self):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            config_path = root / "config.json"
            index_path = root / "index.json"
            write_json(config_path, {"minimum_drfp_tanimoto": 0.2})
            write_json(index_path, {"reactions": []})
            a = {"sequence": "ACDE", "accession": "a", "sequence_id": fingerprint("ACDE")}
            b = {"sequence": "ACDF", "accession": "b", "sequence_id": fingerprint("ACDF")}
            target = "fixture", {"reaction": {"equation": "example reaction"}}

            def channel(args, _config, _cases, *, damaged=False):
                channel_path = args.output / "ezhit" / target[0] / "scores.json"
                receipts = {
                    "annotation": {"candidates": [{**a, "exact_reaction_annotation": True}, {
                        **b, "retrieval_evidence": [{"match_types": ["full_ec_annotation"]}]}]},
                    "reaction_similarity": {"candidates": [{**a, "evidence": [{"drfp_tanimoto": 0.9}]}]},
                    "homology": {"candidates": [{**b, "evidence": [{"type": "MMseqs2", "bitscore": 40}]}]},
                    "ezhit": {"candidates": [{**b, "evidence": {"probability": 0.8}}]},
                }
                result = {"status": "complete", "complete": True, **receipts[args.channel]}
                if args.channel == "ezhit":
                    write_json(channel_path, {a["sequence_id"]: {"probability": 0.3}, b["sequence_id"]: {"probability": 0.8}})
                    result["scores_sha256"] = digest(channel_path)
                    if damaged:
                        write_json(channel_path, {})
                store_channel(args.output, args.channel, target[0], lambda: result)

            with (patch("enzyme_miner.multichannel.ROOT", root),
                  patch("enzyme_miner.multichannel.AGENT_CONFIG", config_path),
                  patch("enzyme_miner.multichannel.agent_options",
                        side_effect=lambda *_: SimpleNamespace(output=root / "run", sources=root)),
                  patch("enzyme_miner.multichannel.drfp_path", return_value=index_path),
                  patch("enzyme_miner.multichannel.structure_inventory", return_value={}),
                  patch("enzyme_miner.multichannel.plan_agent_target", return_value=target),
                  patch("enzyme_miner.multichannel.structural_retrieval"),
                  patch("enzyme_miner.multichannel.default_library"),
                  patch("enzyme_miner.multichannel.with_full_domains", side_effect=lambda rows, *_: rows),
                  patch("enzyme_miner.multichannel.run_channel", side_effect=channel) as channels):
                result = execute("example", limit=1, workflow="multichannel", r7_reranker="ezhit")
                ranking = result["multichannel"]["r7_ranking"]
                self.assertEqual(ranking, read_json(root / "run" / "r7_ranking.json"))
                structure = result["multichannel"]["structure_review"]
                self.assertEqual(structure, read_json(root / "run" / "structure_review.json"))
                self.assertEqual(structure["reason"], "missing_directed_reaction")
                self.assertEqual(ranking["status"], "complete")
                self.assertEqual(ranking["applied_reranker"], "ezhit")
                self.assertEqual(ranking["channel_score_counts"]["R4"], 2)
                self.assertEqual(ranking["shortlist"][0]["accession"], "b")
                self.assertEqual(len(ranking["shortlist"]), 1)
                self.assertEqual(len(result["multichannel"]["union"]), 2)

                adaptive = execute("example", limit=1, workflow="multichannel")
                adaptive_rank = adaptive["multichannel"]["r7_ranking"]
                self.assertIsNone(adaptive_rank["fallback_reason"])
                self.assertEqual(adaptive_rank["requested_reranker"], "adaptive")
                self.assertEqual(adaptive_rank["adaptive_selection"]["reranker"], adaptive_rank["applied_reranker"])
                self.assertEqual(adaptive_rank["adaptive_selection"]["features"]["candidate_pool"], 2)
                self.assertEqual({row["sequence_id"] for row in adaptive_rank["ranking"]}, {a["sequence_id"], b["sequence_id"]})

                prefix = execute("example", limit=1, workflow="multichannel", r7_reranker="adaptive_prefix")
                self.assertEqual(prefix["multichannel"]["r7_ranking"]["prefix_refinement"],
                                 {"applied": False, "reason": "within_original_pool_budget"})

                channels.side_effect = lambda *args: channel(*args, damaged=True)
                fallback = execute("example", limit=1, workflow="multichannel", r7_reranker="ezhit")
                ranking = fallback["multichannel"]["r7_ranking"]
                self.assertEqual(ranking["status"], "partial")
                self.assertEqual(ranking["applied_reranker"], "r7")
                self.assertEqual(ranking["fallback_reason"], "incomplete_evidence")
