import unittest
from unittest.mock import patch

from enzyme_miner.screening import compare_certified, evaluate, rank, sequence_property_scorer
from enzyme_miner.screening_retrieval import recall_view


class HistoricalScreeningTests(unittest.TestCase):
    @patch("enzyme_miner.screening.property_scores")
    def test_sequence_cache_reuses_only_successful_target_independent_predictions(self, scorer):
        proteins = {"a": {"sequence": "AC"}, "b": {"sequence": "CD"}}

        def predictions(query, proteins, selected, metrics):
            metric, = metrics
            result = {key: {metric: 0.5} if key == "a" else {} for key in selected}
            return result, {"requested_candidate_metric_calls": len(selected), "models": {metric: "model"},
                            "wall_seconds": 0.0, "missing": {}}

        scorer.side_effect = predictions
        score = sequence_property_scorer()
        score({}, proteins, ["a", "b"], ("solubility",))
        values, trace = score({"other_reaction": True}, proteins, ["a", "b"], ("solubility",))
        self.assertEqual(scorer.call_args.args[2], ["b"])
        self.assertEqual(values, {"a": {"solubility": 0.5}, "b": {}})
        self.assertEqual(trace["cache_hits"], 1)
        score({}, proteins, ["a", "b"], ("kcat",))
        score({"other_reaction": True}, proteins, ["a", "b"], ("kcat",))
        self.assertEqual(scorer.call_args.args[2], ["a", "b"])

    @patch("enzyme_miner.screening.property_scores")
    def test_mixed_metric_cache_keeps_allocations_and_physical_calls_distinct(self, scorer):
        proteins = {key: {"family": "F", "source_accession": key, "sequence": key.upper()} for key in "ac"}
        specificity = {"a": (0.9, 0.01), "c": (0.3, 0.01)}

        def predict(query, proteins, accessions, metrics):
            values = {"kcat": 10.0, "tm": 45.0, "solubility": 0.5}
            return ({key: {metric: values[metric] for metric in metrics} for key in accessions},
                    {"requested_candidate_metric_calls": len(accessions) * len(metrics), "wall_seconds": 0.0,
                     "models": dict.fromkeys(metrics, "model"), "missing": {}})

        scorer.side_effect = predict
        replay = sequence_property_scorer()
        rank("fixed_budget", {}, proteins, specificity, 1, 1, scorer=replay)
        warm = rank("fixed_budget", {}, proteins, specificity, 1, 1, scorer=replay)
        cold = rank("fixed_budget", {}, proteins, specificity, 1, 1, scorer=sequence_property_scorer())
        self.assertEqual(warm["ranked"], cold["ranked"])
        self.assertEqual(warm["trace"]["allocated_candidate_metric_calls"], 3)
        self.assertEqual(warm["trace"]["requested_candidate_metric_calls"], 1)
        self.assertEqual(warm["trace"]["cache_hits"], 2)
        self.assertEqual(cold["trace"]["requested_candidate_metric_calls"], 3)

    def test_retrieval_does_not_count_unlabelled_catalogue_entries_as_negatives(self):
        pool = {"seen": {"channels": ["ec"], "records": {"A": {"Catalytic activity": "PubMed:12345"}}},
                "unknown": {"channels": ["ec"], "records": {"B": {"Catalytic activity": ""}}}}
        view = recall_view(list(pool), pool, {"seen": ("assay", "GH1")}, {"assay": "detected"}, "12345")
        self.assertEqual(view["known_active_recall"], 1.0)
        self.assertEqual(view["assay_status_counts"], {"detected": 1})
        self.assertEqual(view["without_resolved_assay_label"], 1)
        self.assertTrue(view["roster_matches"][0]["catalogue_comment_mentions_assay_pmid"])

    @patch("enzyme_miner.screening.property_scores")
    def test_bounded_top_k_preserves_ties_and_skips_impossible_candidates(self, scorer):
        proteins = {key: {"family": "F", "source_accession": key, "sequence": seq}
                    for key, seq in zip("abc", "ACD", strict=True)}
        values = {"a": {"kcat": 1_000, "tm": 50, "solubility": .5},
                  "b": {"kcat": 1_000, "tm": 50, "solubility": .5},
                  "c": {"kcat": .001, "tm": 100, "solubility": 1.0}}

        def mock_predictions(query, proteins, selected, metrics):
            return ({key: {metric: values[key][metric] for metric in metrics} for key in selected},
                    {"requested_candidate_metric_calls": len(selected) * len(metrics)})

        scorer.side_effect = mock_predictions
        full = rank("property_fusion", {}, proteins, {}, k=1, budget=0)
        bounded = compare_certified({}, proteins, 1, full)
        self.assertTrue(bounded["verified_against_full_pool"])
        self.assertEqual(bounded["calls"], 7)
        self.assertEqual(bounded["full_pool_calls"], 9)

    def test_unmeasured_does_not_become_negative_or_backfill_top_k(self):
        query = {"observations": {"a": "unmeasured", "b": "detected", "c": "not_detected"}}
        ranked = [{"accession": key, "score": score} for key, score in zip("abc", (0.9, 0.8, 0.1))]
        metrics = evaluate(query, ranked, k=1)
        self.assertEqual(metrics["phenotyped"], 2)
        self.assertEqual(metrics["assay_non_detections"], 1)
        self.assertEqual(metrics["AUROC"], 1.0)
        self.assertNotIn("Hit@1", metrics)

    def test_ties_and_quantitative_readout(self):
        query = {"observations": {"a": "detected", "b": "not_detected"},
                 "assay_readout": {"a": 10.0, "b": 0.0}}
        ranked = [{"accession": key, "score": 0.5} for key in "ab"]
        metrics = evaluate(query, ranked, k=1)
        self.assertEqual(metrics["Hit@1"], 0.5)
        self.assertEqual(metrics["ExpectedActives@1"], 0.5)
        self.assertEqual(metrics["top_k_mean_assay_readout"], 5.0)
        self.assertIsNone(metrics["kcat_ndcg"])

    def test_background_corrected_readout_retains_signed_values(self):
        query = {"observations": {"a": "not_detected", "b": "detected"},
                 "assay_readout": {"a": -0.03, "b": 0.33}}
        ranked = [{"accession": key, "score": 0.5} for key in "ab"]
        metrics = evaluate(query, ranked, k=1)
        self.assertAlmostEqual(metrics["top_k_mean_assay_readout"], 0.15)
        self.assertNotIn("assay_readout_ndcg", metrics)

    @patch("enzyme_miner.screening.property_scores")
    def test_adaptive_and_fixed_use_the_same_budget_with_different_selections(self, scorer):
        proteins = {key: {"family": "F", "source_accession": key, "sequence": seq}
                    for key, seq in zip("abcd", "ACDE", strict=True)}
        scores = {"a": (0.90, 0.01), "b": (0.60, 0.01), "c": (0.58, 0.10), "d": (0.1, 0.02)}
        scorer.side_effect = lambda query, proteins, selected, metrics: ({key: {} for key in selected}, {})
        fixed = rank("fixed_budget", {}, proteins, scores, k=2, budget=1)
        adaptive = rank("adaptive", {}, proteins, scores, k=2, budget=1)
        self.assertEqual(fixed["trace"]["selected_accessions"], ["a"])
        self.assertEqual(adaptive["trace"]["selected_accessions"], ["c"])
        self.assertEqual(len(adaptive["ranked"]), len(proteins))

    @patch("enzyme_miner.screening.property_scores")
    def test_properties_are_not_allocated_by_outcome_bearing_identifiers(self, scorer):
        def selected(names):
            proteins = {key: {"family": "F", "source_accession": key, "sequence": seq}
                        for key, seq in zip(names, "AC", strict=True)}
            scores = dict.fromkeys(proteins, (0.5, 0.02))
            result = rank("fixed_budget", {}, proteins, scores, k=1, budget=1)
            key, = result["trace"]["selected_accessions"]
            return proteins[key]["sequence"]

        scorer.side_effect = lambda query, proteins, selected, metrics: ({key: {} for key in selected}, {})
        self.assertEqual(selected(("EH1(72)", "EH145(1)")), selected(("EH145(1)", "EH1(72)")))
