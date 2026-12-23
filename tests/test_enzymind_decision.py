import unittest
from math import inf, nan

from enzyme_miner.enzymind_decision import C, E, ORDER, S, T, decisions, percentiles, replay


class EnzyMindDecisionTests(unittest.TestCase):
    def test_appendix_example(self):
        ids = tuple("abcdef")
        scores = {
            E: dict(zip(ids, [4, 5, 6, 2, 1, 3])),
            T: dict(zip(ids, [5, 4, 2, 1, 6, 3])),
            C: dict(zip(ids, [2, 1, 5, 3, 6, 4])),
            S: dict(zip(ids, [6, 5, 2, 3, 1, 4])),
        }
        result = replay(ids, 2, lambda model, keys: scores[model], True)
        self.assertEqual(result["fixed"][:2], ["a", "b"])
        self.assertEqual(result["robust"][:2], ["a", "c"])
        self.assertEqual(result["votes"], {"a": 3, "b": 1, "c": 2, "d": 0, "e": 2, "f": 0})
        self.assertEqual(result["requests"], 24)
        self.assertEqual(result["runs"], 4)
        self.assertEqual(result, replay(reversed(ids), 2, lambda model, keys: scores[model], True))

    def test_two_trajectories_do_not_peek_or_repeat(self):
        ids = tuple("abcd")
        observed = dict(zip(ids, [3, 2, 1, 0]))
        fixed_history, adaptive_history = [], []

        def fixed_fetch(model, keys):
            self.assertEqual(keys, ids)
            fixed_history.append(model)
            return observed

        def adaptive_fetch(model, keys):
            self.assertEqual(keys, ids)
            self.assertIn(model, {E, T})
            adaptive_history.append(model)
            return observed

        result = decisions(reversed(ids), 2, fixed_fetch, adaptive_fetch)
        self.assertEqual(fixed_history, list(ORDER))
        self.assertEqual(adaptive_history, [E, T])
        self.assertEqual(result["fixed"]["requests"], 16)
        self.assertEqual(result["adaptive"]["requests"], 8)
        self.assertEqual(result["adaptive"]["stop"], "stable")
        self.assertEqual(result["rankings"]["V4"][:2], result["rankings"]["V6"][:2])
        self.assertEqual(set(result["ranking_seconds"]), {"V3", "V4", "V5", "V6"})

    def test_boundary_tie_and_single_model_prevent_early_stop(self):
        ids = tuple("abcd")
        tied = dict(zip(ids, [3, 2, 2, 0]))
        boundary = replay(ids, 2, lambda model, keys: tied, True)
        single = replay(ids, 2, lambda model, keys: tied if model == E else {}, True)
        for result in (boundary, single):
            self.assertEqual(result["stop"], "exhausted")
            self.assertEqual(result["requests"], 16)
            self.assertEqual(result["fixed"][:2], ["a", "b"])
        self.assertEqual(single["fixed"], single["robust"])
        self.assertEqual(single["runs"], 0)

    def test_preserves_partial_candidates_and_short_rankings(self):
        ids = tuple("abcdef")
        scores = {E: {"a": 3, "b": 0, "c": nan}, T: {"a": 5}, C: {"a": 7, "d": 7}, S: {"e": inf}}
        result = replay(ids, 3, lambda model, keys: scores[model], True)
        self.assertEqual(result["fixed"], ["a", "b"])
        self.assertEqual(result["unranked"], ["c", "d", "e", "f"])
        self.assertEqual([(model, size) for model, size, *_ in result["trace"]], [(E, 2), (T, 0), (C, 0), (S, 0)])
        self.assertEqual(result["requests"], 24)
        self.assertFalse(result["stable"])
        all_invalid = replay(ids, 3, lambda model, keys: {}, True, 2)
        self.assertEqual(all_invalid["fixed"], [])
        self.assertEqual(all_invalid["unranked"], list(ids))
        self.assertEqual(all_invalid["stop"], "budget")

    def test_third_model_is_s_when_t_changes_more_candidates(self):
        ids = tuple("abcd")
        scores = {E: dict(zip(ids, [3, 2, 1, 0])), T: dict(zip(ids, [0, 3, 2, 1])), S: {}}
        result = replay(ids, 1, lambda model, keys: scores[model], True, 3)
        self.assertEqual([step[0] for step in result["trace"]], [E, T, S])
        self.assertEqual(result["trace"][1][2], {E: 0, T: 1})
        self.assertEqual(result["requests"], 12)
        self.assertEqual(result["stop"], "budget")

    def test_percentiles_average_ties_and_keep_real_zeros(self):
        self.assertEqual(percentiles("abcde", dict(a=0, b=3, c=3, e=nan)), {"a": 0.0, "b": 0.75, "c": 0.75})
        self.assertEqual(percentiles("ab", dict(a=0, b=0)), {})


if __name__ == "__main__":
    unittest.main()
