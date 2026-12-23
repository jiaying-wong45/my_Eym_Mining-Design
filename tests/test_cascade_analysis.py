import unittest
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from enzyme_miner.agent import execute
from enzyme_miner.checkpoints import Checkpoints
from enzyme_miner.review import METRICS, ranked_combinations


class CascadeAnalysisTests(unittest.TestCase):
    def test_confirmed_steps_run_and_are_reused_while_another_step_waits(self):
        equations = ("alpha -> beta", "beta + NADH -> gamma + NAD(+)", "beta + NAD(+) -> alpha + NADH")
        request = "；".join(equations)

        def plan():
            steps = [{"id": f"step_{index}", "label": f"第 {index} 步", "stage": index,
                      "role": "core", "equation": equation,
                      "rhea": [100 + index], "rhea_direction_id": 100 + index}
                     for index, equation in enumerate(equations, 1)]
            return "chain_fixture", steps, "explicit_chain"

        def single(target, *_args, **_options):
            accession = f"fixture-{target}"
            member = {"sequence_id": accession, "accession": accession, "name": accession,
                      "evidence": "A", "performance": {"kcat": 1.0, "tm": 40.0, "solubility": 0.5}}
            return {"candidate_pool": {"reaction": [member]},
                    "multichannel": {"complete": True, "union": [member],
                                     "overall_ranking": {"ranking": [{"sequence_id": accession}]}}}

        incomplete = plan()
        incomplete[1][1].update(resolution_error="请核对目标构型。", seed_recoverable=True, rhea=[])
        with (TemporaryDirectory() as directory, patch("enzyme_miner.agent.resolve_with_refresh") as resolve,
              patch("enzyme_miner.agent.recover_reactions"), patch("enzyme_miner.agent.suggest_reactions", return_value=[]),
              patch("enzyme_miner.agent.reaction_confirmation", return_value=[]),
              patch("enzyme_miner.multichannel.execute_multichannel", side_effect=single) as analyze):
            stages = Path(directory) / "stages"
            resolve.side_effect = [incomplete, plan()]
            first = execute(request, 2, require_reaction_choices=True, checkpoints=Checkpoints(stages / "initial"))
            self.assertEqual(first["workflow"], "cascade")
            self.assertEqual([args.args[0] for args in analyze.call_args_list], ["RHEA:101", "RHEA:103"])
            self.assertEqual([step["cascade_status"] for step in first["steps"]], ["ready", "pending", "ready"])
            self.assertEqual(first["steps"][2]["cascade_role"], "regeneration")
            self.assertEqual(first["combination_ranking"]["top_combinations"], [])
            self.assertEqual(first["cascade"]["pending_reactions"][0]["step"], "step_2")

            resumed = execute(request, 2, require_reaction_choices=True, checkpoints=Checkpoints(stages / "confirmed"))
            self.assertEqual([args.args[0] for args in analyze.call_args_list], ["RHEA:101", "RHEA:103", "RHEA:102"])
            self.assertEqual(resumed["cascade"]["pending_reactions"], [])
            ranking = resumed["combination_ranking"]
            self.assertEqual(ranking["objective"], "bottleneck")
            self.assertEqual(ranking["top_combinations"][0]["accessions"],
                             ("fixture-RHEA:101", "fixture-RHEA:102", "fixture-RHEA:103"))

    def test_bottleneck_heap_matches_exhaustive_order(self):
        def member(name, score, coverage):
            return {"accession": name, "score": score, "coverage": coverage, "scores": dict.fromkeys(METRICS)}

        pools = [[member("A", 1.0, 0.5), member("a", 0.5, 1.0)],
                 [member("B", 0.8, 0.8), member("b", 0.5, 0.7)],
                 [member("C", 0.3, 0.9), member("c", 0.2, 1.0)]]

        def expected_key(indices):
            rows = [pool[index] for pool, index in zip(pools, indices, strict=True)]
            return (-min(row["score"] for row in rows), -sum(row["score"] for row in rows),
                    -sum(row["coverage"] for row in rows), indices)

        positions = sorted(product(range(2), repeat=3), key=expected_key)
        expected = [tuple(pool[index]["accession"] for pool, index in zip(pools, indices, strict=True))
                    for indices in positions]
        ranked = list(ranked_combinations(pools, bottleneck=True))
        self.assertEqual([row["accessions"] for row in ranked], expected)
        self.assertEqual(ranked[0]["bottleneck_members"], [2])
