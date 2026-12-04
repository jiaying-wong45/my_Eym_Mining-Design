import json
import unittest
from unittest.mock import patch

from enzyme_miner.activity import resolve_reactants
from enzyme_miner.agent import PredictionMaterialsRequired, execute, finish_prediction_review
from enzyme_miner.prediction_materials import structure_material


class PredictionReviewTests(unittest.TestCase):
    def test_water_and_oxygen_aliases_resolve(self):
        reaction = {"equation": "ethanol + O2 + H2O -> acetate", "rhea": []}
        self.assertEqual(resolve_reactants(reaction)[-2:], [("o2", 15379), ("h2o", 15377)])

    def test_activity_review_pauses_ranking_and_can_resume_either_way(self):
        equation = "ethanol + O2 -> acetaldehyde + H2O2"
        step = {"id": "reaction", "label": "Test step", "equation": equation, "rhea": [], "role": "core",
                "query_rows": {}, "discovery_method": "rhea"}
        protein = {"accession": "TESTPROT", "sequence": "AKDT", "evidence": "B", "reviewed": True,
                   "exact_reaction_annotation": False, "performance": {"tm": 55},
                   "performance_evidence": {"tm": {"origin": "exploratory_baseline"}}}
        issue = {"name": "ethanol", "reason": "missing_structure", "position": 0, "chebi": "CHEBI:16236"}
        activity = {"reactants": [{"name": "oxygen", "smiles": "O=O", "position": 1}], "substrate": "",
                    "missing_reactants": ["ethanol"], "reactant_issues": [issue], "conditions": [None, None]}
        step.update(candidates=[protein], performance_prediction={
            "models": ["tm"], "missing_models": ["kcat"], "complete_scores": 0, "candidate_count": 1,
            "missing_reasons": {"kcat": "试验缺项"}, "activity_context": activity,
        })
        draft = {"case": "test", "steps": [step], "candidate_pool": {"reaction": [protein]}, "limit": 1,
                 "benchmark": {"eligible": 0}, "weights": {"kcat": 0.5, "tm": 0.5},
                 "expression_host": None, "requested_expression_host": None, "compatibility": None,
                 "applied_exploratory_models": {}}
        with patch("enzyme_miner.agent.resolve_with_refresh", return_value=("test", [step], "open_reaction")), \
                patch("enzyme_miner.agent.run", return_value=draft), \
                patch("enzyme_miner.agent.prepare_ranking") as rank:
            with self.assertRaises(PredictionMaterialsRequired) as pending:
                execute(equation, exploratory_models=True, require_prediction_review=True, sync_literature=False)
            rank.assert_not_called()

        request, = pending.exception.requests
        self.assertEqual((request["metric"], request["reason"], request["count"]), ("kcat", "试验缺项", 1))
        self.assertEqual(request["structures"], [issue])
        checkpoint = json.loads(json.dumps(pending.exception.checkpoint, allow_nan=False))
        skipped = finish_prediction_review(checkpoint, structures={})
        self.assertEqual(skipped["combination_ranking"]["count"], 1)
        self.assertNotIn("kcat", skipped["candidate_pool"]["reaction"][0]["performance"])
        self.assertTrue(any(event["status"] == "skipped" for event in skipped["tool_trace"]))

        def predict(rows, weights, *, activity, missing_reasons):
            self.assertEqual(set(weights), {"kcat"})
            self.assertEqual(activity["substrate"], "CCO.O=O")
            rows[0]["performance"]["kcat"] = 7
            rows[0]["performance_evidence"]["kcat"] = {"origin": "exploratory_baseline"}
            return {"kcat": {}}

        supplement = structure_material("CCO", "Test source", issue, False)
        with patch("enzyme_miner.models.predict_baselines", side_effect=predict) as run:
            completed = finish_prediction_review(checkpoint, structures={"reaction": {"0": supplement}})
        self.assertEqual(run.call_count, 1)
        self.assertEqual(completed["candidate_pool"]["reaction"][0]["performance"], {"tm": 55, "kcat": 7})
        self.assertEqual(completed["steps"][0]["performance_prediction"]["complete_scores"], 1)
        self.assertEqual(completed["steps"][0]["candidates"][0]["performance"]["kcat"], 7)
        self.assertNotIn("combination_ranking", checkpoint["result"])

    def test_supplied_material_must_pass_structure_checks(self):
        issue = {"name": "water", "chebi": "CHEBI:15377"}
        for value, source in [("CHEBI:15379", ""), ("C(C", "Test source"), ("O", "")]:
            with self.subTest(value=value, source=source), self.assertRaises(ValueError):
                structure_material(value, source, issue, False)
        left = structure_material("C[C@H](O)C(=O)O", "Test source", issue, False)
        right = structure_material("C[C@@H](O)C(=O)O", "Test source", issue, False)
        unspecified = structure_material("CC(O)C(=O)O", "Test source", issue, False)
        self.assertEqual(left["smiles"], "C[C@H](O)C(=O)O")
        self.assertNotEqual(left["chemical_structure"]["canonical_smiles"], right["chemical_structure"]["canonical_smiles"])
        self.assertEqual(left["chemical_structure"]["stereochemistry_specified"], 1)
        self.assertEqual(unspecified["chemical_structure"]["stereochemistry_unspecified"], 1)


if __name__ == "__main__":
    unittest.main()
