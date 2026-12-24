import unittest

from streamlit.testing.v1 import AppTest


SCRIPT = """
from combination_view import show_combination_results
from enzyme_miner.review import prepare_ranking

steps = [{"id": f"s{stage}", "stage": stage, "label": f"Reaction {stage}", "role": "core"}
         for stage in (1, 2, 4)]
pool = {step["id"]: [{"accession": f"{step['id']}-{i}", "evidence": "A", "performance": {"kcat": i + 1}}
                       for i in range(size)] for step, size in zip(steps, (2, 5, 7), strict=True)}
result = {"workflow": "cascade", "steps": steps, "candidate_pool": pool, "cascade": {"connections": []}}
result["combination_ranking"] = {**prepare_ranking(result), "objective": "bottleneck", "top_k": 10}
show_combination_results(result, 80, lambda *args: None)
"""


class CascadeCombinationViewTests(unittest.TestCase):
    def test_cascade_pages_are_complete_and_columns_follow_reaction_steps(self):
        app = AppTest.from_string(SCRIPT, default_timeout=20).run()
        self.assertFalse(app.exception)
        first = app.dataframe[0].value
        self.assertEqual(first.columns[:4].tolist(), ["排名", "第 1 步", "第 2 步", "第 4 步"])
        self.assertEqual(first["排名"].tolist(), list(range(1, 51)))
        self.assertTrue(first["第 4 步"].str.startswith("s4-").all())

        app.number_input(key="combination_80_jump_page").set_value(2).run()
        self.assertFalse(app.exception)
        second = app.dataframe[0].value
        self.assertEqual(second["排名"].tolist(), list(range(51, 71)))
        self.assertTrue(app.button(key="combination_80_next").disabled)
        self.assertEqual(len(set(map(tuple, first.iloc[:, 1:4].values)) | set(map(tuple, second.iloc[:, 1:4].values))), 70)

        app.button(key="combination_80_prev").click().run()
        self.assertFalse(app.exception)
        self.assertEqual(app.number_input(key="combination_80_jump_page").value, 1)
        self.assertEqual(app.dataframe[0].value["排名"].tolist(), list(range(1, 51)))

        app.multiselect(key="combination_80_group_0").set_value(["s1-0"]).run()
        self.assertFalse(app.exception)
        filtered = app.dataframe[0].value
        self.assertEqual(filtered["排名"].tolist(), list(range(1, 36)))
        self.assertEqual(set(filtered["第 1 步"]), {"s1-0"})
