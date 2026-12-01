"""Measure the effect of changing CTP model objective weights."""

from .agent import execute
from .models import ECOLI_EXPRESSION_HOST
from .pipeline import read_json
from .sources import ROOT, write_json


def main():
    folder = ROOT / "results" / "exploratory_screening"
    original = read_json(folder / "ctp" / "result.json")
    if original is None:
        raise SystemExit("请先生成 CTP 探索性排序。")
    alternate = execute("ctp", weights={"tm": 0.8, "solubility": 0.2}, exploratory_models=True,
                        expression_host=original.get("expression_host") or ECOLI_EXPRESSION_HOST,
                        sync_literature=False)
    steps = []
    for before, after in zip(original["steps"], alternate["steps"], strict=True):
        first, second = before["candidates"], after["candidates"]
        if not first or not second or any(row["performance_score"] is None for row in (*first, *second)):
            raise SystemExit("CTP 两个权重设定均须具备完整的性能分数。")
        steps.append({
            "step": before["id"], "label": before["label"],
            "first_top": first[0]["accession"], "second_top": second[0]["accession"],
            "first_pareto_in_top30": sum(bool(row["pareto"]) for row in first),
            "second_pareto_in_top30": sum(bool(row["pareto"]) for row in second),
            "common_in_top10": len(
                {row["accession"] for row in first[:10]} & {row["accession"] for row in second[:10]}
            ),
        })
    changed = sum(row["first_top"] != row["second_top"] for row in steps)
    write_json(folder / "weight_sensitivity.json", {
        "baseline_weights": original["weights"], "alternate_weights": alternate["weights"],
        "per_step": steps, "changed_first_hits": changed, "case_calibration": None,
    })
    print(f"Weight change altered the first candidate in {changed}/{len(steps)} steps.")


if __name__ == "__main__":
    main()
