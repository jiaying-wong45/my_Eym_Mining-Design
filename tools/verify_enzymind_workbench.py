"""Verify that the native workbench displays the saved EnzyMind replay faithfully."""

import argparse
from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path

from streamlit.testing.v1 import AppTest


ROOT = Path(__file__).resolve().parents[1]
RUN = ROOT / "results" / "EnzyMind_minimum_loop" / "per_query_results"
PRIMARY_K = {"A00": 2, "A03": 5}


def verify():
    preview = (RUN / "web_panels.json").read_bytes()
    visible = json.loads(preview)
    with gzip.open(RUN / "rankings.jsonl.gz", "rt", encoding="utf-8") as handle:
        decisions = {}
        for line in handle:
            row = json.loads(line)
            key = (row["dataset"], row["query_id"], row["k"], row["rounds"], row["method"])
            decisions[key] = row
    app = AppTest.from_file(str(ROOT / "app.py"), default_timeout=30)
    app.session_state["workbench_view"] = "evidence"
    app.run()
    if app.exception:
        raise RuntimeError(str(app.exception[0].value))
    tested = Counter()
    for row in visible:
        dataset, query, k, budget, method = (row[field] for field in ("dataset", "query_id", "k", "rounds", "method"))
        if k != PRIMARY_K.get(dataset) or budget != 4:
            continue
        key = (dataset, query, k, budget)
        app.selectbox(key="enzymind_replay_panel").select(key).run()
        app.selectbox(key="enzymind_replay_method").select(method).run()
        if app.exception:
            raise RuntimeError(str(app.exception[0].value))
        expected = decisions[(*key, method)]
        entries = [grid.value["候选标识"].tolist() for grid in app.dataframe if "候选标识" in grid.value.columns]
        if entries != [expected["top"]] or expected["top"] != row["top"]:
            raise RuntimeError(f"WorkBench rank mismatch for {key} {method}")
        required = (f"历史阳性命中 {row['hits']} / {k}", f"逻辑模型请求 {row['logical_calls']} 次")
        if not any(all(term in caption.value for term in required) for caption in app.caption):
            raise RuntimeError(f"WorkBench metric mismatch for {key} {method}")
        tested[dataset] += 1
    if tested != {"A00": 20, "A03": 12}:
        raise RuntimeError(f"Unexpected WorkBench replay coverage: {dict(tested)}")

    checks = {}
    for dataset, count in tested.items():
        checks[dataset] = {
            "reaction_identification": None, "candidate_reading": f"通过，{count // 4} 个冻结查询",
            "model_call": None, "final_ranking": f"通过，Top{PRIMARY_K[dataset]} 的 {count} 组 V3–V6 名单一致",
            "historical_validation": f"通过，{count} 组历史阳性命中和逻辑调用与归档一致",
            "total_seconds": None, "paradigm": "网页归档回放（AppTest）",
            "reason": "四轮预算。网页验证覆盖冻结候选、最终名单及历史标签评价。",
        }
    return {"web_validation": checks, "checked_cases": dict(tested), "preview_sha256": sha256(preview).hexdigest()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    evidence = verify()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(evidence, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(evidence["checked_cases"])
