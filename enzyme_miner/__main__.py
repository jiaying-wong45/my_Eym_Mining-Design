"""Command-line entry point for offline runs and publication of results."""

import argparse
from pathlib import Path

from .agent import execute
from .pipeline import save
from .report import make_report
from .sources import CASES, ROOT


def main():
    parser = argparse.ArgumentParser(description="公开数据酶证据分析")
    parser.add_argument("reaction", nargs="?", default="all", help="all、案例名称或反应式")
    parser.add_argument("--top", type=int)
    parser.add_argument("--similarity", type=float, default=0.95)
    parser.add_argument("--species", default="")
    parser.add_argument("--expression-host", help="可溶表达预测所用的宿主学名，缺省时取来源物种")
    parser.add_argument("--seeds", default="", help="示例酶名称、编号或氨基酸序列，按反应证据对应步骤")
    parser.add_argument("--sync", action="store_true", help="联网回查文献并获取缺失的候选快照")
    parser.add_argument("--weight", action="append", default=[], metavar="METRIC=VALUE")
    parser.add_argument("--measurements", type=Path, help="可比较的测量值 CSV")
    parser.add_argument("--assay", help="用于跨候选比较的测定批次")
    parser.add_argument("--exploratory-models", action="store_true", help="按选择的 kcat、Tm 或可溶表达预测优先排序")
    parser.add_argument("--out", type=Path, default=ROOT / "results")
    args = parser.parse_args()
    try:
        weights = dict((key, float(value)) for key, value in (item.split("=", 1) for item in args.weight))
        reactions = list(CASES) if args.reaction == "all" else [args.reaction]
        results = []
        for reaction in reactions:
            result = execute(
                reaction, args.top, args.similarity, args.species, weights or None, args.sync,
                measurements=args.measurements, assay=args.assay,
                exploratory_models=args.exploratory_models, seed_examples=args.seeds, expression_host=args.expression_host,
                sync_literature=args.sync,
            )
            run_name = result["case"]
            if result["route_source"] == "catalog_match":
                run_name += "_" + result["steps"][0]["id"]
            save(result, args.out / run_name)
            results.append(result)
            print(f"{run_name}: {sum(len(step['candidates']) for step in result['steps'])} candidate rows", flush=True)
        make_report(results, args.out)
    except (ValueError, OSError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
