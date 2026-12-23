"""Command-line entry point for offline runs and publication of results."""

import argparse
import json
from pathlib import Path

from .agent import ReactionChoicesRequired, execute
from .mining_ranking import DEFAULT_R7_RERANKER, RERANKERS
from .pipeline import save
from .reactions import ReactionDetailsRequired
from .report import make_report
from .sources import CASES, QUERY_ONLY, ROOT, write_json


def show_progress(event):
    if event["tool"] != "ezhit":
        return
    if event["status"] == "monitor":
        print(f"CCI monitor URL: {event['url']}", flush=True)
    elif event.get("message"):
        print(event["message"], flush=True)


def main():
    parser = argparse.ArgumentParser(description="公开数据酶证据分析")
    parser.add_argument("reaction", nargs="?", default="all", help="all、案例名称或反应式")
    parser.add_argument("--workflow", choices=("auto", "multichannel", "analysis"), default="auto")
    parser.add_argument("--r7-reranker", choices=RERANKERS, help=f"多通道检索的重排策略，默认 {DEFAULT_R7_RERANKER}")
    parser.add_argument("--confirm-rhea", type=int, help="继续已确认的单步多通道反应")
    parser.add_argument("--reaction-structure", help="为已确认反应提供完整的反应 SMILES")
    parser.add_argument("--allow-partial-structure", action="store_true", help="缺少反应结构时继续可用通道")
    parser.add_argument("--reaction-choice", action="append", default=[], metavar="STEP=RHEA", help="确认指定反应步骤的编号")
    parser.add_argument("--substrate", action="append", default=[], help="底物名称，可重复提供")
    parser.add_argument("--product", action="append", default=[], help="产物名称，可重复提供")
    parser.add_argument("--top", type=int)
    parser.add_argument("--similarity", type=float, default=0.95)
    parser.add_argument("--species", default="")
    parser.add_argument("--expression-host", help="可溶表达预测所用的宿主学名，缺省时取来源物种")
    parser.add_argument("--seeds", default="", help="示例酶名称、编号或氨基酸序列，按反应证据对应步骤")
    parser.add_argument("--sync", action="store_true", help="兼容以前的调用。交互检索默认自动按需联网查询")
    parser.add_argument("--protein-lookup-online", action=argparse.BooleanOptionalAction, default=True,
                        help="本地缺少序列时联网核验用户提交的示例酶编号")
    parser.add_argument("--weight", action="append", default=[], metavar="METRIC=VALUE")
    parser.add_argument("--measurements", type=Path, help="可比较的测量值 CSV")
    parser.add_argument("--assay", help="用于跨候选比较的测定批次")
    parser.add_argument("--exploratory-models", action="store_true", default=None,
                        help="在性质分析模式按所选指标预测及排序")
    parser.add_argument("--out", type=Path, default=ROOT / "results")
    args = parser.parse_args()
    try:
        if args.substrate or args.product:
            if args.reaction != "all" or not (args.substrate and args.product):
                parser.error("使用 --substrate 和 --product 时，请同时提供底物和产物，并省略反应位置参数。")
            args.reaction = " + ".join(args.substrate) + " -> " + " + ".join(args.product)
        weights = dict((key, float(value)) for key, value in (item.split("=", 1) for item in args.weight))
        choices = {key: int(value) for key, value in (item.split("=", 1) for item in args.reaction_choice)}
        reactions = list(CASES) if args.reaction == "all" else [args.reaction]
        results = []
        for reaction in reactions:
            result = execute(
                reaction, args.top, args.similarity, args.species, weights or None, False,
                measurements=args.measurements, assay=args.assay,
                exploratory_models=args.exploratory_models, seed_examples=args.seeds, expression_host=args.expression_host,
                sync_literature=QUERY_ONLY, workflow=args.workflow, r7_reranker=args.r7_reranker, emit=show_progress,
                reaction_lookup_online=True, candidate_lookup_online=True,
                require_reaction_choices=args.reaction != "all", confirmed_rhea=args.confirm_rhea,
                reaction_choices=choices or None,
                reaction_structure=args.reaction_structure, allow_partial_structure=args.allow_partial_structure,
                protein_lookup_online=args.protein_lookup_online,
            )
            run_name = result["case"]
            if result.get("workflow") == "cascade":
                write_json(args.out / run_name / "result.json", result)
                pending = len(result["cascade"]["pending_reactions"])
                print(f"{run_name}: {len(result['steps'])} 步，{pending} 步待确认，"
                      f"{len(result['combination_ranking']['top_combinations'])} 个 Top-K 组合", flush=True)
                continue
            if result.get("workflow") == "multichannel":
                mining = result["multichannel"]
                run_name += f"_{mining['run_id'][:12]}"
                write_json(args.out / run_name / "result.json", result)
                statuses = ", ".join(f"{channel}={row['status']} ({row['candidate_count']})"
                                     for channel, row in mining["channels"].items())
                print(f"{run_name}: {statuses}; union={mining['union_count']}", flush=True)
                continue
            if result["route_source"] == "catalog_match":
                run_name += "_" + result["steps"][0]["id"]
            save(result, args.out / run_name)
            results.append(result)
            print(f"{run_name}: {sum(len(step['candidates']) for step in result['steps'])} candidate rows", flush=True)
        if results:
            make_report(results, args.out)
    except ReactionChoicesRequired as error:
        print(json.dumps({"status": "reaction_confirmation_required", "steps": error.steps}, ensure_ascii=False))
        return 2
    except ReactionDetailsRequired as error:
        print(json.dumps({"status": "reaction_details_required", "error": str(error), "steps": error.steps}, ensure_ascii=False))
        return 2
    except (ValueError, OSError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    raise SystemExit(main())
