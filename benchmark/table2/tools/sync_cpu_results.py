"""Place verified mean reciprocal ranks in the existing Table 2 cells."""

import json
from pathlib import Path
import re
from statistics import mean


ROOT = Path(__file__).resolve().parents[1]
WORKSPACE = ROOT.parents[1]
REPORT = WORKSPACE / "TABLE2_RETRIEVAL_BENCHMARK.md"
RUNS = ROOT / "runs"
START = "## 表 2 · 检索方法与数据集"
END = "## 运行进度"
DATASETS = (*(f"D{i:02}" for i in range(1, 5)), *(f"A{i:02}" for i in range(16)), "B02", "B03", "B04")
EXCLUDED_DATASETS = {"B01"}  # Continuous activity without a published binary label.
AVERAGE_COLUMN = "平均 MRR"
HOLDOUT_ROWS = {
    "R7（Agent 选路）": ("adaptive_selector_summary.json", ("metrics", "prefer_local_else_adaptive", "reciprocal_rank")),
    "R7（前三重排）": ("refinement/prefix/guarded_summary.json", ("guarded",)),
    "R7（同预算补位）": ("refinement/shortlist/summary.json", ("mmseqs2_interleave_disagree", "mrr")),
}


def summaries():
    checked = {}
    paths = [*RUNS.glob("cpu_formal/R[0-3]/*/summary.json"), *RUNS.glob("gpu_formal/R[457]/*/summary.json")]
    for path in sorted(paths):
        method, dataset = path.parent.parent.name, path.parent.name
        if dataset in EXCLUDED_DATASETS:
            continue
        row = json.loads(path.read_text(encoding="utf-8"))
        if row.get("dataset") != dataset or not str(row.get("method", "")).startswith(method) or not row.get("queries"):
            raise ValueError(f"Invalid result identifiers in {path}")
        if row.get("reciprocal_rank") is None or row.get("recall_at_100") is None or row.get("recall_at_500") is None:
            continue
        recall100, recall500, mrr = (float(row[field]) for field in ("recall_at_100", "recall_at_500", "reciprocal_rank"))
        if not (0 <= recall100 <= recall500 <= 1 and 0 <= mrr <= 1):
            raise ValueError(f"Invalid retrieval metrics in {path}")
        checked[method, dataset] = mrr
    return checked


def holdout_mrr(method, datasets):
    relative, fields = HOLDOUT_ROWS[method]
    path = RUNS / "retrieval_routing" / relative
    if not path.is_file():
        return None
    records = json.loads(path.read_text(encoding="utf-8"))["datasets"]
    scores = []
    for dataset in datasets:
        value = records[dataset]
        for field in fields:
            value = value[field]
        score = float(value)
        if not 0 <= score <= 1:
            raise ValueError(f"Invalid holdout MRR for {method} {dataset}")
        scores.append(score)
    return scores


def sync_report():
    text = REPORT.read_text(encoding="utf-8")
    old, section = text.split(START, 1)
    table, rest = section.split(END, 1)
    results = summaries()
    lines = table.split("\n")
    headers, written = [], set()
    show_average = False
    methods = set()
    queued = blocked = 0
    for i, line in enumerate(lines):
        if line.startswith("| 检索方法 |"):
            headers = [part.strip() for part in line.strip("|").split("|")][2:]
            show_average = headers[-1:] == [AVERAGE_COLUMN]
            if show_average:
                headers.pop()
        if show_average and line.startswith("| R7（"):
            cells = [part.strip() for part in line.strip("|").split("|")]
            method = cells[0].replace("，Ours）", "）")
            if method in HOLDOUT_ROWS:
                scores = holdout_mrr(method, headers)
                if scores is not None:
                    if len(cells) != len(headers) + 3:
                        raise ValueError(f"Invalid Table 2 row for {cells[0]}")
                    cells[2:] = [*(f"{score:.1%}" for score in scores), f"{mean(scores):.2%}"]
                    lines[i] = "| " + " | ".join(cells) + " |"
            continue
        if not re.match(r"^\| R[0-7] ·", line):
            continue
        cells = [part.strip() for part in line.strip("|").split("|")]
        method = cells[0].split()[0]
        if method in methods or len(cells) != len(headers) + 2 + show_average:
            raise ValueError(f"Invalid Table 2 row for {method}")
        methods.add(method)
        scores = []
        for j, dataset in enumerate(headers, 2):
            key = method, dataset
            if key in results:
                score = results[key]
                scores.append(score)
                cells[j] = f"{score:.1%}"
                written.add(key)
            elif cells[j] == "不能跑":
                blocked += 1
            elif cells[j] == "能跑" or cells[j].startswith("能跑 · "):
                queued += 1
            else:
                raise ValueError(f"Missing verified result for {method} {dataset}")
        if show_average:
            cells[-1] = f"{mean(scores):.2%}" if len(scores) == len(headers) else "—"
        lines[i] = "| " + " | ".join(cells) + " |"
    total = len(headers) * len(methods)
    if set(results) != written or tuple(headers) != DATASETS or len(written) + queued + blocked != total:
        raise ValueError("A result does not match a table coordinate")
    old = re.sub(r"已验收成绩 \d+ / \d+", f"已验收成绩 {len(written)} / {total}", old)
    table = re.sub(r"\*\*共 \d+ 格，已完成 \d+ 格，尚未完成 \d+ 格。\*\*",
                   f"**共 {total} 格，已完成 {len(written)} 格，尚未完成 {total - len(written)} 格。**",
                   "\n".join(lines))
    pending = REPORT.with_suffix(".md.tmp")
    pending.write_text(old + START + table + END + rest, encoding="utf-8")
    pending.replace(REPORT)
    print(f"Synced {len(written)} validated table cells")


def main():
    from fcntl import LOCK_EX, flock

    with (RUNS / ".table2_report.lock").open("a", encoding="utf-8") as lock:
        flock(lock, LOCK_EX)
        sync_report()


if __name__ == "__main__":
    main()
