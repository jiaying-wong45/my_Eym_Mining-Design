import sys
from pathlib import Path
import pandas as pd
import numpy as np

old, new = map(Path, sys.argv[1:3])
methods = [f"F{i:02d}" for i in range(1, 19) if i not in (4, 10)]
cols = [f"A{i:02d}" for i in range(16)] + [f"B{i:02d}" for i in range(1, 5)]
keys = ["method", "dataset"]
idx = pd.MultiIndex.from_product([methods, cols], names=keys)

def read(p):
    t = pd.read_csv(p / "cells.csv").set_index(keys, verify_integrity=True)
    assert len(t) == 320 and set(t.index) == set(idx)
    t = t.reindex(idx)
    ok = t.value.notna()
    assert t.loc[ok, "value"].between(0, 1).all()
    assert (t.loc[ok, ["n", "q", "pairs"]] > 0).all().all()
    assert (t.n <= t.N).all() and (t.q <= t.Q).all()
    assert np.allclose(t.loc[ok, "coverage"], t.loc[ok, "n"] / t.loc[ok, "N"])
    assert t.loc[("F01", slice(None)), "value"].dropna().eq(0.5).all()
    assert not ok[t.index.get_level_values("dataset").isin(["A12", "B02"])].any()
    issues = pd.read_csv(p / "issues.csv").set_index(keys, verify_integrity=True)
    assert set(issues.index) == set(t.index[~ok])
    assert issues[["reason", "action"]].fillna("").apply(
        lambda s: s.str.strip().ne("").all()).all()
    grid = pd.read_csv(p / "EnzyMind_Table3_D.csv", dtype=str, keep_default_na=False)
    assert list(grid.columns) == ["方法", "类型", "需拟合"] + cols
    assert list(grid["方法"].str[:3]) == methods
    assert list(grid["需拟合"]) == ["否"] * 11 + ["是"] * 5
    for i, m in enumerate(methods):
        for d in cols:
            r, v = t.loc[(m, d)], grid.loc[i, d].strip()
            if pd.notna(r.value):
                assert abs(float(v) - r.value) <= 0.00000501, (m, d, v)
            else:
                assert v == r.status, (m, d, v, r.status)
    return t

a, b = read(old), read(new)
assert a.value.count() == 258
assert a[["N", "Q"]].equals(b[["N", "Q"]]), "候选或查询分母变化，先核实来源"
prev, curr = a.value.notna(), b.value.notna()
gained, lost = ~prev & curr, prev & ~curr
more = prev & curr & ((b.n > a.n) | (b.q > a.q))
less = prev & curr & ((b.n < a.n) | (b.q < a.q))
fields = ["value", "status", "n", "N", "q", "Q", "pairs", "coverage"]
delta = a[fields].add_prefix("old_").join(b[fields].add_prefix("new_"))
delta["added"], delta["lost"] = gained, lost
delta["more_coverage"], delta["less_coverage"] = more, less
delta.to_csv(new / "delta.csv", encoding="utf-8-sig")
print(f"有值 {curr.sum()}/320，可评区 {curr.sum()}/288，新增 {gained.sum()}，"
      f"丢失 {lost.sum()}，覆盖增加 {more.sum()}，覆盖减少 {less.sum()}")
print("新增格", list(b.index[gained]))
print("剩余模型格", [(m, d) for m, d in b.index[~curr] if d not in ("A12", "B02")])
assert not lost.any(), "原有数值消失，查看 delta.csv"
assert not less.any(), "覆盖下降，排查合并和分组。真实更正请另列版本"
assert curr.sum() == 258 + gained.sum() and gained.sum() <= 30
if gained.sum() == 30:
    print("数值目标已达到，仍须确认增量来源和未覆盖候选。")
elif gained.any() or more.any():
    print("有实际增量，尚未填满可评区。")
else:
    print("没有新增格或入评覆盖提升，不得宣称补分完成。")
