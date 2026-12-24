# EnzyMind P0 第三轮验收

本轮尚未观察到仅凭原句自动完成跨家族推荐，开放池四模型同池评分通过。

| 任务/方法 | 完成方式 | U/D/T | EzHit / CatPred / EnzymeCAGE / EZSpecificity | 共同覆盖 | Top5 仅 EzHit | Top5 家族 | 历史阳性/已测 | 导出一致 |
|---|---|---:|---:|---:|---:|---|---|---|
| C1 · V6 | 确认后完成 | 147/9/5 | 9/9/8/2 | 2 | 0/5 | GH1 3、GH3 2、未知 0、待确定 0 | 不可评 | 是 |
| C1 · V3 | 确认后完成 | 147/9/5 | 9/9/8/2 | 2 | 0/5 | GH1 3、GH3 2、未知 0、待确定 0 | 不可评 | 是 |
| C2 · V6 | 全自动 | 48/10/5 | 10/10/6/0 | 0 | 0/5 | 未知 5、待确定 0 | 不可评 | 是 |
| C2 · V3 | 全自动 | 48/10/5 | 10/10/6/0 | 0 | 0/5 | 未知 5、待确定 0 | 不可评 | 是 |
| C3 · V6 | 全自动 | 2890/10/5 | 10/10/10/0 | 0 | 0/5 | 未知 5、待确定 0 | 不可评 | 是 |
| C3 · V3 | 全自动 | 2890/10/5 | 10/10/10/0 | 0 | 0/5 | 未知 5、待确定 0 | 不可评 | 是 |
| C4 · V6 | 全自动 | 84/10/5 | 10/10/10/0 | 0 | 0/5 | PF00155 5、未知 0、待确定 0 | 不可评 | 是 |
| C4 · V3 | 全自动 | 84/10/5 | 10/10/10/0 | 0 | 0/5 | PF00155 5、未知 0、待确定 0 | 不可评 | 是 |

- C1 · 我想找能把纤维二糖水解成葡萄糖的酶，请给出候选排名。 确认后完成，识别为 D-cellobiose + H2O => beta-D-glucose + D-glucose（方向 LR），通道 annotation complete/141、reaction_similarity complete/0、homology complete/5、ezhit complete/2。同池 EzHit 1/1（GH3）、V3 不可评、V6 不可评。V6 多模型 5/5，四模型 0/5，U 已确认 145/147（GH1 141、GH3 4、未知 2、待确定 0），D 已确认 9/9（GH1 5、GH3 4、未知 0、待确定 0），跨家族历史阳性 未观察到，历史阳性去向 F4H7E6 第 6 名、F4H4T8 第 7 名。较上一轮 V6，D 9→9（候选一致），有效数 9/2/0/0→9/9/8/2，共同覆盖 0→2，仅 EzHit 4→0。V3 多模型 5/5，四模型 0/5，跨家族历史阳性 未观察到，历史阳性去向 F4H7E6 第 6 名、F4H4T8 第 7 名。 [识别来源](https://www.rhea-db.org/rhea/30680)
  CatPred 补算 0 份全长 ESM‑2，复用本轮特征 7 份，命中既有特征 2 份，EnzymeCAGE 为 6 条生成新的原版口袋和蛋白特征。
  模型缺项为 EZSpecificity 缺少匹配序列与底物的复合物 7 条；EnzymeCAGE 缺少全长结构 1 条。
- C2 · 有哪些酶可以把木二糖水解成木糖？ 全自动，识别为 xylobiose + h2o → beta-D-xylose + beta-D-xylose（方向 LR），通道 annotation unavailable/0、reaction_similarity no_hits/0、homology unavailable/0、ezhit complete/48。同池 EzHit 不可评、V3 不可评、V6 不可评。V6 多模型 5/5，四模型 0/5，U 已确认 0/48（未知 48、待确定 0），D 已确认 0/10（未知 10、待确定 0），跨家族历史阳性 未观察到，历史阳性去向 未检索到 1 条。较上一轮 V6，D 10→10（候选一致），有效数 10/0/0/0→10/10/6/0，共同覆盖 0→0，仅 EzHit 5→0。V3 多模型 5/5，四模型 0/5，跨家族历史阳性 未观察到，历史阳性去向 未检索到 1 条。 [识别来源](https://www.ebi.ac.uk/thornton-srv/m-csa/entry/432/)
  CatPred 补算 0 份全长 ESM‑2，复用本轮特征 10 份，命中既有特征 0 份，EnzymeCAGE 为 6 条生成新的原版口袋和蛋白特征。
  模型缺项为 EZSpecificity 缺少匹配序列与底物的复合物 10 条；EnzymeCAGE 缺少全长结构 1 条、未找到可用口袋 3 条。
  检索池内 26 条有结构域但当前映射无法确认家族，22 条无结构域命中。
- C3 · 请找能催化乙酸乙酯水解生成乙酸和乙醇的酶。 全自动，识别为 ethyl acetate + H2O => ethanol + acetate + H(+)（方向 LR），通道 annotation complete/2、reaction_similarity complete/1、homology complete/89、ezhit complete/2877。同池 EzHit 不可评、V3 不可评、V6 不可评。V6 多模型 5/5，四模型 0/5，U 已确认 14/2890（CAZy GH GH43 1、Pfam catalytic family PF00135 5、Pfam catalytic family PF00657 8、未知 2876、待确定 0），D 已确认 0/10（未知 10、待确定 0），跨家族历史阳性 未观察到，历史阳性去向 未检索到 9 条。V3 多模型 5/5，四模型 0/5，跨家族历史阳性 未观察到，历史阳性去向 未检索到 9 条。 [识别来源](https://www.rhea-db.org/rhea/58149)
  CatPred 补算 10 份全长 ESM‑2，复用本轮特征 0 份，命中既有特征 0 份，EnzymeCAGE 为 10 条生成新的原版口袋和蛋白特征。
  模型缺项为 EZSpecificity 缺少匹配序列与底物的复合物 10 条。
  原工作台还有候选结构比对待补，两个联合榜均已生成。
- C4 · 请找能催化L-丙氨酸与α-酮戊二酸反应生成丙酮酸和L-谷氨酸的酶，以L-丙氨酸为目标底物。 全自动，识别为 L-alanine + 2-oxoglutarate => pyruvate + L-glutamate（方向 LR，目标底物 `C[C@H]([NH3+])C(=O)[O-]`），通道 annotation complete/3、reaction_similarity complete/0、homology complete/74、ezhit complete/10。同池 EzHit 不可评、V3 不可评、V6 不可评。V6 多模型 5/5，四模型 0/5，U 已确认 74/84（PF00155 74、未知 10、待确定 0），D 已确认 10/10（PF00155 10、未知 0、待确定 0），跨家族历史阳性 未观察到，历史阳性去向 未检索到 19 条。V3 多模型 5/5，四模型 0/5，跨家族历史阳性 未观察到，历史阳性去向 未检索到 19 条。 [识别来源](https://www.rhea-db.org/rhea/19454)
  CatPred 补算 10 份全长 ESM‑2，复用本轮特征 0 份，命中既有特征 0 份，EnzymeCAGE 为 9 条生成新的原版口袋和蛋白特征。
  模型缺项为 EZSpecificity 缺少匹配序列与底物的复合物 10 条。
  原工作台还有候选结构比对待补，两个联合榜均已生成。
- C1 首次任务 1 完成，V3 有效评分 9/9/2/2。原始轨迹保存在 `workbench/C1/`。 CatPred 补算 7 份全长 ESM‑2，复用本轮特征 0 份，命中既有特征 2 份。主表采用独立复验任务 6。
- C2 首次任务 2 补充结构后完成，V3 有效评分 10/10/0/0。原始轨迹保存在 `workbench/C2/`。 首次未能从 Rhea 确认反应，提交公开记录对应的完整反应 SMILES 后续跑。CatPred 补算 10 份全长 ESM‑2，复用本轮特征 0 份，命中既有特征 0 份。主表采用独立复验任务 4。

表 1、表 2 和旧实验结果未改动。

结果目录 `results/EnzyMind_P0/p0_v3`。

```powershell
python -m tools.run_enzymind_p0 --suite open-v3 --output-root results/EnzyMind_P0 --run-id p0_v3
python -m tools.run_enzymind_p0 --suite open-v3 --output-root results/EnzyMind_P0 --run-id p0_v3 --resume --retry-case C1
python -m tools.run_enzymind_p0 --suite open-v3 --output-root results/EnzyMind_P0 --run-id p0_v3 --resume --retry-case C2
python -m tools.run_enzymind_p0 --suite open-v3 --output-root results/EnzyMind_P0 --run-id p0_v3 --resume
```

运行环境沿用 `resources/runtime.json`。本机的开放候选资源可在 `open_resources/runtime.json` 配置，`ENZYME_MINER_P0_CONFIG` 可指定完整配置。若木二糖等反应缺本地索引，可运行 `python -m tools.refresh_mcsa_chemistry` 恢复公开化学查询缓存。
