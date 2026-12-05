# 扩展 DRFP 索引

2026 年 12 月 5 日核验。Rhea 反应表及官方方向表各有 19,005 个主反应，编号集合一致。本地清单为每个主反应记录了处理结果。可检索的糖类、短链脂肪族酯水解子集由原试运行的 6 个主反应扩展到 41 个。41 条中有 38 条糖类水解和 3 条短链酯水解。21 条带 EC，32 条带 Swiss-Prot 蛋白关联。[来源和版本回执](source_receipt.json) · [逐反应处理清单](inventory.json) · [本地索引](reaction_index.json)

| 全目录处理结果 | 主反应数 |
| --- | ---: |
| 已生成指纹 | 41 |
| 两侧无净耗水差异 | 10,693 |
| 结构完整且位于当前检索范围之外 | 5,160 |
| 缺少唯一 ChEBI 标识或整数计量 | 1,746 |
| 缺少可用结构或使用泛化结构 | 1,361 |
| 反应式解析或方向核对未通过 | 4 |

索引统一为耗水的水解方向，保留该方向、反方向、双向和主反应编号。RDKit 保留立体异构和原始发布反应式。短链酯中配对的羧酸根与质子统一为羧酸后再计算指纹，使中性写法和 Rhea 的离子写法可比较。DRFP Tanimoto 用于反应相似度，反应两侧分别比较以保留方向。检索返回通过试运行阈值 0.30 的全部邻居，具体阈值留待独立开发集校准。

| 实际输入 | 相似反应 | 离线去重蛋白 | 最接近的不同反应 |
| --- | ---: | ---: | --- |
| 纤维二糖水解 RHEA:30680 | 5 | 13 | 乳糖水解 RHEA:10077（0.693） |
| 乙酸乙酯水解 RHEA:58149 | 2 | 3 | 乙酸异戊酯水解 RHEA:60437（0.474） |
| 乙酸乙酯水解，中性 SMILES | 2 | 3 | 同 RHEA:58149 输入 |

离线蛋白关联来自 Rhea 发布的 Swiss-Prot 交叉引用。EC、方向和蛋白编号各自保留来源，反应没有归档关联时返回空列表。两项实时 UniProtKB 补查均完整结束。纤维二糖查询返回 419 条去重序列，来源包含 409 条未审核蛋白记录。乙酸乙酯查询返回 3 条去重序列，其中 2 条的来源反应注释带实验文献引用。PubMed 编号仅从对应来源反应的注释块提取。 [纤维二糖结果](cellobiose.json) · [乙酸乙酯结果](ethyl_acetate.json) · [SMILES 结果](ethyl_acetate_smiles.json) · [核验记录](acceptance.json) · [155 项测试日志](unittest.log)

```powershell
python run_agent.py drfp build --fetch --output results/drfp_expansion
python run_agent.py drfp query RHEA:30680 --index results/drfp_expansion/reaction_index.json --output results/drfp_expansion/cellobiose.json --live-uniprot
python run_agent.py drfp query RHEA:58149 --index results/drfp_expansion/reaction_index.json --output results/drfp_expansion/ethyl_acetate.json --live-uniprot
```
