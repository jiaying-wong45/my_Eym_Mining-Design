# A03 开放式转氨酶检索

三项正向 Rhea 反应使用同一版 18,050 条冻结蛋白库。仅以完整序列 SHA-256 和反应匹配历史实验。库外阳性及库内缺少实验标签的蛋白分别登记。R3 候选采用既有分数阈值，Top-K 使用全部原生得分。 [冻结库与输入](input_receipt.json) · [实验覆盖](assay_search_space_audit.csv)

普通智能体入口与指定 Rhea–EC 的原生在线补跑分别登记。R0 表保留双库补跑、完整 UniProt 和冻结注释的来源差异。R1 使用全结构索引及生产系统已有的蛋白关联范围，去除目标反应自身的关联。R2 使用独立文献参考、MMseqs2 和已完成的 Pfam-A 全库扫描。 [候选证据及检索收据](retrieval_receipt.json) · [各通道完成情况](channel_completion.csv)

| 结果 | 文件 |
| --- | --- |
| 真实实验命中与候选标签覆盖 | [命中表](experimental_hit_rate.csv) |
| 通道重叠及移除效果 | [两两组合](pairwise.csv) · [逐一移除](leave_one_out.csv) · [重叠与 Jaccard](overlap_matrix.csv) |
| 库内实验序列、模型原生排名及训练暴露 | [库内实验序列](in_scope_lab_assays.csv) · [五检查点排名](positive_ezhit_ranks.csv) |
| 等候选预算 | [Recall@K](recall_at_k.csv) · [Precision@K 与标签覆盖](precision_at_k.csv) |
| NCBI 规模诊断 | [ESearch 计数和实际查询](ncbi_provider_counts.json) |

可以直接使用已回传并校验的 CCI 模型结果，三个反应各含 18,050 条全长序列的五检查点与融合分数。相同序列和模型输入的两条既有评分得到复用。 [CCI 完整评分](https://github.com/jiaying-wong45/my_Eym_Mining-Design/tree/f6f2f08a9da43a4c22848ada8090134820e7b0c8/results/ezhit_agent_runs/phase3-a03-open-frozen-v2) · [评估收据](evaluation_receipt.json)

从发布检出的项目根目录运行以下命令，可用冻结输入、通道候选归档和两份 EzHit 评分重建评价表。运行时核对文件校验值、复用评分、实测标签和训练暴露注释。

```text
python -m tools.phase3_li_open evaluate
```

以下入口用于重新执行上游检索，依赖外部工具、配置和数据库服务。完成状态见 [各通道完成情况](channel_completion.csv)。

```text
python -m tools.phase3_li_open retrieve
python -m tools.phase3_li_open live-uniprot
python -m tools.phase3_li_open live-providers
python -m tools.phase3_li_open probe-ncbi
```
