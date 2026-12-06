# Li 2020 转氨酶固定面板

A03 新增 L-丙氨酸、L-天冬氨酸和 L-缬氨酸三个历史筛选。检索以冻结 Rhea 正向反应为输入，原始工作表的 25 条序列只作为候选。保留 Goldman 处理规则、原始读数和来源单元格，级联转化率与筛选读数分别归档。 [Li 2020](https://doi.org/10.1021/acscatal.0c01895) · [Goldman 数据转换](https://raw.githubusercontent.com/samgoldman97/enzyme-datasets/627556e265e2a52d39753e684c05b550d53a9be4/bin/reformat_aminotransferases.py)

| 文件 | 含义 |
| --- | --- |
| [输入收据](input_receipt.json) | 原始文件路径、反应和候选库校验和 |
| [实验标签](source_assays.csv) | 三个固定任务的 75 条配对和原始测量值 |
| [检索收据](retrieval_receipt.json) | R0 的序列关联范围、R1 的化学相似与蛋白投射范围、R2 的参考和运行收据 |
| [逐配对暴露](sequence_reaction_exposure.csv) | 完整序列、同源筛查、正反反应和精确配对的训练暴露 |
| [实测命中](experimental_hit_rate.csv) | 各方法的候选、实验检出及标签覆盖 |
| [等额 Top-K](precision_at_k.csv) | 以各通道原生排序计算，候选不足 K 时保留空的标准 Precision |
| [两两并集](fixed_panel_pairwise.csv) · [逐一移除](fixed_panel_leave_one_out.csv) | 对已核对的候选范围做集合消融 |

三个目标反应均在已核验的 EzHit 训练数据中出现。移除同源序列的统计仍保留反应暴露。现有开放冻结库只含两条固定面板序列，此处提供搜索空间覆盖核对。 [评估收据](evaluation_receipt.json)

从项目根目录复现。保存原始测试集副本及冻结的 Rhea、蛋白库与训练归档。运行环境与总报告一致。

```text
python -m tools.phase3_li_panel
python -m tools.phase3_li_compare retrieve --online
python -m tools.phase3_li_compare exposure
python -m tools.phase3_li_compare evaluate
```

已完成的 EzHit 输出可以从同仓库的已核对评分包复用。默认路径为 `results/ezhit_agent_runs/phase3-assay-a03-li-transaminase`，全长结果包含五个检查点及融合值。 [CCI 评分归档](https://github.com/jiaying-wong45/my_Eym_Mining-Design/tree/95951d8a4a2ba0d85afcdea56b2add76bc428207/results/ezhit_agent_runs/phase3-assay-a03-li-transaminase)

如需按归档快照重放检索，将 [数据库源文件](source_snapshots.zip) 解压到本目录，在 `retrieve` 命令中省略 `--online`。数据按供方原样保留，来源和各版本 SHA-256 记录于收据与随文件提供的元数据中。
