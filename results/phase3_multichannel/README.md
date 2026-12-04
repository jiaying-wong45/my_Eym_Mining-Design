# 第三阶段多通道检索验收

2026 年 12 月 4 日。四条通道都执行了真实输入。精确注释、DRFP、MMseqs2/HMMER 在下述数据源范围内完成。EzHit 完成独立小库验证，3,760 条全株库的发布快照仍为 `incomplete`。

| 通道 | 纤维二糖水解 RHEA:30680 | 乙酸乙酯水解 RHEA:58149 |
| --- | --- | --- |
| 精确反应和功能注释 | 21 条候选，召回 2/2 | 638 条候选，召回 2/8 |
| DRFP 相似反应 | 0 条候选，召回 0/2 | 1 条候选，召回 0/8。该序列未出现在精确注释输出 |
| MMseqs2 与 HMMER/Pfam/InterPro | 1 条候选，召回 1/2。该阳性已在精确注释输出中 | 32 条候选，召回 0/8。32 条序列均未出现在精确注释输出 |
| EzHit 全株库发布快照 | 已评分 64/3,760 条，0 条达到阈值 | 已评分 64/3,760 条，16 条达到阈值。16 条序列均未出现在精确注释输出 |

新增已知阳性为 0。每条通道先冻结候选及 SHA-256，随后按完整序列精确比对历史实测阳性。纤维二糖的 2 条已知阳性均在共享全株库中，乙酸乙酯的 8 条已知阳性均不在该库中。因此乙酸乙酯的同源及模型通道无法在这个库中验证实测阳性召回。两个目标的数据库范围不同，表中计数用于工程检查。[逐条阳性、库内覆盖和新增序列审计](recall_audit.json)

## 数据和证据

- **精确注释**重新执行了 UniProt 和 NCBI 查询。UniProt 2026_04 在纤维二糖的 `Cellulomonas fimi` 范围完整下载 9 条，其中 1 条已审核、8 条未审核。乙酸乙酯全球查询完整下载 72 条，其中 15 条已审核、57 条未审核。NCBI 分别下载 34 和 3,554 个蛋白编号版本，增加 12 和 566 条独立序列。候选证据区分 Rhea 反应注释、完整 EC 注释、名称或功能检索、NCBI 搜索字段及序列交叉引用。[纤维二糖运行记录](annotation/30680/status.json) · [乙酸乙酯运行记录](annotation/58149/status.json)
- **相似反应**用带校验的 Rhea 与 ChEBI 快照索引 6 个主反应及其 12 个方向。RDKit 保留立体化学、组分和计量。DRFP Tanimoto 用于选相似反应，左右侧分别比较以排除反向匹配。纤维二糖匹配乳糖水解 RHEA:10077（0.693），作用域内 UniProt 返回 0 条。乙酸乙酯匹配乙酸甲酯水解 RHEA:60441（0.609），完整下载 1 条。同一主反应交由精确注释通道，缺少完整反应式时记录 `missing_complete_reaction`。[本地索引与来源](reaction_index.json) · [不含验收目标的方向和相似度开发对照](drfp_development_controls.json)
- **序列与家族**共同搜索 UniProt 2026_04 的 ATCC 484 全株库。MMseqs2 使用无预筛选模式，最多送入比对的记录数等于库大小。初次 Windows 建库因内存分配失败，使用原生软拷贝建库后两个目标均跑通。HMMER 扫描了全部 3,760 条序列，应用 Pfam 发布的 gathering 阈值，InterPro 111.0 提供 Pfam 整合条目。参考酶来自独立早期文献，Pfam 和 InterPro 编号从参考酶记录获取。实验阳性与参考种子的精确序列重合为零。[纤维二糖比对](homology/30680/mmseqs.tsv) · [乙酸乙酯比对](homology/58149/mmseqs.tsv)
- **EzHit**通过作者 ProtT5、原版反应特征及 5 个权重，对独立蛋白库分批评分。作者的 1,022 aa 编码范围记录在每批运行元数据，原始序列始终保留。全株库第二批在 CPU attention 尝试分配 45,023,232 字节时失败，将 token 批次从 2,200 降至 1,024 后完整重试了这批蛋白，且复用了首批结果。另用同株 UniProt 中所有有 PDB 交叉引用的 3 条蛋白完成了两项反应的独立推理。首次推理用时 158.5 秒，第二次调用复用了同一检查点。[全株库记录](ezhit/58149/status.json) · [三条蛋白的完整运行与缓存证据](ezhit_structure_pilot/58149/status.json) · [原始推理日志](ezhit_runtime_logs/)

## 复跑和验收边界

[启动命令和工具参数](../../README.md#第三阶段多通道检索) · [冻结检索配置](../../experiments/phase3_hydrolysis.json) · [146 项单元与集成测试日志](unittest.log)

全株库续跑沿用同一个工作目录和蛋白库。首批结果已保存，调整的是作者运行器的 token 批处理大小。若再次耗尽内存，报告保留失败批次、未评分数量和原始库。此版的 DRFP、序列和模型阈值为冻结的工程试运行设置。DRFP 已用独立化学对照验证方向和相似度；MMseqs2、EzHit 的阈值尚待有实测标签的独立开发集校准。未测候选没有作为阴性。

```powershell
python run_agent.py mine ezhit --config experiments/phase3_hydrolysis.json --output data/phase3 --library data/phase3/cellulomonas_fimi_atcc484.json
```
