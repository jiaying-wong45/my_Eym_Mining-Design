# 第三阶段主流程集成验收

## 默认检索资源

四条通道使用 `phase3-industrial-four-species-v2`，共 **18,050 条独立全长序列**和 **29,736 条来源记录**。原始数据库编号、物种、reviewed 状态和交叉引用随完整序列的 SHA-256 保留。精确注释通道把 UniProtKB 和 NCBI 检索结果投影到相同冻结库，记录库外序列的数量。14,072 条历史冻结库及其原始验收结果可独立复跑。[现用冻结库](../phase3_final/library_v2/library_receipt.json) · [历史回归](../phase3_final/regression/recall_audit.json) · [四通道结果清单](frozen_results.json)

DRFP 主路径使用完整 Rhea 结构目录，覆盖 **13,125 个主反应和 26,250 条有向记录**。报告保留相似度、反应方向、立体化学和来源。乙酸乙酯实际找到 15 条相似反应，其中 13 条来自旧索引范围之外，并返回 1 条带数据库关联的冻结库候选。直接输入的 Reaction SMILES 在旧索引范围之外找到 2 条结构匹配。蛋白关联验收覆盖已核验的工业反应，使用冻结库中的 UniProt、EC、RefSeq 与 NCBI 交叉引用。其他结构匹配带 `structure_only` 状态。旧 68 种索引可通过显式参数复跑。[完整目录与排除原因](../phase3_final/drfp_catalogue) · [实际相似反应与来源](cases/58149/reaction_similarity_status.json) · [直接输入验证](smiles_cli.json)

家族通道校验并复用 **Pfam-A 39.0 的 53,275 个模型在全部 18,050 条序列上的既有扫描**。31,886 条结构域命中按序列哈希关联，记录坐标、顺序、两侧覆盖、Bitscore 和 E-value。通道从全扫描中检索与有文献依据的参考酶相关的 Pfam 家族，候选并集也保留同一蛋白的其他结构域。InterPro 111.0 的发布归档含 72,944 个条目，解析得到 47,143 个 Pfam 模型的明确交叉引用。家族命中记作结构域证据，实验阳性按测量记录单独审计。[全扫描结果与校验](../phase3_final/pfam_full) · [InterPro 交叉引用](interpro_pfam_111.json) · [EMBL-EBI InterPro 数据说明](https://www.ebi.ac.uk/training/online/courses/interpro-quick-tour/getting-data-from-interpro/)

## EzHit 实际运行与复用

CCI H100 只为纤维二糖、乙酸乙酯和 D-来苏糖补算 **3,978 条**增量序列。每个反应复用了已核验的 **14,072 条**历史分数。合并后逐序列核对该反应的五个检查点、融合分数与不确定性分项，每个反应核对了 **18,050 条蛋白和 90,250 个检查点输出**。原始历史分数按对应反应、全长序列哈希、已封存归档 SHA-256、模型权重与反应特征配方校验。较早的两反应归档以配方开关和固定归档摘要作为特征处理证据，新归档同时保存 RDKit 与 DRFP 版本。[缓存审计](cache_audit.json) · [增量原始分数](../ezhit_agent_runs/phase3-v2-delta-four-species)

D-葡糖酸-1,5-内酯水解 `RHEA:10441` 在 CCI H100 上实际评分 **18,050/18,050**，失败数为 0。随后网页、API 和 CLI 读取同一份评分，四条通道的候选文件 SHA-256 在三个入口完全一致。0.5 是本次复用的试运行筛选阈值，成绩保留为模型原始分数。参考酶来自已冻结的独立公开文献检索，既有实验阳性只用于检索后的审计。[10441 评分归档](../ezhit_agent_runs/6202ff0a0d98785adcb62215f7c31e979375d32908bb27833c2815efd9920da8) · [初始留出方案](../../experiments/phase3_holdout.json)

## 实际候选结果

| 反应 | 精确注释 | DRFP 蛋白候选 | MMseqs2/Pfam | EzHit | 去重并集 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 纤维二糖水解 `30680`，*Cellulomonas fimi* 视图 | 11 | 0 | 12 | 1 | 13 |
| 乙酸乙酯水解 `58149` | 4 | 1 | 100 | 2,877 | 2,889 |
| D-来苏糖异构化 `14202` | 1 | 0 | 2 | 394 | 396 |
| D-葡糖酸-1,5-内酯水解 `10441` | 1 | 0 | 2 | 15 | 17 |

`10441` 检出 22 条达到条件的结构相似反应。三入口均返回 17 条去重候选，其中 14 条带有全扫描结构域证据。D-来苏糖的 DRFP 返回 `no_hits` 并完成。缺少可核验资源的通道返回 `unavailable`，异常记录为 `failed` 或 `incomplete`，完成结果可独立保留。[网页运行](heldout_web.json) · [API 运行](heldout_api.json) · [CLI 运行](heldout_cli.json) · [各通道文件与校验值](frozen_results.json)

纤维二糖在现用冻结库找回 **2/2** 个已知阳性。乙酸乙酯的 8 条已知阳性序列均在现用冻结库范围之外，原有开放注释检索的 **2/8** 回归结果仍保存在历史验收记录。用四物种冻结库开展该反应的实测召回比较，分母覆盖仍需单独评估。[现用候选召回](assay_recall.json) · [冻结库阳性覆盖](../phase3_final/expanded_library_assay_coverage.json) · [开放注释回归](../phase3_final/regression/recall_audit.json)

## 测试与复跑

完整测试环境实际执行 **177 项测试，全部通过**。网页用 Streamlit AppTest 执行真实页面入口，API 直接执行真实 ASGI 应用，CLI 通过 `run_agent.py cli` 执行。三个入口依次验收。并行预跑曾触发本机大快照读取内存不足和 MMseqs2 索引映射错误，正式记录使用串行结果，通道错误独立记录。[完整测试日志](unit_tests.log)

```powershell
python run_agent.py cli RHEA:10441 --workflow multichannel --out results/phase3_replay
python run_agent.py drfp query "CC(O)CC.O=O>>CCC(C)=O.OO" --output results/phase3_replay/structure.json
python -m tools.verify_multichannel_entrypoints api --rhea 10441 --expanded --output results/phase3_replay/api.json
python -m tools.verify_multichannel_entrypoints web --rhea 10441 --expanded --output results/phase3_replay/web.json
python -m unittest discover -s tests
```

回放使用已发布的结构目录、蛋白库、Pfam 和 EzHit 归档。注释快照和可执行工具缺失时按主项目安装说明准备。联网获取的是服务方当前版本，使用发布的 SHA-256 可以检查快照是否一致。
