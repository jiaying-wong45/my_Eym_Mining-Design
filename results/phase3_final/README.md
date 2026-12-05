# 第三阶段收尾验收记录

本轮以已核验的 14,072 条序列和 EzHit 归档为回归基线。扩展库使用独立版本和 SHA-256。既有候选、模型分数与 Benchmark 文件保留在原目录。

## DRFP 结构索引

实际读取了 19,005 条 Rhea 主反应。13,125 条完成 RDKit 标准化及 DRFP 指纹生成，覆盖率为 **69.06%**，保留 26,250 条有向记录。未建立指纹的记录包括 4,130 条缺少或使用通用结构、1,746 条无法确定唯一 ChEBI 参与物或化学计量、4 条缺少可解析反应或方向表。现有 68 类型反应另存于旧索引。新索引保留 EC、方向与化学计量，59 条方向记录带有旧工业索引的归档蛋白关联。已验证反应的 UniProt、NCBI 和文献来源见证据附表。[结构统计](drfp_catalogue/catalogue_receipt.json) · [反应处置记录](drfp_catalogue/dispositions.json) · [工业反应证据](industrial_reaction_evidence.json)

实际输入独立 Reaction SMILES `CC(O)CC.O=O>>CCC(C)=O.OO`，结构目录返回 2 条相似反应。主智能体也执行了结构查询并保留其结果。无唯一 Rhea 对应和模型证据的通道返回各自可用状态。[独立的 SMILES 查询](smiles_lookup.json)

## 扩展蛋白库与检索

新增 Corynebacterium glutamicum ATCC 13032 后，版本 `phase3-industrial-four-species-v2` 包含 **18,050 条完整序列去重记录**，包含 29,736 条源记录，较基线新增 3,978 条不同序列。该菌株增加了 3,099 条 UniProtKB、2,941 条版本化 RefSeq、2,389 个 UniRef90 代表及 1,171 个 UniRef50 代表。UniProtKB 和 UniRef 分页均核对到提供方总数，RefSeq 归档通过官方 MD5 校验。来源版本和交叉引用随记录保留。[冻结库及版本收据](library_v2) · [UniRef 接口说明](https://www.uniprot.org/api-documentation/uniref) · [NCBI 菌株来源](https://www.ncbi.nlm.nih.gov/bioproject/307)

MMseqs2 在扩展库上创建了持久化索引。修正预建索引的预过滤模式后，两个独立工程对照均找回索引中的全长精确序列。D-来苏糖和纤维二糖分别记录 3 条和 12 条合格的参考酶比对。与六个已有 Pfam 模型的家族证据合并后，两项任务分别得到 2 条和 20 条不同序列。结果保留比对一致性、双侧覆盖率、E-value、Bitscore、参考酶来源和家族证据。[工程对照](mmseqs_technical_receipt.json) · [D-来苏糖](expanded_homology/homology/14202/status.json) · [纤维二糖](expanded_homology/homology/30680/status.json) · [MMseqs2 官方文档](https://github.com/soedinglab/MMseqs2)

Pfam-A 39.0 的 157 个下载分片全部合并，共 658,389,433 字节。下载和远端暂存均通过官方 MD5 校验，远端 SHA-256 与本地一致。CCI 用 20 个 CPU 线程完成了 **53,275 个模型 × 18,050 条蛋白** 的完整扫描，共 209 批，用时 416.9 秒。Pfam 收录阈值下有 31,886 条结构域命中，覆盖 15,832 条蛋白。2,218 条无命中蛋白仍计入扫描，7,786 条蛋白保留了多个结构域命中。回传后核对了归档和输出哈希、批次计数、序列哈希对应关系和每条命中的坐标范围。[完整下载收据](pfam_transfer_receipt.json) · [模型扫描收据](pfam_full/status.json) · [运行日志](pfam_complete_run.log) · [批次记录](pfam_full/batches.json) · [结构域结果](pfam_full/domains.jsonl.gz) · [独立核验](pfam_scan_verification.json) · [Pfam 版本目录](https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/)

## 三入口与回归

D-来苏糖通过网页点击、API 底物产物列表和 CLI Rhea 编号三种方式完成实际运行。均解析到 `RHEA:14202` 和 `EC 5.3.1.15`，报告方向、完整结构、四通道状态及 **3,514 条候选并集**。各入口均复用 14,072 条 EzHit 分数。统一候选记录以全长序列 SHA-256 合并，保留来源编号、来源版本、物种、reviewed 状态、各通道证据及缺失状态。[网页](lyxose_web.json) · [API](lyxose_api.json) · [CLI](lyxose_cli.json) · [并集](lyxose_union.json.gz)

纤维二糖与乙酸乙酯重新执行了四通道回归，分别校验原有冻结库与 EzHit 缓存。精确注释检索的已知阳性召回分别为 2/2 和 2/8。18,050 条扩展库冻结后按全长序列复核，仍只覆盖纤维二糖的 2/2 和乙酸乙酯的 0/8 个测得阳性。因此乙酸乙酯全案的真实活性召回尚不能在该冻结库上公平评价。[回归运行清单](regression/run_manifest.json) · [回归审计](regression/recall_audit.json) · [扩展库覆盖审计](expanded_library_assay_coverage.json)

独立留出的 D-葡糖酸-1,5-内酯水解 `RHEA:10441` 通过主智能体运行。三个检索通道分别返回 5,949、0 和 2 条候选，得到 5,950 条去重序列。该次开启了 EzHit 仅缓存验收，缺少同一反应的完整缓存，整体状态记录为未完成。[冻结方案](../../experiments/phase3_holdout.json) · [主智能体运行收据](holdout_receipt.json)

## 复跑

```powershell
python -m enzyme_miner.drfp_catalogue query "CC(O)CC.O=O>>CCC(C)=O.OO" --catalogue results/phase3_final/drfp_catalogue/catalogue.json.gz --output results/phase3_replay/smiles.json
python -m enzyme_miner.drfp_index build --fetch --output results/phase3_replay/industrial_index
python -m enzyme_miner.drfp_catalogue build --output results/phase3_replay/drfp_catalogue
python -m enzyme_miner.mining_expansion --config experiments/phase3_multispecies_expansion_v2.json --output results/phase3_replay/library_v2
python run_agent.py mine homology --config experiments/phase3_multispecies_hydrolysis.json --target RHEA:14202 --library results/phase3_final/library_v2/protein_library.json.gz --mmseqs-index --sources data/phase3_multispecies --output results/phase3_final/expanded_homology
python -m tools.verify_multichannel_entrypoints api --rhea 14202 --output results/phase3_final/lyxose_api.json
python -m tools.verify_multichannel_entrypoints web --rhea 14202 --output results/phase3_final/lyxose_web.json
python -m tools.download_pfam_ranges --output data/phase3_final/pfam_transfer --monitor results/phase3_final/pfam_transfer.html
python tools/scan_pfam_release.py --library results/phase3_final/library_v2/protein_library.json.gz --output results/phase3_replay/pfam --cache data/phase3_final/pfam_transfer --threads 20 --require-cached-archive
python -m unittest discover -s tests
```

直接查询可使用已发布的冻结索引。`--fetch` 获取服务方当前版本，重建时应指定新输出目录，并核对上游文件哈希。Pfam 扫描使用 Python 3.12 及独立计算环境中的 `pyhmmer==0.12.3`。归档、库序列和各批结果分别核对校验值，批次缓存可以沿用。完整测试环境执行了 174 项测试，全部通过。[运行日志](test_run.log)
