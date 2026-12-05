# 第三阶段收尾验收记录

本轮以已核验的 14,072 条序列和 EzHit 归档为回归基线。扩展库使用独立版本和 SHA-256。既有候选、模型分数与 Benchmark 文件保留在原目录。

## DRFP 结构索引

实际读取了 19,005 条 Rhea 主反应。13,125 条完成 RDKit 标准化及 DRFP 指纹生成，覆盖率为 **69.06%**，保留 26,250 条有向记录。未建立指纹的记录包括 4,130 条缺少或使用通用结构、1,746 条无法确定唯一 ChEBI 参与物或化学计量、4 条缺少可解析反应或方向表。现有 68 类型反应另存于旧索引。新索引保留 EC、方向与化学计量，59 条方向记录带有旧工业索引的归档蛋白关联。已验证反应的 UniProt、NCBI 和文献来源见证据附表。[结构统计](drfp_catalogue/catalogue_receipt.json) · [反应处置记录](drfp_catalogue/dispositions.json) · [工业反应证据](industrial_reaction_evidence.json)

实际输入独立 Reaction SMILES `CC(O)CC.O=O>>CCC(C)=O.OO`，结构目录返回 2 条相似反应。主智能体也执行了结构查询并保留其结果。无唯一 Rhea 对应和模型证据的通道返回各自可用状态。[独立的 SMILES 查询](smiles_lookup.json)

## 扩展蛋白库与检索

新增 Corynebacterium glutamicum ATCC 13032 后，版本 `phase3-industrial-four-species-v2` 包含 **18,050 条完整序列去重记录**，包含 29,736 条源记录，较基线新增 3,978 条不同序列。该菌株增加了 3,099 条 UniProtKB、2,941 条版本化 RefSeq、2,389 个 UniRef90 代表及 1,171 个 UniRef50 代表。UniProtKB 和 UniRef 分页均核对到提供方总数，RefSeq 归档通过官方 MD5 校验。来源版本和交叉引用随记录保留。[冻结库及版本收据](library_v2) · [UniRef 接口说明](https://www.uniprot.org/api-documentation/uniref) · [NCBI 菌株来源](https://www.ncbi.nlm.nih.gov/bioproject/307)

MMseqs2 在扩展库上创建了持久化索引。修正预建索引的预过滤模式后，两个独立工程对照均找回索引中的全长精确序列。D-来苏糖和纤维二糖分别记录 3 条和 12 条合格的参考酶比对。与六个已有 Pfam 模型的家族证据合并后，两项任务分别得到 2 条和 20 条不同序列。结果保留比对一致性、双侧覆盖率、E-value、Bitscore、参考酶来源和家族证据。[工程对照](mmseqs_technical_receipt.json) · [D-来苏糖](expanded_homology/homology/14202/status.json) · [纤维二糖](expanded_homology/homology/30680/status.json) · [MMseqs2 官方文档](https://github.com/soedinglab/MMseqs2)

Pfam-A 39.0 的 157 个下载分片已全部合并，共 658,389,433 字节，与官方发布的 MD5 一致。全库扫描的验收需同时覆盖 53,275 个 profile 和全部 18,050 条序列，结果以扫描收据为准。[完整下载收据](pfam_transfer_receipt.json) · [Pfam 版本目录](https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/)

## 三入口与回归

D-来苏糖通过网页点击、API 底物产物列表和 CLI Rhea 编号三种方式完成实际运行。均解析到 `RHEA:14202` 和 `EC 5.3.1.15`，报告方向、完整结构、四通道状态及 **3,514 条候选并集**。各入口均复用 14,072 条 EzHit 分数。统一候选记录以全长序列 SHA-256 合并，保留来源编号、来源版本、物种、reviewed 状态、各通道证据及缺失状态。[网页](lyxose_web.json) · [API](lyxose_api.json) · [CLI](lyxose_cli.json) · [并集](lyxose_union.json.gz)

纤维二糖与乙酸乙酯重新执行了四通道回归，分别校验原有冻结库与 EzHit 缓存。两个目标的实验阳性后验审计随记录保存。[回归运行清单](regression/run_manifest.json) · [回归审计](regression/recall_audit.json)

独立留出的 D-葡糖酸-1,5-内酯水解 `RHEA:10441` 通过主智能体运行。三个检索通道分别返回 5,949、0 和 2 条候选，得到 5,950 条去重序列。该次开启了 EzHit 仅缓存验收，缺少同一反应的完整缓存，整体状态记录为未完成。[冻结方案](../../experiments/phase3_holdout.json) · [主智能体运行收据](holdout_receipt.json)

## 复跑

```powershell
python -m enzyme_miner.drfp_catalogue build --output results/phase3_final/drfp_catalogue
python -m enzyme_miner.mining_expansion --config experiments/phase3_multispecies_expansion_v2.json --output results/phase3_final/library_v2
python run_agent.py mine homology --config experiments/phase3_multispecies_hydrolysis.json --target RHEA:14202 --library results/phase3_final/library_v2/protein_library.json.gz --mmseqs-index --sources data/phase3_multispecies --output results/phase3_final/expanded_homology
python -m tools.verify_multichannel_entrypoints api --rhea 14202 --output results/phase3_final/lyxose_api.json
python -m tools.verify_multichannel_entrypoints web --rhea 14202 --output results/phase3_final/lyxose_web.json
python -m tools.download_pfam_ranges --output data/phase3_final/pfam_transfer --monitor results/phase3_final/pfam_transfer.html
python -m unittest discover -s tests
```

构建新版本时指定尚未存在的版本目录。完整 Pfam-A 运行使用 `tools/scan_pfam_release.py`。归档、库序列和批次结果分别核对校验值，批次缓存可以沿用。
