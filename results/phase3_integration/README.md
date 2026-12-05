# 第三阶段多通道集成与多物种验证

已把完成的 EzHit 评分和扩展 DRFP 索引接入 `mine`。已在三个物种的冻结库上实际运行四通道。统一清单保留各通道数据范围。新增序列的 EzHit 全长推理已启动，发布验收快照为 3,766/14,072 条，其中 3,760 条复用旧缓存，6 条为新评分。[验收快照](acceptance.json) · [续跑日志](ezhit_multispecies_running.log)

| 验收项 | 已核验结果 | 尚待完成 |
| --- | --- | --- |
| EzHit 接入 | 两个反应各读取 3,760 条全长评分，核对 37,600 条独立检查点输出，新增模型调用为 0 | 新库新增 10,312 条序列需评分 |
| DRFP | 19,005 条 Rhea 主反应逐条有处理记录。工业水解子集从 41 扩至 60 条，35 条有 EC，47 条有 Swiss-Prot 关联 | 蛋白证据的可检索化学范围为糖、短链脂肪族酯和简单脂肪族内酯水解 |
| 多物种数据库 | 完整获取 14,115 条 UniProtKB 记录与 6,021 条酵母 RefSeq 版本记录，按全序列去重后为 14,072 条 | UniRef50/90 全量快照与其他 RefSeq 组装仍待扩展 |
| MMseqs2 与 HMMER | 在全部 14,072 条序列上完成两项反应检索。使用可复用的本地 MMseqs2 序列数据库，两个目标各用两条文献参考酶。共使用 6 个 Pfam 模型，保留结构域坐标与覆盖率 | 全量 Pfam-A 扫描 |
| 极长蛋白 | 独立工程样例保留 34,350 aa，和 RefSeq 转录本的 CDS 译文完全一致。记录 285 个结构域注释、38 个重复注释及逐预测模型适用性 | 该样例的全长性质预测无实测结果 |
| 统一入口 | `mine all` 保存四条通道的独立候选、哈希、耗时与完成状态；运行清单将新库 EzHit 标记为未完成 | 正式证据融合及联合排序留待以后阶段 |
| 检索评价 | 校验三个 DRFP 版本的候选变化和已知阳性，核对共享库覆盖。已出具单菌株固定库的 EzHit 全长排序指标 | 同库 R0–R6 正式对比及独立开发集阈值校准 |

## 真实运行结果

### DRFP 版本对照

纤维二糖以 *Cellulomonas fimi* 为查询范围；乙酸乙酯沿用该验证配置的全范围查询。比较各版本时保持目标、查询范围和试运行阈值相同。

| 目标 | 6 条索引的邻居 / 候选 | 41 条索引的邻居 / 候选 | 60 条索引的邻居 / 候选 |
| --- | ---: | ---: | ---: |
| 纤维二糖 | 1 / 0 | 5 / 0 | 5 / 0 |
| 乙酸乙酯 | 1 / 1 | 2 / 3 | 2 / 3 |

该比较中三个版本新增已知阳性均为 0。扩展索引的蛋白关联来自 Rhea 和 UniProt，PubMed 引用只归属对应来源反应。[DRFP 三版比较](drfp_comparison.json) · [60 条索引与来源](drfp/source_receipt.json)

### 多物种运行

三个菌株是 *Cellulomonas fimi* ATCC 484、*Bacillus subtilis* 168 和 *Saccharomyces cerevisiae* S288c。UniProtKB 版为 `2026_04`，酵母 RefSeq 固定为 `GCF_000146045.2_R64`。其中 5,997 条 RefSeq 记录匹配既有全长序列，保留来源编号。发布的压缩快照包含完整序列、来源、版本、反应与家族注释。

| 目标 | 精确注释原始候选 | DRFP 原始候选 | MMseqs2 与 HMMER 候选 | 已缓存的 EzHit 候选 |
| --- | ---: | ---: | ---: | ---: |
| 纤维二糖 | 21 | 0 | 17 | 1 |
| 乙酸乙酯 | 638 | 1 | 76 | 853 |

精确注释原始候选使用既有 Rhea、UniProt 和 NCBI 查询范围。运行报告另外列出各通道候选与冻结库的交集。EzHit 两个目标均通过逐全长哈希匹配复用 3,760 条，0.5 仍是工程试运行阈值。[运行清单](multispecies/run_manifest.json) · [召回与种子审计](multispecies/recall_audit.json) · [蛋白库版本](multispecies/library_receipt.json) · [全长样例](full_length_fixture.json)

### 公平性与评价

冻结的多物种库自然包含纤维二糖 2/2 条已知阳性和乙酸乙酯 0/8 条已知阳性。纤维二糖的序列及家族通道命中 2/2，两条均未与参考种子精确序列重合。固定单菌株库的 EzHit 全长分数排序中，两个纤维二糖阳性的排名为 1,361 和 2,222，Recall@10、50、100、500 都为 0，MRR 为 0.000735。乙酸乙酯的固定库 Recall@K 和 MRR 留空。R0 原始方法、原版长度处理 EzHit、EnzymeCAGE 与 RIVER 的同范围对比尚无运行结果。ReactZyme、Orphan-335、Enzyme-405、ESIBank 及其他历史任务须按原始标签和独立冻结范围另行评价。[机读 Benchmark](retrieval_benchmark.json)

## 复跑

轻量模型的长度适用性沿用既有训练范围审计。当前长蛋白样例只验证候选管理、CDS 与结构域。局部结构域注释保留原位坐标，局部模型分数未用于整条蛋白性质。[已有模型适用性清单](../ismb2027_screening/sequence_compatibility.md) · [158 项测试日志](unittest.log)

```powershell
$config = "experiments/phase3_multispecies_hydrolysis.json"
$out = "results/new_multispecies_run"
python run_agent.py mine prepare --config $config --sources data/phase3_multispecies --output $out
python run_agent.py mine all --config $config --sources data/phase3_multispecies --library experiments/phase3_multispecies_protein_library.json.gz --output $out
python run_agent.py mine audit --config $config --library experiments/phase3_multispecies_protein_library.json.gz --output $out
```

匹配已有完整评分的序列可直接转入新库的独立 SQLite 断点。

```powershell
python run_agent.py ezhit-full --library experiments/phase3_multispecies_protein_library.json.gz --output data/phase3_multispecies/ezhit_full --reuse-full results/ezhit_full_library --weight-cache data/phase3/ezhit_full/fp32 --threads 8 --max-tokens 3000
```
