# 第三阶段收尾验收

## 已核验的运行结果

`mine ezhit` 与 `mine all` 均使用 `ezhit_full_multispecies` 的已核验 SQLite 归档。纤维二糖水解和乙酸乙酯水解各读取 14,072 条全长分数，共核对 140,720 条检查点输出及 28,144 条融合分数。两条反应的 `prediction_reused` 均为 14,072，`prediction_executed` 为 `false`。其中 9,513 条蛋白曾在 CCI H100 上完成评分，4,559 条来自已验证的先前断点。[四通道运行清单](multichannel/run_manifest.json) · [真实阳性召回审计](multichannel/recall_audit.json)

| 通道 | 纤维二糖候选和阳性召回 | 乙酸乙酯候选和阳性召回 |
| --- | ---: | ---: |
| 精确注释 | 21，2/2 | 638，2/8 |
| DRFP | 0，0/2 | 1，0/8 |
| MMseqs2 与 HMMER | 17，2/2 | 76，0/8 |
| EzHit | 1，0/2 | 2,146，0/8 |

注释检索与共同冻结库采用各自的来源范围。乙酸乙酯的八条阳性实验序列均不在共同冻结库中，因此这组结果不能用于判断 MMseqs2、HMMER 或 EzHit 对这八条蛋白的排序能力。EzHit 的 0.50 是未校准的试运行阈值。[范围审计](scope/scope_audit.json)

## DRFP 反应索引

完整核对 Rhea 的 19,005 条主反应。其中 13,125 条具备可标准化的参与物结构。当前可查询索引涵盖 68 条主反应、76 条方向记录，包括糖类水解、短链脂肪族酯和内酯水解及常见单糖异构化。每条主反应都有处理状态。索引标注立体化学、方向、EC 和 Rhea 到 UniProt 的归档关联。关联的实验支持状态由证据字段明确记录。[逐条结构审计](drfp/inventory.json) · [来源校验](drfp/source_receipt.json)

输入乙酸甲酯水解 `RHEA:60441`，在本地索引中检索到两条相似反应并返回 14 条关联蛋白。其中乙酸乙酯水解的 DRFP Tanimoto 为 0.40。[真实查询输出](drfp/methyl_acetate_lookup.json)

## 冻结评估范围与新反应

按完整实验名册冻结 Gao 2014、Esterase 2018、Huang 2015 的固定候选池。三组分别有 5、124 和 214 条序列，在 14,072 条开放检索库中分别精确覆盖 5、0 和 8 条。历史名册独立于通道检索，未加入开放库或参考酶种子。阳性、实验未检测到及未测量的状态按原始记录保留。[冻结名册](scope/historical_rosters.json) · [逐反应覆盖率](scope/scope_audit.json)

ReactZyme 和 Orphan-335 已核对来源。它们可以作为反应注释基准的来源，仍需冻结与目标范围匹配的候选库并审计训练及注释时间重叠。本轮尚未导入两套数据或报告它们的检索指标。[ReactZyme 数据](https://zenodo.org/records/13635807) · [Orphan-335 数据说明](https://github.com/GENTEL-lab/EnzymeCAGE/blob/master/scripts/README.md)

新目标可通过 Rhea 编号或完整反应 SMILES 进入统一命令。D-来苏糖异构化 `RHEA:14202` 已完成 DRFP 和序列家族通道实跑，自动从 UniProt 催化证据取得 5 条带实验引文的独立参考序列。对该目标的新 EzHit 实际推理及四通道整体验收仍待完成。[DRFP 实跑](new_target/reaction_similarity/14202/status.json) · [序列家族实跑](new_target/homology/14202/status.json)

## 复跑

```powershell
python run_agent.py drfp build --output results/phase3_closeout/drfp
python run_agent.py mine ezhit --config experiments/phase3_multispecies_hydrolysis.json --sources data/phase3_multispecies --output results/phase3_closeout/verified_ezhit
python run_agent.py mine all --config experiments/phase3_multispecies_hydrolysis.json --sources data/phase3_multispecies --output results/phase3_closeout/multichannel
python run_agent.py mine audit --config experiments/phase3_multispecies_hydrolysis.json --output results/phase3_closeout/multichannel
python -m tools.audit_phase3_scope --library experiments/phase3_multispecies_protein_library.json.gz --output results/phase3_closeout/scope
python -m unittest discover -s tests
```

最后两条命令使用完整依赖测试环境。完整回归执行 164 项，全部通过。CCI 连接修复另行执行了真实远端提交、回传和校验。[CCI 验收结果](../cci_connection_acceptance/status.json)
