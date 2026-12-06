# 第三阶段四通道检索贡献消融

数据来自当前冻结库、已封存的检索文件和 EzHit 五检查点评分。分母按反应的冻结视图确定，物种视图只用于纤维二糖。全部集合以完整序列 SHA-256 比较。候选贡献由集合统计给出，真实催化召回以独立实验阳性审计为准。

## 候选覆盖与互补

| 反应 | 范围蛋白数 | R0/R1/R2/R3 候选量 | 完整并集 | 缺 R0/R1/R2/R3 各损失 | 两两组合最大净增 | 与其他通道共同发现最多 |
| --- | ---: | --- | ---: | --- | --- | --- |
| 纤维二糖 | 3,760 | 11/0/12/1 | 13 | 0/0/1/1 | R0+R3、R2+R3，+1 | R0、R2，11 条 |
| 乙酸乙酯 | 18,050 | 4/1/100/2877 | 2,889 | 0/0/12/2786 | R2+R3，+12 | R3，91 条 |
| D-来苏糖 | 18,050 | 1/0/2/394 | 396 | 0/0/1/394 | R2+R3，+2 | R0、R2，1 条 |
| 葡糖酸内酯 | 18,050 | 1/0/2/15 | 17 | 0/0/1/15 | R2+R3，+2 | R0、R2，1 条 |

两两互补按两通道并集相对较大单通道的净增计算。这个口径要求双方都有贡献，避免把大通道接到任意小通道就认定互补。单通道与其他通道的重叠按不同序列计数。同一蛋白可拥有多种来源证据；R0 与 R1 共享反应和蛋白注释来源，R2a 与 R2b 共享部分参考酶，五个 EzHit 检查点共享模型框架。训练暴露核验见下文。

## 实验标签支持

- **F4H7E6（GH1）**由 R0、R2 找回。EzHit 在纤维二糖物种视图内的融合排名为第 2222，原始分数为 0.0018。
- **F4H4T8（GH3）**由 R0、R2 找回。EzHit 在纤维二糖物种视图内的融合排名为第 1361，原始分数为 0.0175。
- 乙酸乙酯的 8 条历史阳性均在冻结库之外，因此本实验的召回率与阳性排名为不可评价。2,877 条 EzHit 高分候选中有 2,786 条只由 EzHit 找到，91 条与其他通道重合。
- D-来苏糖和葡糖酸内酯缺少独立实验阳性面板。公开文献参考酶在审计中记录为种子，独立评价只计入经登记的实测阳性。

## 排序、预算和检查点

同预算比较采用 Top-10、50、100 和 500。R1 按来源反应最高 DRFP 相似度，R2a 和 R2b 分别按各自最高 Bitscore。R3 同时报全范围排序和已发布阈值候选排序。两通道给相同名额，R2 的配额按 MMseqs2 与 Pfam 均分，奇数时 MMseqs2 多一个。组合中的 R3 使用冻结阈值候选。合并后重复候选只计一次，空余名额不转移。预算边界的同分组仅在可整组纳入时计入，表内记录被省略的并列组。R0 缺少冻结的全序排名。组合表使用集合召回，RR 仅适用于带原生排序并有可评价阳性的任务，当前一个任务的 MRR 等于其 RR。

| 反应 | 五检查点 Spearman 范围 | Top-100 两两 Jaccard 范围 |
| --- | ---: | ---: |
| 纤维二糖 | 0.900–0.934 | 0.235–0.408 |
| 乙酸乙酯 | 0.871–0.898 | 0.099–0.250 |
| D-来苏糖 | 0.871–0.905 | 0.149–0.250 |
| 葡糖酸内酯 | 0.918–0.937 | 0.130–0.316 |

检查点重叠用于解释候选清单稳定性。各头的原始分数和融合排名、两两独有候选、Top-K 交集以及分数分布均可单独核对。

## 通道保留建议

- R0 和 R2 都值得保留。纤维二糖两条实测阳性由这两路找回，能互为替补。两条阳性在 R0 由相关功能和编号映射证据进入，归档中的目标反应精确注释标记均为否。R2 提供序列比对与结构域位置。
- R1 继续作为化学证据通道。它在本轮只有少量蛋白候选，结构近邻的覆盖体现在反应记录，与蛋白候选增量分别报告。
- R3 继续作为高覆盖发现通道。独有候选的数量体现检索覆盖，当前真实活性证据来自已有实验标签。

## 成本和复现

通道耗时来自原始状态收据。EzHit 的历史推理、新反应全库推理、增量推理和读取缓存分别记账。批次秒数来自运行日志，表示批次实际墙钟秒数之和；多反应共享批次按整作业计，避免重复计费。峰值 RAM 用归档采样的进程 RSS，峰值显存用 CUDA reserved。CPU 累计时间、GPU 实际活动时间和下载字节缺记录时留空。已保存纤维二糖的当前版物种过滤前检索快照，R0 在上游已使用物种限制。

[独立通道](independent_channel_results.csv) · [两两组合](pairwise_ablation.csv) · [逐通道移除](leave_one_out.csv) · [相同预算对比](topk_comparison.csv) · [阳性审计](positive_recall_audit.csv) · [运行成本](retrieval_cost.csv)

[UpSet 图](upset.png) · [重叠图](overlap_matrix.png) · [Jaccard 图](jaccard_matrix.png) · [EzHit 排名一致性](ezhit_spearman.png) · [EzHit Top-100 重叠](ezhit_top100_overlap.png)

运行 `python -m tools.phase3_ablation --output results/phase3_ablation` 可从原始归档重建。绘图环境需安装 Matplotlib，分析使用 NumPy 和 SciPy。

## 实测评价与数据审计

原始压缩包 SHA-256 为 `b7b1bb91e6860b5a976c28c2c635d569571488635b7a4655792a0265ed4667de`。清点了 20 个来源、721 个嵌套文件，ZIP 保留在本地审计目录。原始来源、文件格式、路径、表头、工作表或标签规则记录在审计表中。

从包内数据标准化了 151,736 行源观察。它们包含同一条件下的重复读数、阈值未确定的数值记录和无法完成配对的观察。B02 归入 A05/A06 的同源研究，糖基转移酶保留原表等级、有证据的未测位置和仍无法判定的记录。A01 的零值与空白分别表示实验未检出和未测量，A02 采用原吸光度阈值 0.2 并保留 0.03 阈值不确定性。

EzHit 训练和验证成员合计 1,513,592 行。与 3,648 条可核对序列比较，138 条发现精确重合。已核验子面板沿用既有规范化反应收据，扩展记录的反应、底物及配对重合按原字符串匹配。没有足够证据确认新的完全独立外部子集。

MMseqs2 将 3,648 条测试序列与合计 158,521 条归档序列比较。至少 40% 一致性且双向覆盖至少 80% 的比对覆盖 1,920 条测试序列，包含已核对的精确重合。过滤敏感性已剔除这些序列。未发现达到阈值的比对仍标记为残余暴露未明。 [同源暴露分数据集统计](testset_audit/training_homology_by_dataset.csv) · [运行收据](testset_audit/training_homology_receipt.json)

按来源和原始试验划分了 342 个任务组，覆盖 20 个数据来源。其中 16 个任务组至少有一条记录同时具备明确标签、完整序列和有方向的反应式，15 个任务组属于历史固定面板。条件签名和检索状态分别登记。 [逐任务适用性](testset_audit/benchmark_eligibility_by_task.csv) · [核验收据](testset_audit/benchmark_eligibility_receipt.json)

糖基转移酶受体面板按酶编号和底物编号及名称核对了 Oxford 原始 GAR 工作表。4,823/4,914 个位置获得原表支持，其中 556 个零值对应无填色的空白，3,447 个红色位置表示实验未检出。剩余 91 个位置缺少可核对的原表酶编号。供体工作表的酶顺序未获得明确的编号映射，供体记录沿用原有保守判定。这些原表标签属于底物筛选，缺少可链接的完整有向产物结构，暂未纳入四通道反应命中率。 [逐单元格核对表](testset_audit/yang_acceptor_label_overlay.csv) · [原表收据](testset_audit/yang_acceptor_label_receipt.json) · [原作者档案](https://ora.ox.ac.uk/objects/uuid:1b174bc0-4058-4057-8db4-59872c2b6d99) · [论文实验方法](https://doi.org/10.1038/s41589-018-0154-9)

### 开放模式的实际命中

| Rhea | 方法 | 候选 | 实验检出 | 实验未检出 | 无对应标签 | 标签覆盖 | 已测中的阳性比例 | 召回 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 10441 | R0 | 1 | 0 | 0 | 1 | 0.0% | 不可估计 | 不可估计 |
| 10441 | R1 | 0 | 0 | 0 | 0 | 不可估计 | 不可估计 | 不可估计 |
| 10441 | R2 | 2 | 0 | 0 | 2 | 0.0% | 不可估计 | 不可估计 |
| 10441 | R3 | 15 | 0 | 0 | 15 | 0.0% | 不可估计 | 不可估计 |
| 10441 | Full | 17 | 0 | 0 | 17 | 0.0% | 不可估计 | 不可估计 |
| 14202 | R0 | 1 | 0 | 0 | 1 | 0.0% | 不可估计 | 不可估计 |
| 14202 | R1 | 0 | 0 | 0 | 0 | 不可估计 | 不可估计 | 不可估计 |
| 14202 | R2 | 2 | 0 | 0 | 2 | 0.0% | 不可估计 | 不可估计 |
| 14202 | R3 | 394 | 0 | 0 | 394 | 0.0% | 不可估计 | 不可估计 |
| 14202 | Full | 396 | 0 | 0 | 396 | 0.0% | 不可估计 | 不可估计 |
| 30680 | R0 | 11 | 2 | 3 | 6 | 45.5% | 40.0% | 100.0% |
| 30680 | R1 | 0 | 0 | 0 | 0 | 不可估计 | 不可估计 | 0.0% |
| 30680 | R2 | 12 | 2 | 3 | 7 | 41.7% | 40.0% | 100.0% |
| 30680 | R3 | 1 | 0 | 0 | 1 | 0.0% | 不可估计 | 0.0% |
| 30680 | Full | 13 | 2 | 3 | 8 | 38.5% | 40.0% | 100.0% |
| 58149 | R0 | 4 | 0 | 0 | 4 | 0.0% | 不可估计 | 不可估计 |
| 58149 | R1 | 1 | 0 | 0 | 1 | 0.0% | 不可估计 | 不可估计 |
| 58149 | R2 | 100 | 0 | 0 | 100 | 0.0% | 不可估计 | 不可估计 |
| 58149 | R3 | 2877 | 0 | 0 | 2877 | 0.0% | 不可估计 | 不可估计 |
| 58149 | Full | 2889 | 0 | 0 | 2889 | 0.0% | 不可估计 | 不可估计 |

精确匹配按完整序列及当前反应与来源条件进行。同源匹配单独留作审计。D-来苏糖和葡糖酸内酯没有对应的独立实验面板。

乙酸乙酯的原召回审计包含 8 条阳性。实验全表另包含 CalB(68)，阳性合计 9 条。两种范围中的阳性均在冻结库外，开放召回不可估计。 [原召回名单](positive_recall_audit.csv) · [实验全表入库审计](assay_search_space_audit.csv)

### 固定面板

A00 和 A01 使用已保存的原始 EzHit 排序。纤维二糖与乙酸乙酯另外核对了历史完整注释检索与固定面板的精确交集，并在固定序列上实际执行了 R2 的参考序列与参考 Pfam 检索。A02 的五种糖磷酸任务使用 CCI 上已完成的 214 条全长序列 EzHit 评分，属于回顾性评价。

| 乙酸乙酯固定面板，Top-5 | 实验检出 | 实验未检出 | 标签覆盖 | Precision@5 |
| --- | ---: | ---: | ---: | ---: |
| R3 | 0 | 5 | 100.0% | 0.0% |
| R2a | 1 | 4 | 100.0% | 20.0% |
| R2b | 2 | 3 | 100.0% | 40.0% |

固定的 0.5 模型阈值在 A02 五项任务共返回 0 条候选。每项任务的排序与标签匹配仍可从 Top-K 表核对。

逐任务固定面板对照列出 90 项两两组合，其中 27 项有两侧的可比候选结果。共有 1 项任务具备四条通道的候选结果。其余移除对照只描述已拿到候选结果的通道，缺失候选导出的位置保留不可估计。
在 Huang 面板有 R2 输出的四项糖磷酸水解任务，以已输出候选的 R0、R2 和阈值版 R3 为比较范围，移除 R2 分别失去 22、17、16、20 条实测阳性。

[固定面板两两组合](fixed_panel_pairwise.csv) · [固定面板移除通道](fixed_panel_leave_one_out.csv)


#### Gao 固定面板补充参考检索

按确切底物选择具有独立论文依据的野生型参考，使用原有阈值在 5 条冻结测试序列上运行 MMseqs2 和 Pfam。测试序列全部保留在原 *Cellulomonas fimi* 视图，视图规模为 3,760。这些结果属于开发面板。

| 反应 | R2 候选 | 实验检出 / 已知阳性 | 移除同家族参考后的命中 | 精确 Rhea 方向匹配 |
| --- | ---: | ---: | ---: | ---: |
| 槐糖水解 | 5 | 2 / 2 | 0 | 0 |
| 昆布二糖水解 | 5 | 2 / 2 | 0 | 0 |
| pNP-β-D-葡糖苷水解 | 5 | 4 / 4 | 0 | 0 |
| 木二糖水解 | 0 | 0 / 1 | 原参考均为家族外 | 0 |

同一套精确方向和立体化学规则核对了 26,250 条冻结 Rhea 结构记录。缺少精确对应的任务没有生成 R0 命中率。Pfam 的模型训练成员未单独审计。 [检索、参考证据和家族留出收据](fixed_a00_references/receipt.json)


#### Gao 和 Esterase 的 DRFP 对照

Gao 的 5/5 条固定面板序列位于 3,760 条蛋白的 *Cellulomonas fimi* 视图。
Esterase 的 124 条历史序列中，有 0 条位于正式的 18,050 条多物种冻结库。固定面板分析按实际库覆盖范围计算。 [逐反应 DRFP 收据](fixed_r1_receipt.json)

| 面板 | 反应 | 结构近邻 | 可查蛋白关联的来源反应 | 面板候选数 |
| --- | --- | ---: | ---: | ---: |
| A00 | cellobiose_hydrolysis | 14 | 5 | 0 |
| A00 | sophorose_hydrolysis | 17 | 5 | 0 |
| A00 | laminaribiose_hydrolysis | 2 | 0 | 不可估计 |
| A00 | xylobiose_hydrolysis | 0 | 0 | 0 |
| A00 | pnp_beta_glucoside_hydrolysis | 82 | 0 | 不可估计 |
| A01 | hexyl_acetate_hydrolysis | 2 | 1 | 不可估计 |
| A01 | octyl_acetate_hydrolysis | 2 | 1 | 不可估计 |
| A01 | ethyl_acetate_hydrolysis | 15 | 2 | 不可估计 |
| A01 | propyl_acetate_hydrolysis | 2 | 1 | 不可估计 |
| A01 | butyl_acetate_hydrolysis | 2 | 1 | 不可估计 |

Esterase 固定面板另外按论文登记的编号核对 NCBI Protein/CDS 和 UniParc。105/124 条序列获得确切的公开档案关联。在该已关联子集，已开展的 6 项目标或相似反应注释对照合计返回 0 条候选。子集以外的历史序列没有纳入这组命中率分母，原始历史标签仍保留。 [Esterase 序列关联](fixed_a01_ncbi/mapping.csv) · [按条件分组的注释对照](fixed_a01_ncbi_associations.csv)

#### PpEST 固定面板连续活性对照

该面板包含 2,123 条 PpEST 类 SGNH 水解酶序列。三个任务均使用作者原始平均 MaxV，排除了 60℃ 和 90℃ 预处理任务。EzHit 完成五检查点全量评分，MMseqs2 和 Pfam 使用事先按底物归档的独立文献参考。
同源过滤排除了 1,460 条与公开 EzHit 训练或验证成员达到预设同源阈值的序列。三个有方向的完整反应均未在已核验归档发现精确重合。序列相关背景可能仍有残余暴露。

| 原实验底物 | 实测序列 | MMseqs2 Spearman | Pfam Spearman | EzHit Spearman | 同源过滤后 EzHit Spearman |
| --- | ---: | ---: | ---: | ---: | ---: |
| pNP-乙酸酯 | 1,561 | -0.023 | 0.060 | -0.101 | -0.149 |
| pNP-丁酸酯 | 1,572 | 0.032 | 0.010 | -0.161 | -0.201 |
| pNP-辛酸酯 | 1,547 | 0.050 | -0.060 | -0.183 | -0.264 |

表内各方法按自身具有分数且已测量的序列计算。相同候选子集的系数、各轮次统计、Top-K 实测覆盖和中位 MaxV 均另附。原始表未提供可核实的二元检测规则，应用评价限于连续读数排序。该面板有 0 条精确序列位于现行开放冻结库。
 [相关系数](fixed_b01_ppest/quantitative_correlations.csv) · [预算覆盖](fixed_b01_ppest/quantitative_topk.csv) · [各通道核验](fixed_b01_ppest/channel_receipt.json) · [作者试验与数据来源](https://www.biorxiv.org/content/10.64898/2026.06.02.729712v1.full)

三个底物上，融合排序和任一单检查点的 Top-10 交集为 4–8 条，完整排序的 Spearman 相关为 0.441–0.988。汇总同时保留训练同源过滤前后的检查点重叠，模型间一致性尚无概率校准依据。 [五个检查点排名对照](fixed_b01_ppest/checkpoint_rank_agreement.csv)


#### Huang 2015 固定面板补充检索

UniProt 2026_04 与 214 条面板序列中的 190 条精确匹配。经 UniProt 和 UniParc 的公开 accession 链接，核对了 684 个 NCBI 蛋白编号，214 条面板序列拥有精确匹配的 NCBI 版本。4 个有映射的目标在这些 NCBI 版本内共找到 0 条方向性 Rhea 或完整 EC 注释候选。对照范围为已验证的 accession 关联。NCBI 记录级文献没有被当作特定实验的直接证据。 [序列映射](fixed_a02/ncbi_mapping.csv) · [注释收据](fixed_a02/ncbi_annotation_receipt.json)
R2 参考酶来自面板以外的直接实验注释，排除了与面板完全相同的序列和已识别的同研究来源。MMseqs2 和 Pfam 使用原阈值处理所有 214 条历史全长序列。R2 表中的实测比例按各底物分别计算。

| 底物水解 | R2 候选 | 实验检出 | 实验未检出 | 可评价阳性 | DRFP 结构相似反应数（去掉目标本身） |
| --- | ---: | ---: | ---: | ---: | ---: |
| D-核糖-5-磷酸 | 107 | 22 | 85 | 52 | 62 |
| D-半乳糖-6-磷酸 | 不可估计 | 不可估计 | 不可估计 | 不可估计 | 56 |
| D-葡萄糖-6-磷酸 | 107 | 17 | 90 | 46 | 62 |
| D-甘露糖-6-磷酸 | 107 | 16 | 91 | 45 | 62 |
| D-果糖-6-磷酸 | 107 | 20 | 87 | 52 | 61 |

A02 的 DRFP 结构匹配没有落入现有具备蛋白检索支撑的反应范围，因此 R1 的固定面板蛋白命中率不可估计。D-半乳糖-6-磷酸缺少精确 Rhea 对应及符合要求的参考。各 SFLD 亚组结果为观察到的覆盖，当前没有该面板的亚组留出检索结果。

[固定面板运行收据](fixed_a02/receipt.json) · [参考酶排查](fixed_a02/reference_audit.csv) · [UniProt 序列映射](fixed_a02/uniprot_mapping.csv) · [通道并集对照](fixed_a02_pairwise.csv) · [各 EzHit 检查点排序重叠](fixed_a02_ezhit_checkpoint_ablation.csv) · [实验阳性的检查点排名](fixed_a02_positive_ezhit_ranks.csv) · [Huang 2015](https://pubmed.ncbi.nlm.nih.gov/25848029/) · [独立拟南芥参考酶研究](https://pubmed.ncbi.nlm.nih.gov/23179445/)

| 底物水解 | MMseqs2 Top-10 检出 | Pfam Top-10 检出 | EzHit Top-10 检出 |
| --- | ---: | ---: | ---: |
| D-核糖-5-磷酸 | 3 | 3 | 1 |
| D-半乳糖-6-磷酸 | 不可估计 | 不可估计 | 1 |
| D-葡萄糖-6-磷酸 | 0 | 2 | 0 |
| D-甘露糖-6-磷酸 | 1 | 2 | 1 |
| D-果糖-6-磷酸 | 3 | 3 | 2 |

乙酸乙酯开放检索在排除同一反应和同研究来源的 R1 敏感性分析中保留 1 条候选，历史阳性仍在冻结库外。 [R1 来源敏感性](r1_strict_sensitivity.csv)

#### Li 2020 转氨酶固定面板

原始工作表与 Goldman 发布的连续、二分类表逐条核对，共 450 个配对。对三个具有精确正向 Rhea 对应的底物使用相同的 25 条全长序列。UniProt 精确命中 9 条序列，关联 NCBI Protein 精确命中 25 条。R2 的参考酶来自独立研究。R1 在完整 Rhea 结构索引中检索，蛋白关联只回查预定的三个氨基酸底物反应，并排除目标反应本身和缺少试验前明确文献的关联。

| 反应 | 可评价阳性 | R0 检出 | R2 并集检出 | EzHit Top-5 检出 | 训练归档正向完全重合行 |
| --- | ---: | ---: | ---: | ---: | ---: |
| L-丙氨酸 | 19 | 8 | 11 | 2 | 168 |
| L-缬氨酸 | 12 | 9 | 10 | 4 | 360 |
| L-天冬氨酸 | 8 | 1 | 7 | 0 | 546 |

按表内顺序，R2 相比 R0 分别补回 3、1、6 条实测阳性。这三项的 R0 阳性均已包含在 R2 结果中。R2 在 3 个有实测阳性的底物–类群组合中没有召回阳性。每项反应只有一个独立参考类群，参考类群移除后缺少剩余种子，无法评价严格家族留出。 [两两组合](fixed_a03_li/fixed_panel_pairwise.csv) · [按类群分组](fixed_a03_li/family_generalization.csv)

训练或验证归档发现 5 条精确序列重合，按同源阈值共剔除 21 条。三个反应都有正向训练暴露，过滤后的结果属于敏感性分析。现行开放库覆盖该固定面板的 2 条序列。二分类沿用 Goldman 原处理规则。原始筛选的温度、pH 和读数单位仍待核对。 [A03 固定面板命中](fixed_a03_li/experimental_hit_rate.csv) · [Top-K](fixed_a03_li/precision_at_k.csv) · [逐对暴露](fixed_a03_li/sequence_reaction_exposure.csv) · [移除通道](fixed_a03_li/fixed_panel_leave_one_out.csv) · [检索收据](fixed_a03_li/retrieval_receipt.json) · [Li 2020](https://doi.org/10.1021/acscatal.0c01895)


#### Huang 2015 糖磷酸开放式回测

五个反应使用同一 18,050 条冻结库。逐序列和反应核对复用了 13 条固定面板的原生 EzHit 输出。

| 反应 | 实验阳性在库 / 全部 | R0 候选 / 检出 | R1 候选 / 检出 | R2 候选 / 检出 | R3 候选 / 检出 |
| --- | ---: | ---: | ---: | ---: | ---: |
| D-核糖-5-磷酸 | 5 / 52 | 0 / 0 | 0 / 0 | 28 / 2 | 4177 / 0 |
| D-半乳糖-6-磷酸 | 3 / 32 | 不可估计 | 0 / 0 | 不可估计 | 1097 / 0 |
| D-葡萄糖-6-磷酸 | 5 / 46 | 0 / 0 | 0 / 0 | 56 / 2 | 1052 / 0 |
| D-甘露糖-6-磷酸 | 5 / 45 | 0 / 0 | 0 / 0 | 28 / 2 | 1650 / 0 |
| D-果糖-6-磷酸 | 6 / 52 | 0 / 0 | 0 / 0 | 28 / 2 | 200 / 0 |

完整四通道可比的 4 个反应共召回 8/21 个库内实测阳性配对。半乳糖-6-磷酸有完整反应式，缺少精确 Rhea 映射与独立参考酶，仅评价 R1 化学检索和 R3。R0 的数据范围为冻结库已有注释。 [开放命中](fixed_a02/open_frozen_v2/experimental_hit_rate.csv) · [通道状态](fixed_a02/open_frozen_v2/channel_completion.csv) · [移除通道](fixed_a02/open_frozen_v2/fixed_panel_leave_one_out.csv) · [训练暴露敏感性](fixed_a02/open_frozen_v2/training_exposure_sensitivity.csv)

CCI 中断后从原评分库续跑，对已回传的 15,087 条断点记录逐条比对。独立目录逐字节重建了 16 个评价文件。 [断点核验](fixed_a02/open_frozen_v2/recovery_receipt.json) · [离线复验](fixed_a02/open_frozen_v2/offline_replay_validation.json)


#### Li 2020 转氨酶开放式对照

三个反应使用同一 18,050 条冻结库。EzHit 在 CCI 完成 18,050 条全长序列的五检查点评分，其中 2 条和固定面板的既有评分逐项一致。R2 使用同一蛋白库的 MMseqs2 和已核验的全 Pfam-A 扫描。

| 反应 | 实验阳性在库 / 全部 | R0 候选 / 检出 | R1 候选 / 检出 | R2 候选 / 检出 | R3 候选 / 检出 |
| --- | ---: | ---: | ---: | ---: | ---: |
| L-丙氨酸 | 2 / 19 | 4 / 0 | 0 / 0 | 74 / 0 | 10 / 0 |
| L-天冬氨酸 | 0 / 8 | 7 / 0 | 0 / 0 | 74 / 0 | 4687 / 0 |
| L-缬氨酸 | 2 / 12 | 7 / 2 | 0 / 0 | 14 / 2 | 4 / 0 |

三项普通入口的在线注释返回不可用，预先指定 Rhea–EC 后单独调用原生在线流程，UniProt 和 NCBI 均完成的收据覆盖 0/3 项，独立核验到完整 UniProt 分页 3/3 项。R0 使用相应的完整双库结果、完整 UniProt 结果，或冻结库中已有的 Rhea 与完整 EC 记录。入库阳性用于召回分母，未入库的阳性和无对应试验记录的候选保留各自状态。 [开放式命中表](fixed_a03_li/open_frozen_v2/experimental_hit_rate.csv) · [范围审计](fixed_a03_li/open_frozen_v2/assay_search_space_audit.csv) · [通道状态](fixed_a03_li/open_frozen_v2/channel_completion.csv) · [阳性原生排名](fixed_a03_li/open_frozen_v2/in_scope_lab_assays.csv)

按酶–反应配对计算，四通道并集召回了 2/4 个库内实测阳性。同一序列可在不同反应中有不同标签。两两组合和逐一移除均按反应分别计算。 [两两组合](fixed_a03_li/open_frozen_v2/pairwise.csv) · [逐一移除](fixed_a03_li/open_frozen_v2/leave_one_out.csv)

NCBI 的三项 EC 查询分别报告 85,827, 205,753, 257,594 个上游匹配。这些计数用于诊断下载规模，未纳入候选池或评估分母。 [NCBI 查询收据](fixed_a03_li/open_frozen_v2/ncbi_provider_counts.json)

独立目录用冻结输入与评分归档逐字节重建了 16 个评价文件。 [离线复验收据](fixed_a03_li/open_frozen_v2/offline_replay_validation.json)


训练暴露过滤表保留原始结果以供对照。乙酸乙酯的同反应训练暴露使该任务退出严格评估。其余可开展的过滤敏感性只剔除已观测到的暴露，残余暴露状态仍为未知。

[暴露过滤敏感性](exposure_filtered_sensitivity.csv) · [固定面板可用范围](fixed_panel_availability.csv)

Top-K 表同时给出覆盖率与已测阳性比例。标准 Precision@K 仅在达到 K 条且标签完整时提供。首个检出之前已有未测记录时，MRR 记为不可估计。连续活性统计只在同一底物、同一实验端点内计算。

### 家族与推荐边界

在纤维二糖的两个已知阳性上，R2 的完整结果覆盖 GH1 与 GH3。对已封存证据逐家族去掉同家族参考后，两个留出家族分别失去各自的唯一阳性命中。该样本检验的是参考家族依赖。固定面板表也按原始家族标签分别统计 Gao 和 Esterase，按 SFLD 亚组分别统计 Huang。固定面板的分组指标表示观察到的覆盖。

乙酸乙酯固定面板按原实验的 Family IV 标签留出，并实际重跑 MMseqs2 和 Pfam。对该家族的 7 条历史阳性，移除 Family IV 参考酶 Q8KQK1 后，MMseqs2 的命中由 7 降至 0，仅使用保留参考酶关联 Pfam 的命中由 7 变为 0。本对照验证参考酶与关联 Pfam 的移除，剩余 Pfam 的训练成员未独立审计。 [Family IV 来源](https://www.brenda-enzymes.org/enzyme.php?OrganismID=5092&UniProtAcc=Q8KQK1&ecno=3.1.1.113) · [保留参考酶的结构分类](https://pubmed.ncbi.nlm.nih.gov/26787467/) · [实际重跑收据](fixed_r2/58149_FIV/receipt.json)

对候选进行湿实验优先级判断时，R0 和 R2 可提供可追溯的现有支撑，R1 提供反应化学依据，R3 独有候选需要独立实验验证。

[训练暴露收据](testset_audit/training_receipt.json) · [来源审计](testset_audit/dataset_manifest.csv) · [搜索空间阳性覆盖](positive_search_space_coverage.csv) · [实测命中率](experimental_hit_rate.csv) · [预算召回](recall_at_k.csv) · [预算精确率](precision_at_k.csv) · [数据集等权宏平均](overall_dataset_macro.csv) · [家族覆盖](family_generalization.csv) · [结果工作簿](ablation_results.xlsx)

原始试验来源可核对 Gao 与 Wakarchuk 2014 和 Martínez-Martínez 等 2018。 [Gao 2014](https://pubmed.ncbi.nlm.nih.gov/25225266/) · [Esterase 2018](https://pubmed.ncbi.nlm.nih.gov/29182315/)

### 复现顺序

使用 Python 已安装 NumPy、SciPy、Matplotlib、openpyxl 与 xlrd 的分析环境。默认输出均为 `results/phase3_ablation_final`。A02 已完成评分可直接从和本次报告同仓库发布的归档载入。

```text
python -m tools.audit_phase3_testset
python -m tools.phase3_assay_labels
python -m tools.phase3_assay_exposure
python -m tools.phase3_training_homology
python -m tools.phase3_ablation --output results/phase3_ablation_final
python -m tools.phase3_a02_retrieval --online
python -m tools.phase3_a02_ncbi --online
python -m tools.phase3_fixed_similarity
python -m tools.phase3_a01_annotation --online
python -m tools.phase3_gao_references --online
python -m tools.phase3_assay_evaluation
python -m tools.phase3_ppest_panel
python -m tools.phase3_ppest_compare references --online
python -m tools.phase3_ppest_compare exposure
python -m tools.phase3_ppest_compare evaluate
python -m tools.phase3_li_panel
python -m tools.phase3_li_compare retrieve --online
python -m tools.phase3_li_compare exposure
python -m tools.phase3_li_compare evaluate
python -m tools.phase3_li_open retrieve
python -m tools.phase3_li_open live-uniprot
python -m tools.phase3_li_open live-providers
python -m tools.phase3_li_open probe-ncbi
python -m tools.phase3_li_open evaluate
python -m tools.phase3_yang_labels <Oxford GTPredict_All_Data.zip 或原始受体 XLS>
python -m tools.phase3_benchmark_eligibility
python -m tools.phase3_ablation_deliverables
```

独立目录复验了 6 张基础消融结果表的原生字段。输入使用已发布的冻结检索归档和按哈希核对的历史实验面板。 [基础消融复验收据](core_offline_replay_validation.json) · [冻结实验输入](core_assay_inputs.zip)

在独立的发布检出目录解包冻结实验输入，并从该目录执行以下两条命令即可重算基础消融表。现有发布目录已包含纤维二糖物种过滤前的核验快照。

```text
python -m zipfile -e results/phase3_ablation_final/core_assay_inputs.zip .
python -m tools.phase3_ablation --output results/phase3_ablation_final
```
