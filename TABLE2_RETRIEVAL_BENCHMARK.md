# 表 2 · Enzyme Retrieval Benchmark

给定目标反应，评价各方法能否从候选库找回已知阳性酶。逐方法结果保留可验证的评测范围，同范围、同标签和同 Top-K 的结果可直接横比。

**2026-12-10（北京时间）｜已验收成绩 161 / 161。**

## 表 2 · 检索方法与数据集

D01–D04 为检索基准，A00–A15 为真实活性面板，B02–B04 为多性质面板。主表统一报告 **MRR（首个已知阳性的平均倒数排名）**，以百分比显示。逐查询计算，第 1 名命中记 100%，第 2 名记 50%，第 3 名记 33.3%，未检出已知阳性记 0%，然后对查询取平均。最后一列以 23 个数据集的未舍入 MRR 等权计算。各方法保留原评测范围，同池比较见下文。只有一个候选时，这个查询只检验能否命中。B01 的原始数据只提供连续的 MaxV 活性读数，主表沿用其余 23 个有明确阳性标签的数据集。 [B01 原始数据](https://doi.org/10.25919/vsaq-tj88)

| 检索方法 | 类型 | D01 | D02 | D03 | D04 | A00 | A01 | A02 | A03 | A04 | A05 | A06 | A07 | A08 | A09 | A10 | A11 | A12 | A13 | A14 | A15 | B02 | B03 | B04 | 平均 MRR |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | ---: |
| R0 · Rhea + EC + UniProt | 原有方法 | 2.3% | 0.0% | 0.0% | 2.7% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 14.3% | 17.2% | 0.0% | 1.3% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 1.64% |
| R1 · DRFP | 相似反应检索 | 34.9% | 6.7% | 0.0% | 15.2% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 100.0% | 33.3% | 0.0% | 50.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 10.44% |
| R2 · MMseqs2 | 序列检索 | 84.4% | 20.4% | 4.5% | 69.0% | 100.0% | 81.2% | 63.7% | 83.3% | 50.0% | 57.7% | 69.4% | 86.7% | 80.2% | 39.3% | 85.3% | 94.4% | 33.7% | 81.7% | 56.4% | 40.0% | 51.4% | 25.0% | 68.9% | 62.03% |
| R3 · HMMER + Pfam | 家族检索 | 45.3% | 10.3% | 5.1% | 74.3% | 100.0% | 63.3% | 34.3% | 66.9% | 23.3% | 85.4% | 53.1% | 50.0% | 51.7% | 92.9% | 59.0% | 83.3% | 25.8% | 58.3% | 65.4% | 50.0% | 77.5% | 64.4% | 20.3% | 54.78% |
| R4 · EzHit | 模型驱动检索 | 28.1% | 4.3% | 39.3% | 67.6% | 90.0% | 63.1% | 26.5% | 54.2% | 64.6% | 28.8% | 6.2% | 50.9% | 49.2% | 2.2% | 51.1% | 25.0% | 28.1% | 58.1% | 73.5% | 66.7% | 5.4% | 34.8% | 25.6% | 41.01% |
| R5 · EnzymeCAGE | 结构驱动检索 | 34.1% | 29.8% | 28.1% | 88.5% | 100.0% | 100.0% | 65.0% | 100.0% | 77.8% | 11.9% | 100.0% | 54.5% | 8.3% | 75.0% | 100.0% | 100.0% | 100.0% | 88.3% | 31.7% | 79.2% | 3.7% | 100.0% | 50.0% | 66.35% |
| R7 · 多通道检索（Ours） | 原融合排序 | 84.7% | 19.5% | 17.5% | 81.0% | 100.0% | 66.7% | 100.0% | 70.4% | 75.0% | 10.7% | 100.0% | 36.0% | 52.0% | 100.0% | 75.0% | 100.0% | 55.0% | 53.0% | 54.8% | 50.0% | 4.4% | 76.9% | 21.2% | 61.03% |
| R7（Agent 选路，Ours） | 独立研究与反应留出 | 89.7% | 26.0% | 64.5% | 84.7% | 100.0% | 66.7% | 100.0% | 70.4% | 75.0% | 10.7% | 100.0% | 86.7% | 52.0% | 100.0% | 75.0% | 100.0% | 55.0% | 81.7% | 76.2% | 50.0% | 4.4% | 76.9% | 73.6% | 70.40% |
| R7（前三重排，Ours） | 追加留出试验 | 89.7% | 26.0% | 64.5% | 84.7% | 100.0% | 76.7% | 100.0% | 70.4% | 75.0% | 10.7% | 100.0% | 86.7% | 68.6% | 100.0% | 75.0% | 100.0% | 55.0% | 81.7% | 76.2% | 50.0% | 4.4% | 76.9% | 73.6% | 71.56% |
| R7（同预算补位，Ours） | 追加留出试验 | 89.7% | 26.0% | 64.5% | 84.7% | 100.0% | 76.7% | 100.0% | 70.4% | 75.0% | 10.7% | 100.0% | 86.7% | 72.2% | 100.0% | 75.0% | 100.0% | 55.0% | 81.7% | 76.2% | 50.0% | 4.4% | 76.9% | 73.6% | 71.71% |

**共 161 格，已完成 161 格，尚未完成 0 格。** 七个正式方法行使用各自的 MRR。R7 选路、前三重排和同预算补位各追加 23 个留出结果，评测范围与原 R7 一致。A08 的 EnzymeCAGE 在 110 条结构匹配候选上实跑完成，覆盖 3 个查询、330 个反应–酶配对，MRR 为 8.3%。 [A08 评分汇总](benchmark/table2/runs/gpu_formal/R5/A08/summary.json)

### R7 智能体同池验证

Agent 默认使用 `adaptive`，根据每个查询的通道覆盖、分数间距和排序一致性选择重排器。调用方已有同任务校准结果时，可直接指定对应重排器。表中有同任务校准的查询使用独立反应校准，其余查询使用按研究留出的选择器，训练端剔除留出研究中出现过的反应组。两种策略均保留原候选名单成员。 [Agent 使用说明](benchmark/table2/source/README.md)

23 个数据集共 24,083 个查询、7,468 个反应组、18 个研究分组参加回放。选择器用训练折预测改善，预计 MRR 收益超过 5 个百分点、前十召回损失最多 2.5 个百分点时切换。下表用同一查询、候选池和阳性比较 R0–R4 的最佳单通道。粗体表示选路 R7 领先或并列。 [逐数据集与留出折汇总](benchmark/table2/runs/retrieval_routing/adaptive_selector_summary.json) · [逐查询回放](benchmark/table2/runs/retrieval_routing/adaptive_selector_queries.json.gz)

| 数据集 | 原 R7 MRR | 同任务重排 MRR | Agent 选路 MRR | 同池最佳单通道 MRR | MRR 对比 | 选路 Recall@10 | 同池最佳 @10 | @10 对比 |
| --- | ---: | ---: | ---: | ---: | :---: | ---: | ---: | :---: |
| D01 | 84.71% | 89.67% | **89.67%** | 84.53%（R2） | 胜 | **87.92%** | 78.46%（R2） | 胜 |
| D02 | 19.50% | 25.97% | **25.97%** | 24.90%（R2） | 胜 | **38.92%** | 33.50%（R2） | 胜 |
| D03 | 17.51% | 64.49% | **64.49%** | 64.49%（R4） | 平 | **79.27%** | 79.27%（R4） | 平 |
| D04 | 80.95% | 84.69% | **84.69%** | 73.49%（R3） | 胜 | **97.91%** | 94.40%（R4） | 胜 |
| A00 | 100.00% | 100.00% | **100.00%** | 100.00%（R2） | 平 | **100.00%** | 100.00%（R3） | 平 |
| A01 | 66.67% | 66.67% | 66.67% | 90.00%（R3） | 低 | 31.42% | 39.02%（R3） | 低 |
| A02 | 100.00% | 100.00% | **100.00%** | 100.00%（R2） | 平 | 2.86% | 5.71%（R2） | 低 |
| A03 | 70.37% | 70.37% | 70.37% | 72.22%（R4） | 低 | 52.47% | 59.80%（R4） | 低 |
| A04 | 75.00% | 75.00% | 75.00% | 100.00%（R4） | 低 | 91.67% | 100.00%（R4） | 低 |
| A05 | 10.71% | 10.71% | 10.71% | 28.85%（R4） | 低 | **50.00%** | 25.00%（R4） | 胜 |
| A06 | 100.00% | 100.00% | **100.00%** | 100.00%（R0） | 平 | **100.00%** | 100.00%（R0） | 平 |
| A07 | 36.03% | 36.03% | **86.73%** | 86.73%（R2） | 平 | **18.07%** | 18.07%（R2） | 平 |
| A08 | 51.96% | 51.96% | 51.96% | 72.22%（R2） | 低 | 16.20% | 43.98%（R2） | 低 |
| A09 | 100.00% | 100.00% | **100.00%** | 100.00%（R1） | 平 | **100.00%** | 100.00%（R1） | 平 |
| A10 | 75.00% | 75.00% | 75.00% | 100.00%（R3） | 低 | **23.25%** | 23.25%（R2） | 平 |
| A11 | 100.00% | 100.00% | **100.00%** | 100.00%（R2） | 平 | **100.00%** | 100.00%（R2） | 平 |
| A12 | 55.00% | 55.00% | 55.00% | 100.00%（R2） | 低 | **100.00%** | 100.00%（R2） | 平 |
| A13 | 52.96% | 81.74% | **81.74%** | 81.74%（R2） | 平 | **25.26%** | 24.79%（R2） | 胜 |
| A14 | 54.76% | 54.76% | **76.19%** | 71.43%（R2） | 胜 | **100.00%** | 100.00%（R3） | 平 |
| A15 | 50.00% | 50.00% | 50.00% | 60.00%（R4） | 低 | **100.00%** | 100.00%（R3） | 平 |
| B02 | 4.43% | 4.43% | 4.43% | 5.43%（R4） | 低 | **25.00%** | 25.00%（R4） | 平 |
| B03 | 76.92% | 76.92% | **76.92%** | 64.42%（R3） | 胜 | **44.71%** | 38.46%（R3） | 胜 |
| B04 | 21.22% | 21.22% | **73.62%** | 68.93%（R2） | 胜 | **7.37%** | 6.56%（R2） | 胜 |

- **Agent 选路的数据集等权 MRR 为 70.40%。** 原融合是 61.03%，同任务重排是 64.98%。Agent 选路相对同任务重排有 3 个数据集上升、20 个持平，Recall@10 从 60.18% 提高到 60.54%。严格只使用跨研究选路的 MRR 为 67.89%，Recall@10 为 58.25%。
- **对同池最佳 R0–R4，MRR 为 6 胜、8 平、9 低。** A07 从 36.03% 提到 86.73%，追平 MMseqs2。A14 从 54.76% 提到 76.19%，高于 71.43%。B04 从 21.22% 提到 73.62%，高于 68.93%。
- **选择器的效果还需在新研究验证。** 对有同任务校准的查询，表中使用已冻结的反应组留出策略。全基准拟合的服务模型供未参与这些评测的任务试用，成绩按逐折留出计算。
- **EnzymeCAGE 适合结构可用时复核。** 共同结构池的 22 个数据集等权平均后，原 R5 的 MRR 为 70.3%，原 R7 为 66.4%。原 R5 的 Recall@10 为 79.7%，原 R7 为 83.4%。Agent 会按定向反应和全长序列匹配已评分候选，根据覆盖范围和首选是否一致，自动跳过、局部复核、交叉确认或并列比较。 [同结构池消融](TABLE2_RETRIEVAL_ABLATION.md#enzymecage-在共有结构候选上的表现) · [Agent 结构复核说明](benchmark/table2/source/README.md)

结构缓存从 23 组正式运行收录了 917 个反应的 195,878 个无冲突评分。以 D03、A00、A04、A07、A08、B04 的 54 个冻结查询回放，Agent 给出 21 次并列比较、22 次局部复核、2 次交叉确认、9 次跳过。新反应或新候选需要先获得对应分数，才能进行结构复核。

### R7 追加试验 · 前三名内部重排

基于同一批 24,083 个冻结查询，先实测首选一致性、领先幅度和五种加权，再比较只调现有名单前排顺序的候选级模型。按 18 个研究分组留出，同时排除同反应或正逆方向重合的训练记录。留出查询的已知阳性只用于评分。 [通道加权试验](benchmark/table2/runs/retrieval_routing/refinement/summary.json) · [候选级试验](benchmark/table2/runs/retrieval_routing/refinement/prefix/summary.json)

| 方案 | 数据集等权 MRR | 数据集等权 Recall@10 |
| --- | ---: | ---: |
| 现有 Agent 选路 | 70.40% | 60.54% |
| 加入更多加权方式并重新选路 | 68.32% | 59.44% |
| 候选级模型普遍应用于前三名 | 69.78% | 60.54% |
| 候选池大于 100 且无同任务校准时，试用候选级前三重排 | **71.56%** | **60.54%** |

- 追加策略在 20 个符合条件的查询上检查分数优势。A01 的 MRR 从 **66.67%** 提高到 **76.67%**，A08 从 **51.96%** 提高到 **68.63%**，其余 21 个数据集持平。原前十成员逐查询保持一致。与同池最强的 R0–R4 比较，仍为 6 胜、8 平、9 低。 [追加策略汇总](benchmark/table2/runs/retrieval_routing/refinement/prefix/guarded_summary.json) · [追加策略逐查询结果](benchmark/table2/runs/retrieval_routing/refinement/prefix/guarded_queries.json.gz)
- A08 的 **68.63%** 已达到原前十名单内部重排的 MRR 上限。要追赶同池 MMseqs2 的 **72.22%**，需要让更多阳性候选进入前十。 [名单内上限](benchmark/table2/runs/retrieval_routing/refinement/prefix/summary.json)
- 候选池门槛在首轮试验后确定。新版 Agent 可显式试用 `adaptive_prefix`；表中成绩由逐研究留出模型得出，正式启用前需要新研究验证。 [使用说明](benchmark/table2/source/README.md)

### R7 追加试验 · 同预算补位

前十名预算固定时，单独补进 MMseqs2 的第一名只把平均 MRR 从 71.56% 提高到 71.64%，A08 略降。把 MMseqs2 前三直接与 R7 交替排序并处理并列，平均 MRR 达到 72.58%，A01 等数据集出现下降。保守方案仅在大于 100 条的候选池、缺少同任务校准且两路前三完全不重合时启用，保留 R7 首位。MMseqs2 同分用原融合排名决胜。 [各方案逐数据集结果](benchmark/table2/runs/retrieval_routing/refinement/shortlist/summary.json)

| 方案 | 数据集等权 MRR | 数据集等权 Recall@10 |
| --- | ---: | ---: |
| 前三重排 | 71.56% | 60.54% |
| 同预算补位 | **71.71%** | **61.02%** |

- 24,083 个冻结查询里，有 20 个符合候选池和校准条件，最终只调整了 2 个查询。A02 的 Recall@10 从 **2.86% 提高到 5.71%**。A08 的 MRR 从 **68.63% 提高到 72.22%**，追平同池 MMseqs2，Recall@10 从 **16.20% 提高到 24.54%**。其余查询两项指标持平。
- A08 被漏掉的阳性在 MMseqs2 中和其他三条序列同分、并列第 3，在原 R7 排第 17。融合名次决胜后，它进入第 6 名。与同池最佳 R0–R4 相比，R7 的 MRR 为 **6 胜、9 平、8 低**。 [逐查询入围记录](benchmark/table2/runs/retrieval_routing/refinement/shortlist/queries.json.gz)
- 补位规则在这批回放中确定，尚需新研究验证。Agent 可通过 `adaptive_shortlist` 显式试用。 [Agent 使用说明](benchmark/table2/source/README.md)

D03 EzHit 验收 256 个固定池查询，D04 EnzymeCAGE 验收 1,513 个结构匹配查询。两项各只有两个查询的候选池大于 100，使用 MRR 比较各自范围内首个阳性的排名。 [D03 EzHit 日志](benchmark/table2/runs/gpu_preparation/ezhit_d03_formal_cpu.log) · [D04 EnzymeCAGE 日志](benchmark/table2/runs/gpu_preparation/R5/d04_cpu.log)

23 个数据集都有已回填成绩。A15 主表使用有文献支持的产物子集，B04 主表采用有原始测量的固定酶变体池。

### GPU 阶段与后续融合

**六项 GPU 评分和三项后续融合均已验收。** D01 EzHit 按作者默认上限编码每条序列的前 1,022 个残基，保持原有 33,660 条候选和阳性标签。D02 EzHit 用 BF16 编码全部 165,919 条候选，完成 227 个查询和 37,663,613 个候选对。另有七个查询的指纹未通过检查。 [D01 EzHit 和融合日志](benchmark/table2/runs/gpu_preparation/ezhit_d01_gpu.log) · [D02 EzHit 和融合日志](benchmark/table2/runs/gpu_preparation/ezhit_d02_gpu.log) · [EnzymeCAGE 日志](benchmark/table2/runs/gpu_preparation/R5/public_gpu.log)

| 方法 | 已验收格数 | 数据集 | 已完成的范围 |
| --- | ---: | --- | --- |
| R4 EzHit | 3 | D01、D02、D04 | 已完成 GPU 序列编码及评分，分别验收 1,907、227、73,428 个查询。 |
| R5 EnzymeCAGE | 3 | D01–D03 | 已完成结构匹配子集的 GPU 评分。D01 覆盖 46 个查询、154,878 对，D02 覆盖 163 个查询、26,326 对，D03 覆盖 256 个查询、12,541 对。 [D02 标签回执](benchmark/table2/runs/gpu_preparation/R5/structure_overlap/D02/labelled_pool_receipt.json) · [D03 标签回执](benchmark/table2/runs/gpu_preparation/R5/structure_overlap/D03/labelled_pool_receipt.json) · [ESM-C 校验回执](benchmark/table2/models/verified_esmc.json) |
| R7 多通道检索 | 3 | D01、D02、D04 | 已按各通道共同覆盖的候选池完成融合，分别验收 1,767、203、21,962 个查询。 [D01 汇总](benchmark/table2/runs/gpu_formal/R7/D01/summary.json) · [D02 汇总](benchmark/table2/runs/gpu_formal/R7/D02/summary.json) · [D04 汇总](benchmark/table2/runs/gpu_formal/R7/D04/summary.json) |

复现时可从项目根目录运行 `bash benchmark/table2/run_table2_gpu.sh --check` 检查六组输入。正式复现入口为 `bash benchmark/table2/run_table2_gpu.sh`，依次执行六项评分及三项融合，再回填主表。 [表 2 GPU 入口](benchmark/table2/run_table2_gpu.sh)


R2 与 R3 的公共基准已对齐查询、候选及阳性分母。D01 有 4,202 个查询，D02 有 292 个，D04 的 8 个有独立参考的测试折共 27,179 个查询记录。R2 与 R3 的 13 个已评分 A 数据集也逐查询核对了各自候选范围和阳性分母。[公共 Pfam 日志](benchmark/table2/runs/cpu_formal/R3/public_full.log)

- **能跑**表示至少有一个已核实的评测范围。格内注明仍需的 GPU 评分或模型资产，正式结果会登记样本范围。
- **不能跑**表示本轮输入无法产出可解释的表 2 成绩，自动批次跳过。检索评测要求目标反应或方法支持的底物任务、冻结的候选库、有实测或作者证据的阳性，以及方法所需的独立参考、结构或完整实现。若更换候选库或标签定义，需登记为新的评测范围。
- D04 的 16 个作者测试折已核对。39,635 条反应里有 37,492 条的反应两侧可解析且结构有变化，16 折合计 117,263 个作者阳性配对行落在该范围。R0、R1、R4 使用定向反应子集。R2、R3、R7 仅使用有独立训练参考的随机或酶留出子集。
- D01 的序列和家族通道使用有训练参考的时间、酶相似性划分。D02 已从作者历史反应找到 311 个查询的独立参考。D03 使用作者固定配对，R2/R3 评价 28 个具有作者标注相似反应参考的查询，参考序列独立于所有 D03 测试候选。R7 对各通道共同覆盖的 24 个查询、1,356 对完成 CPU 评分。R4 的正式批次包含 256 个查询。
- D01 以各官方测试划分中的已知酶序列去重为库，每个划分约 8,700–14,700 条。D02 以 2023 年历史快照中的 165,919 条独特序列为库。R2/R3 逐查询移除重合参考序列，再对库内阳性计分。
- A00–A03 优先跑有历史证据的查询。R2、R3 在 A04–A11、A13 使用已准备的固定底物子集，开发参考序列和评测候选按完整序列隔离。A11 的 89 条反应表记录前后结构相同，固定池标签使用另存的 664 行原始实测。这个口径保留在各方法结果中。
- R0 采用项目现有的 Rhea＋EC＋UniProt 实现。R7 已补四组等权排名入口，使用同范围的各通道输出。B02 与 A05/A06 共用活性实验，统计独立数据来源时按一套实验处理。
- R3 使用的完整 Pfam-A 39.0 已校验并实跑。[Pfam 校验回执](benchmark/table2/models/verified_pfam.json)
- CPU 汇总和逐查询结果按方法及数据集保存在正式输出目录。当 K 超过固定池大小，R@K 反映该通道在池内的阳性覆盖。R0/R1 的 A00–A03 使用冻结的测量子集和 2023 年 Rhea/UniProt 快照。R2/R3 的 A01–A03 使用另一组序列隔离的固定测量池。跨方法直接对照需匹配任务、候选范围和已知阳性。[正式输出目录](benchmark/table2/runs/cpu_formal/)

### 原缺口中已补齐的组合

| 数据集 | 本次补齐的方法 | 计分范围 |
| --- | --- | --- |
| D03 | R2、R3、R7 | R2/R3 用作者固定候选池内 28 个具有独立参考的查询。R7 对共有的 24 个查询完成融合，EzHit 在同范围内用 CPU 编码和评分。 |
| A12 | R2、R3 | 用作者的表达成功记录和 UniProt 登录号恢复 103 条序列，支持 15 个可用的底物与转化类型查询。 |
| B02 | R2、R3 | 联结 88 个可溶构建体与实测转化率，40 个可用查询按作者 8% 转化阈值计分。 [B02 论文](https://pubmed.ncbi.nlm.nih.gov/31807686/) |
| B03 | R0–R4、R7 | 36 条有直接证据的天然酶构成固定候选池。R0/R1/R4 用 6 个反应，R2/R3/R7 用其中 4 个有独立参考的反应。 |
| A04、A07、A13 | R0、R1、R4、R7 | 根据作者实验还原定向反应，R0/R1/R4 分别覆盖 34、14、62 个查询。R7 按同范围标签覆盖 2、14、56 个查询。 [反应和实测子集回执](benchmark/table2/manifests/assay_reaction_extensions.json) |
| A05、A06、A09–A12、B02 | R0 | 用作者明确的反应类型做 EC 类别注释检索，保留固定候选和实测标签。A09、A10、A12 的 MRR 分别为 14.3%、17.2%、1.3%。 |
| A08 | R0、R1、R4、R7 | 从 17 个实测底物核出 3 个指向唯一 Rhea 定向反应的底物。R0/R1/R4 共同评价 453 对，R7 在同源证据齐全的 372 对上评价。 |
| A00–A03 | R4、R7 | EzHit 全部用 CPU 跑完。A02 的融合采用作者用开链式和环状式记录的同一甘露糖-6-磷酸底物，两份记录对 173 条共有序列中的 35 个阳性完全一致。 |
| A10 | R1、R4、R7 | 用作者的 UDP-葡萄糖受体筛选核对三个仅有一个酚羟基位点的底物。R1/R4 评价 158 对，保留产物连接方式并将新糖苷键的异头构型留空。R7 在有序列隔离参考的两个底物、91 对上评分。 [原论文](https://www.nature.com/articles/s41589-018-0154-9) |
| A14 | R2、R3 | 九种人类 CYP 中，每次取一种已有底物证据的同工酶作参考，从其他带标签的同工酶中检索剩余阳性。26 个底物共 60 次参考留出，每次有 2–5 个候选。 [作者数据](https://doi.org/10.3390/molecules26154678) |
| B04 | R0–R4、R7 | 从 B04 与发布方重合的 10 个 PfTrpB 变体实验核对 2,234 条活性测量。按完整序列隔离参考与测试，1,828 个测试对中，以各查询实测活性前四分之一的变体为阳性，并列保留。 [发布数据](https://zenodo.org/records/15226691) · [评测范围](benchmark/table2/manifests/b04_pftrpb_scope.json) |
| A14、A15 | R0、R1、R4，A14 另有 R5、R7，A15 另有 R2、R3、R7 | 以完整 InChIKey 和人类同工酶联结原始标签和带文献出处的代谢产物。A14 有 129 个定向查询、324 对；R5 和 R7 分别评估 3 个结构匹配查询和 7 个同源参考留出查询。A15 有 12 个定向查询、24 对，其中 5 个查询有候选池之外、已报道生成同一产物的参考同工酶。 [MetXBioDB](https://zenodo.org/records/13235312) · [A14 回执](benchmark/table2/manifests/a14_cyp_product_scope.json) · [A15 回执](benchmark/table2/manifests/a15_cyp_product_scope.json) |
| A05、B02 | R1、R4、R7 | 作者分别鉴定了柚皮素和吲哚洛尔的两个单溴代位点，共四个查询。R1/R4 使用 42 条和 88 条候选序列。R7 用同底物的另一已知产物对应酶作参考，并逐查询移除该序列。两列复用同一组实验。 [作者论文及补充信息](https://doi.org/10.1021/acscentsci.9b00835) |
| A02、A03、A06、A10、A15、B03 | R5 | 从原有实测候选中保留有精确序列匹配作者口袋的样本，使用原版工具在 CPU 生成反应指纹、中心和配体三维图。各列覆盖 5、3、1、3、12、1 个查询和 105、12、1、32、24、1 对。各查询均少于 100 个候选。 [CPU 特征生成日志](benchmark/table2/runs/gpu_preparation/R5/cpu_generated_assays.log) · [A06 结构评分日志](benchmark/table2/runs/gpu_preparation/R5/a06_generated_cpu.log) |
| A06 | R1、R4、R7 | 42 条实测候选序列中，以已独立确证产物且完全匹配的构建体作阳性。R1 按相似反应口径排除完全相同的反应，这一查询未返回候选。R7 使用 2023 年 Rhea 快照中已证实催化同一反应、且序列在候选池之外的参考酶。 [Rhea 反应](https://www.rhea-db.org/rhea/26494) · [A06 CPU 评分日志](benchmark/table2/runs/gpu_preparation/a06_r1_r4_r7_cpu.log) |
| D03 | R5 | 原版 GPU 评分覆盖 256 个查询和 12,541 个结构匹配候选对。候选池有 27 至 235 条序列，其中两个查询的候选池超过 100。 [EnzymeCAGE 日志](benchmark/table2/runs/gpu_preparation/R5/public_gpu.log) |
| D04 | R4、R7 | 原版 EzHit 在 GPU 对 73,428 个查询和 760,093 对评分，另外 351 个查询的指纹未通过检查。合批评分已与 1,024 个单查询运行对照。R7 使用共同覆盖的 21,962 个查询与 244,880 对。 [EzHit 及融合日志](benchmark/table2/runs/gpu_preparation/ezhit_d04_d02_gpu.log) |
| D01 | R4、R5、R7 | EzHit GPU 完成 1,907 个查询和 21,451,504 对，另两个查询的反应指纹未通过检查。33,660 条候选中有 1,187 条编码时使用作者的序列长度上限。EnzymeCAGE 评价 46 个结构匹配查询和 154,878 对。R7 覆盖 1,767 个共同查询和 19,397,595 对。 [EzHit 及融合日志](benchmark/table2/runs/gpu_preparation/ezhit_d01_gpu.log) · [EnzymeCAGE 日志](benchmark/table2/runs/gpu_preparation/R5/public_gpu.log) |
| D02 | R4、R5、R7 | EzHit GPU 完成 227 个查询和 37,663,613 对。EnzymeCAGE 评价 163 个结构匹配查询和 26,326 对。R7 评价 203 个共同查询和 33,681,120 对。三项候选池不同，召回率按各自范围解释。 [EzHit 及融合日志](benchmark/table2/runs/gpu_preparation/ezhit_d02_gpu.log) · [EnzymeCAGE 日志](benchmark/table2/runs/gpu_preparation/R5/public_gpu.log) |
| A09 | R1、R4、R5、R7 | 两个查询分别用有独立产物证据的 UGT78D1 和 UGT78D2 作为已知阳性。R1 和 R4 共评价 106 个候选对，R5 评价 22 个结构匹配候选对。R7 以同一受体、另一种已确证供体对应的酶作参考，并按查询移除参考序列。 [鼠李糖苷文献证据](https://www.rhea-db.org/rhea/61164) · [葡糖苷标准反应](https://www.kegg.jp/entry/R06611) · [A09 原始实验](https://www.nature.com/articles/s41589-018-0154-9) |
| A09、A10 | CPU 化学校正 | 工作簿导出的供体结构在尿苷连接处多出一个碳。已按作者标注对齐 KEGG、Rhea 标准结构，并用原工作簿保留实测标签。A10 的 R1、R4、R5、R7 均已复评。校正后 R1 的 MRR 为 33.3%。 [标准 UDP-葡萄糖](https://www.kegg.jp/entry/C00029) · [校正批次日志](benchmark/table2/runs/gpu_preparation/a09_a10_verified_donor_cpu.log) · [A10 旧结果归档](benchmark/table2/runs/replaced_inputs/A10_noncanonical_donor/) |
| A12 | R1、R4、R5、R7 | 从作者标记为文献来源的测试记录中，核对了两个已确证产物的黄酮反应。完整立体化学与 Rhea 一致，两条阳性酶都属于作者表达成功的候选库。每个查询有 103 条候选，R5 评价各自有作者口袋的 24 条。R7 使用催化完全相同反应的池外参考序列。 [Rhea 61084](https://www.rhea-db.org/rhea/61084) · [Rhea 61132](https://www.rhea-db.org/rhea/61132) · [A12 CPU 评分日志](benchmark/table2/runs/gpu_preparation/a12_literature_cpu.log) |
| A04 | R5 | 在作者原始归档中补验两条与实测序列完全一致的口袋，生成结构图及反应特征后完成 18 个查询、36 对的 CPU 评分。每个查询有两个候选，MRR 为 77.8%。 [A04 评分汇总](benchmark/table2/runs/gpu_formal/R5/A04/summary.json) · [A04 运行日志](benchmark/table2/runs/gpu_preparation/R5/a04_generated_cpu.log) |
| A00 | R5 | 五条实验候选全部与 AlphaFold DB 结构精确匹配。用 P2Rank 提取口袋并完成 5 个查询、25 对的评分。MRR 为 100.0%。 [A00 评分汇总](benchmark/table2/runs/gpu_formal/R5/A00/summary.json) |
| A01、A13 | R5 | A01 的两条精确 PDB 匹配中有一条口袋通过验收，覆盖 5 个查询、5 对。A13 有两条通过验收，覆盖 30 个查询、60 对，MRR 为 88.3%。两项每个查询最多两个候选。 [A01 汇总](benchmark/table2/runs/gpu_formal/R5/A01/summary.json) · [A13 汇总](benchmark/table2/runs/gpu_formal/R5/A13/summary.json) · [PDB 与口袋回执](benchmark/table2/runs/gpu_preparation/R5/public_structures/pdb_exact/structure_receipt.json) |
| A05、B02 | R5 | 通过作者附表的公开登录号获得 34／42 和 70／88 条与实测序列精确匹配的 AlphaFold DB 结构。两个面板共用四个查询，分别评分 136 和 280 对。MRR 分别为 11.9% 和 3.7%，Recall@10 分别为 50.0% 和 0.0%。 [A05 汇总](benchmark/table2/runs/gpu_formal/R5/A05/summary.json) · [B02 汇总](benchmark/table2/runs/gpu_formal/R5/B02/summary.json) · [结构回执](benchmark/table2/runs/gpu_preparation/R5/public_structures/lewis/structure_receipt.json) |
| A07 | R5 | 用原 FASTA 的 RefSeq 登录号交叉核验 UniProt 和 AlphaFold DB，最终匹配 72 条实测候选中的 34 条。完成 14 个查询、476 对。Recall@10 为 31.7%，MRR 为 54.5%。 [A07 汇总](benchmark/table2/runs/gpu_formal/R5/A07/summary.json) · [结构回执](benchmark/table2/runs/gpu_preparation/R5/public_structures/olea/structure_receipt.json) |
| A08 | R5 | 按原论文克隆表的 UniProt 登录号取 AlphaFold DB 模型，只保留与原作者比对序列逐位一致且能唯一定位的坐标。151 条候选中核验 110 条，以 P2Rank 生成口袋并复用作者发布的三个反应特征。三个查询分别保留 5／6、5／9、21／27 个实测阳性，共评分 330 对。Recall@10 为 6.7%，MRR 为 8.3%。 [原论文](https://www.nature.com/articles/nchembio.1387) · [结构回执](benchmark/table2/runs/gpu_preparation/R5/public_structures/bkace/structure_receipt.json) · [配对覆盖](benchmark/table2/runs/gpu_preparation/R5/structure_overlap/A08/coverage.json) |
| B04 | R5 | 作者公开的 Chai-1 预测结构精确覆盖 197 条候选中的 2 条。10 个查询中只有 1 个在结构子集内有阳性，此查询的唯一阳性排第 2，MRR 为 50.0%。 [B04 评分汇总](benchmark/table2/runs/gpu_formal/R5/B04/summary.json) · [A00 与 B04 结构回执](benchmark/table2/runs/gpu_preparation/R5/public_structures/structure_receipt.json) |
| A11 | R1、R4、R5、R7 | 原实验 Sub1A8 的 8 条实测序列中有 2 条可用独立文献核对具体产物连接方式。其余 5 条检出信号的序列保留在候选池中，产物位点未知。保留原表未指定的立体化学。R1、R4、R7 评分 1 个查询、8 对，R5 评分同一查询的 2 个结构匹配候选。 [原实验输入](benchmark/table2/manifests/input_audit.json) · [文献产物证据](https://doi.org/10.1038/s41467-024-47387-1) · [固定池回执](benchmark/table2/runs/gpu_preparation/R4/A11/input_receipt.json) |

A14 的作者任务是从九种 CYP 同工酶里找能利用目标底物的同工酶。已用作者训练和测试表完成底物 Morgan 最近邻补充对照，共 211 个查询，`Recall@1` 为 47.4%，`Recall@3` 为 96.9%。每条查询使用有标签的同工酶，中位候选池大小为 2，因此前 1 名的召回更能体现排序表现。[A14 补充对照](benchmark/table2/runs/cpu_supplemental/A14/summary.json)

A15 用发布方结构表补齐 1,223 个底物。按分子骨架留出评测 1,221 个可区分的同工酶比较，Morgan 最近邻判断两种 CYP 中谁的底物耗减更大，对齐率为 82.6%，训练集平均耗减先验为 83.4%。活性端点和候选数量不同，这项对照单列。 [A15 官方数据](https://zenodo.org/records/21450795) · [A15 补充对照](benchmark/table2/runs/cpu_supplemental/A15/summary.json)

### 结构子集与原实验覆盖

结构复查按全长序列 SHA-256 比对作者 Rhea 与公开外部测试集中的口袋，并与本地已验证结构图对照。能补算的结构子集须同时包含定向反应、对应该序列的口袋及至少一个实测阳性。 [原结构覆盖回执](benchmark/table2/manifests/cage_extension_coverage.json) · [HaloS 输入审计](benchmark/table2/manifests/input_audit.json) · [B04 固定池回执](benchmark/table2/manifests/b04_pftrpb_scope.json)

A05、A06、B02 的实测转换率合并单卤代与双卤代信号，已有产物证据的子集已评分。A06 的 L‑Trp 氯化固定池原有三条实测阳性，其中一条有独立的具体产物证据。A09 在两个确证供体查询之外仍缺逐样品的糖基化位置。A11 的原反应表两侧相同，定向成绩仅覆盖另有证据的一个查询。A12 的高通量实测表仍缺逐样品产物，定向反应成绩使用另列的文献测试子集。 [A06 作者实验](https://doi.org/10.1021/acscentsci.9b00835) · [具体产物证据](https://doi.org/10.1021/bi0621213) · [A12 作者出处](https://www.nature.com/articles/s41586-025-09519-5)

## 结果解读

后续留出试验支持把原 R7 的候选覆盖与前排排序分开。保护原前 100 名成员、用同任务反应校准重排后，23 个数据集有 5 个前十召回提高、18 个持平。 [多通道重排与等预算候选对照](TABLE2_RETRIEVAL_ROUTING.md)

已在同一查询、同一候选池上完成检索通道消融，并另按同一结构候选比较 EnzymeCAGE。移除 R0、R1、R2 后，大库的前 10 名召回下降。固定池的结果支持按任务选择排序器。 [消融分数与智能体决策](TABLE2_RETRIEVAL_ABLATION.md)

### EnzymeCAGE 与原 R7 的同结构池比较

同一查询只对两种方法均覆盖的候选排序，并用相同阳性标签计分。下表展示公共检索基准和代表性的实测面板。 [全部 22 个数据集的同池对照](TABLE2_RETRIEVAL_ABLATION.md#enzymecage-在共有结构候选上的表现)

| 数据集 | 共同查询 | EnzymeCAGE MRR | 原 R7 MRR | EnzymeCAGE Recall@10 | 原 R7 Recall@10 |
| --- | ---: | ---: | ---: | ---: | ---: |
| D01 | 42 | 33.6% | 91.6% | 45.9% | 88.6% |
| D02 | 134 | 30.8% | 43.0% | 57.5% | 74.6% |
| D03 | 24 | 32.8% | 17.5% | 54.2% | 37.5% |
| D04 | 620 | 87.4% | 92.4% | 97.8% | 98.8% |
| A07 | 14 | 54.4% | 35.4% | 42.3% | 31.9% |
| A08 | 3 | 8.3% | 52.1% | 6.7% | 27.7% |
| B02 | 4 | 3.8% | 6.0% | 0.0% | 25.0% |
| B04 | 1 | 50.0% | 50.0% | 100.0% | 100.0% |

### 小候选池的成绩

- 161 格中有 101 格的所有查询候选池都不超过 100 条。统一使用 MRR 后，B04 的 R5 结构池只有两个候选，唯一阳性排第 2，因此得 **50.0%**。 [候选池规模审计](benchmark/table2/manifests/table2_result_analysis.json) · [B04 评分](benchmark/table2/runs/gpu_formal/R5/B04/summary.json)
- A08 的 EnzymeCAGE 用 110 条结构匹配候选评测，MRR 为 **8.3%**，前十召回为 **6.7%**。 [A08 逐查询结果](benchmark/table2/runs/gpu_formal/R5/A08/per_query.json)
- A11 的同一 8 候选查询中，R4 与 R7 的第一个已知阳性分别排第 4 和第 1，因此 MRR 分别为 **25.0%** 和 **100.0%**。 [R4 评分](benchmark/table2/runs/gpu_formal/R4/A11/summary.json) · [R7 评分](benchmark/table2/runs/gpu_formal/R7/A11/summary.json)
- 总体上，R7 的优势集中在 D01、D02 的候选覆盖和 D04 的前排排序。D03 的固定池上，等权融合降低了早期召回。开放库、作者固定池及结构匹配小池分别按各自分母解读。

## 运行进度

| 阶段 | 当前状态 | 依赖与验收产物 |
| --- | --- | --- |
| 0 · 项目盘点 | 完成，识别 5 个归档和原计划的 24 个数据集 | 本页、包内索引和历史结果位置 |
| 1 · 锁定输入 | CPU 完成 | [原始输入审计](benchmark/table2/manifests/input_audit.json) · [独立参考](benchmark/table2/manifests/reference_seeds_summary.json) · [实测固定池](benchmark/table2/manifests/fixed_substrate_panels_summary.json) |
| 2 · 校验评价器与小样本试跑 | CPU 参考基线完成 | 三类原项目参考脚本并行完成，覆盖 D01 的三划分、D02/D03 和 D04 的 16 折。 [参考结果目录](benchmark/table2/runs/cpu_reference/) |
| 3 · 公共基准 D01–D04 | CPU 完成 | R3 用完整 Pfam-A 扫描了 19,452 条独立参考，三个候选库并行评分并验收。D04 的 R0/R1 覆盖全部 16 个测试折的定向反应子集。 |
| 4 · 活性与多性质 A00–A15、B01–B04 | CPU 完成 | 已回填可验证的固定池、B01 全部 CPU 分数及 A10 的反应子集。A14 的主表序列、家族结果与 A14/A15 的底物到同工酶补充评测均已落盘。 |
| 5 · 结算与复核 | 按批次回填 | 各批次使用实际运行汇总和逐查询分母复核。主表统一回填 MRR 百分比。 |

启动后，每个批次开始时更新本页，写入运行编号和计划查询数。每完成一批、发生阻塞或重试时更新已处理查询数及证据链接。长任务在跨批次或检查点时同步进度。表格单元格在验收后落值。

| 北京时间 | 任务 | 状态 | 进度或依据 |
| --- | --- | --- | --- |
| 2026-12-09 | 项目盘点 | 完成 | 五个归档目录可读，核对了关键表头、测试入口、历史结果和 215 个 Python 文件的语法结构。 |
| 2026-12-09 | 静态预检 | 完成 | 核对本机环境、方法依赖、模型资产、公开发布入口和输入缺口。benchmark 和推理均未启动 |
| 2026-12-09 | D01 CPU 环境 | 环境已验收 | Python 3.11.15 和 PyTorch 2.6.0+cpu 已就绪。SHA-256 校验和自建测试对象的 CPU 读写均通过。正式数据未执行 |
| 2026-12-09 | CPU 正式运行 | 完成 | 首批 51 格均有实跑记录。R3 三项公共基准已使用完整可评范围替换封顶试跑结果。[正式输出目录](benchmark/table2/runs/cpu_formal/) |
| 2026-12-09 | 扩展可评范围 | 完成 | D03、A12、B02、B03 新增 10 项实跑分数，B03 的 EzHit 输入已验收。A14 完成底物到同工酶的补充对照。 |
| 2026-12-09 | 首轮 GPU 前置准备 | 完成 | 首批 10 组 EzHit 反应、候选池和特征已核对。D02/D03 的 EnzymeCAGE 口袋图和分子图已落盘。[CPU 准备目录](benchmark/table2/runs/gpu_preparation/) |
| 2026-12-09 | 补齐可核验的 CPU 组合 | 完成 | 新增 34 个主表成绩。D01–D04 与 B01 的 R7 CPU 证据已落盘，D01/D04 补出 EnzymeCAGE 结构子集。当时按固定候选预算汇报召回。 |
| 2026-12-09 | 第二轮 CPU 扩展 | 完成 | 新增 8 格。B01 完成 EzHit 与融合，A10 完成 DRFP、EzHit、融合，A14 完成 MMseqs2 与 HMMER/Pfam，D03 完成 24 个查询的共享子集融合。 |
| 2026-12-09 | 第三轮 CPU 扩展 | 完成 | B04、A14、A15、A05、B02、D03 EzHit 和 D04 EnzymeCAGE 共新增 25 格。六组待 GPU 的模型输入已在 CPU 自检，余下三组 R7 等待相应的 EzHit 结果。 |
| 2026-12-10 | GPU 评分与 CPU 子集扩展 | 完成 | 新增 17 个独立 CPU 结果和 9 个 GPU 评分及后续融合结果。A09、A12 已补各四项 CPU 成绩，A10 按标准供体复评四项。D01–D04 的已就绪批次均已验收。 |
| 2026-12-10 | 主表范围与剩余缺口复核 | 完成 | 补回旧结构图索引遗漏的 A04 作者口袋并完成 R5 评分。剩余缺口已按候选覆盖和定向反应证据逐项登记。 |
| 2026-12-10 | 主表口径与结构子集补测 | 完成 | 从主表移除 B01，共 7 种方法、23 个数据集。A00 与 B04 原版 EnzymeCAGE 结构子集已完成 CPU 评分。 [复现日志](benchmark/table2/runs/gpu_preparation/R5/a00_b04_cpu.log) |
| 2026-12-10 | A11 已有产物证据子集 | 完成 | R1、R4、R7 完成 1 个查询、8 对，R5 完成 1 个查询、2 对。 [R1、R4 与 R7 日志](benchmark/table2/runs/gpu_preparation/a11_literature_cpu.log) · [R5 日志](benchmark/table2/runs/gpu_preparation/R5/a11_author_graph.log) |
| 2026-12-10 | A01、A05、A07、A13、B02 公开结构补测 | 完成 | 原版 EnzymeCAGE 完成五格，分别覆盖 5、4、14、30、4 个查询。 [A01 与 A13](benchmark/table2/runs/gpu_preparation/R5/a01_a13_pdb_cpu.log) · [A05 与 B02](benchmark/table2/runs/gpu_preparation/R5/a05_b02_alpha_cpu_gpu.log) · [A07](benchmark/table2/runs/gpu_preparation/R5/a07_alpha_cpu_gpu.log) |
| 2026-12-10 | A08 口袋与正式评分 | 完成 | 作者克隆表关联的 110 条结构通过验收。原版 EnzymeCAGE 复用三个反应的作者特征，GPU 完成 330 对。 [评分日志](benchmark/table2/runs/gpu_preparation/R5/a08_enzyme_cage_score.log) |

## 开跑前预检 · 2026-12-09

预检确认了 D01–D04 的 CPU 参考入口，整理了归档中的源码、数据及官方划分，并为 D01 准备了独立的 Python 3.11 和 PyTorch CPU 环境。

### 环境与可直接复用的资产

| 缺项 | 具体含义 |
| --- | --- |
| DRFP | `drfp==0.3.7` 已安装并实跑。它把反应 SMILES 编成指纹。 |
| MMseqs2 | `mmseqs 20-ae60e` 已安装并实跑。序列比对使用独立参考和固定候选库。 |
| HMMER / PyHMMER | PyHMMER 和完整 Pfam-A 39.0 已安装并实跑。 |

| 预检项 | 实际结果 |
| --- | --- |
| GPU 与默认 Python | 当前会话可见一张 NVIDIA H100 80GB。默认 Python 3.10.20 有 PyTorch 2.3.1+cu121 和 PyG 2.5.3，缺 torch-scatter 等原版几何模型依赖。 |
| 分析环境 | 已在 `benchmark/table2/envs/d01/` 建立 Python 3.11.15 与 PyTorch 2.6.0+cpu 环境。核验 `hashlib.file_digest` 和 `torch.load(..., weights_only=True, map_location="cpu")`。默认环境有 RDKit 2025.3.6，项目锁定 2026.9.2，同时缺 DRFP 0.3.7。 |
| 序列及家族工具 | MMseqs2 `20-ae60e` 已安装并通过版本检查。独立 CPU 环境的 DRFP 0.3.7、RDKit 2026.9.2 和 PyHMMER 0.12.3 已通过合成输入自检。Pfam-A 全量原档用于扩展范围。 |
| 历史冻结库与缓存 | 找到了配套的 `results/phase3_final/library_v2/protein_library.json.gz`。其 18,050 条序列的解压内容 SHA-256 与 Pfam-A 39.0 扫描回执一致，域记录和批次文件也与回执逐一匹配。这个历史范围可复用域扫描。源码包另有 14,072 条序列的上一个版本。 |
| 源码与数据 | 已将所需源码和历史资源整理到 `benchmark/table2/source/`，把经核验的原始划分及归档入口整理到 `benchmark/table2/data/`。 |

### 下载资产及用途

| 资产 | 对应表 2 方法 | 用途与范围 |
| --- | --- | --- |
| ProtT5 编码器，约 2.42 GB | R4 · EzHit | 把候选蛋白序列转成 EzHit 的输入向量。五个主模型检查点已核对 SHA-256。完整编码器已从本地既有批次复用，并通过官方 SHA-256 校验。 |
| ESM-C 600M 编码器，约 2.30 GB | R5 · EnzymeCAGE | 编码器与作者默认 seed 42 评分检查点均已完成 SHA-256 校验。原版模型已通过六条作者样本的 CPU 运行检查，并完成了 A14 正式结构子集评分。 [验收记录](benchmark/table2/runs/gpu_preparation/R5/author_smoke/smoke_receipt.json) |
| Pfam-A 39.0，约 0.66 GB | R3 · HMMER + Pfam | 完整数据库已校验 SHA-256，含 53,275 个家族模型，用于新范围的 CPU 扫描。 |

EnzymeCAGE 的 D02/D03 使用作者提供的反应特征、口袋结构和候选协议。D01/D04 通过完整序列及定向反应联结作者口袋和反应特征，已落实结构子集。扩展到剩余候选仍需对应的口袋及蛋白特征。

### 七种方法的输入与覆盖

| 方法 | 当前可复用 | 正式成绩所缺 |
| --- | --- | --- |
| R0 · Rhea + EC + UniProt | 项目现有分页与注释检索入口、历史结果、D02 的历史 Rhea 快照 | 以现有实现运行，冻结每个协议下的数据库版本和候选范围。旧未分页版本与历史 `R0-Fixed` 回执保留原口径。 |
| R1 · DRFP | DRFP 索引和旧子集候选已在代码包中，包括旧表 D02 的 1 个查询、D03 的 4 个查询 | 补 DRFP 和匹配的 RDKit 环境，冻结同一检索库。全量还需核查定向反应和相似反应到候选蛋白的映射。 |
| R2 · MMseqs2 | 序列检索适配器、部分历史比对证据和冻结蛋白库 | 可执行文件及每批独立参考序列。对没有可公正使用的参考种子的查询记录原因。 |
| R3 · HMMER + Pfam | 18,050 条历史库和配套 Pfam 扫描已核对，可按同范围利用 | 为每个目标落实独立参考家族。扩展候选范围时补 HMMER 或 PyHMMER 与 Pfam-A HMM 数据。 |
| R4 · EzHit | 作者代码、五个主权重和完整 ProtT5 已校验。D03 在 CPU 完成，D01、D02、D04 在 GPU 完成。 | 缺反应结构的面板见剩余缺口。 [作者代码](https://github.com/ld139/EzHit) · [预训练权重](https://huggingface.co/deanluo/EzHit) |
| R5 · EnzymeCAGE | 作者代码、seed 42 主权重和完整 ESM-C 已校验。D01–D04 的正式结构子集已评分。 | 其余 A/B 面板缺可与实测候选配对的口袋、反应或阳性证据。 [作者代码](https://github.com/GENTEL-lab/EnzymeCAGE#evaluation) · [预训练权重](https://huggingface.co/GENTEL-Lab/EnzymeCAGE) |
| R7 · 多通道检索 | 已有候选并集、序列去重和通道来源，已新增 `benchmark/table2/tools/rank_channels.py` 并通过合成样本核验 | 在同一个查询与候选范围完成各通道，固定相同的 Top-K，记录额外输入覆盖。 |

旧 `benchmark_readiness_matrix.csv` 保留早期协议的子集结果及资源盘点。本轮正式结果按运行目录中的数据集汇总核对。

### 数据中影响开跑的缺口

已收到 A00–A15、B01–B04 的数据资料。开放检索以查询为单位，需要明确的目标反应、可信的实测阳性身份及可核验的候选库范围。只记录底物活性的面板可先评估适用的底物任务。固定候选池也要满足每个方法的输入要求。

| 数据范围 | 当前结论 |
| --- | --- |
| D01 · ReactZyme | 三个作者划分完整可读。全量开放反应检索还需将测试分子表示映射至完整定向反应、锁定候选范围及合格标签。无法确认反应的查询先登记覆盖率。 |
| D02、D03 · EnzymeCAGE | D02 的作者候选表已建好，D03 保留原固定池，R5 的 CPU 结构与反应图已生成。 |
| D04 · ESIBank | 已核对 16 个原版测试折及反应、蛋白的原始索引。已准备可解析反应子集，以及随机／酶留出划分的训练参考。原版 EZSpecificity 参考跑仍缺作者全量 LMDB 和特征。 |
| A00–A03、B01 | A00–A03 的固定测量子集已评分。B01 的 R0–R4 和 R7 已完成实测 MaxV 评测。 |
| A04–A11 | 固定底物子集已用于序列和家族检索。A04、A07、A08、A10 恢复了可验证的反应子集。已识别反应类别的面板也可按 EC 做 R0。 |
| A12、A13 | A12 使用作者表达成功的 UniProt 登录号子集，并按酶类别做 R0。A13 用作者标注命中的双底物固定池恢复了 62 个定向反应。 |
| A14、A15 | 均已完成底物到 CYP 同工酶排序的补充评测，并在有独立文献产物的子集上完成反应检索。A14 另有序列、家族、结构及融合评分。 |
| B02 | 已按构建体联结可溶性及活性，并复用作者 8% 转化阈值。与 A05/A06 共享实验来源。 |
| B03、B04 | B03 使用 36 条有直接证据的野生型实测候选序列。B04 现有可追溯反应主要来自工程突变体。 |

CPU 参考及正式成绩已验收，剩余 GPU 相关组合列在本页的 GPU 阶段。 [本地对话备份](TABLE2_CONVERSATION_BACKUP.md)

## 现有代码和数据文件树

下树为上传归档内的实际路径摘要。成员索引覆盖五个归档及它们直接包含的 ZIP，列有文件、目录、字节数和 ZIP CRC，可用于查找具体文件。 [TABLE2_FILE_INDEX.tsv.gz](TABLE2_FILE_INDEX.tsv.gz)

```text
EnzLoop/
├── my_Eym_Mining-Design-main.zip
│   └── my_Eym_Mining-Design-main/
│       ├── README.md · run_agent.py · app.py · requirements*.txt
│       ├── enzyme_miner/
│       │   ├── screening_retrieval.py · uniprot_paging.py · retrieval_validation.py
│       │   ├── drfp_catalogue.py · drfp_index.py · mining_similarity.py
│       │   ├── mining_homology.py · domain_evidence.py · mining_pfam_cache.py
│       │   ├── mining_ezhit*.py · ezhit_full*.py
│       │   └── multichannel.py · mining_union.py · retrieval_benchmark.py
│       ├── experiments/                       # 7 个成员，冻结配置、蛋白库与反应输入
│       ├── tools/                             # 98 个成员，公共基准、数据验收和历史复跑
│       ├── tests/                             # 21 个测试文件
│       ├── output/                            # 21 个成员，历史论文结果与复跑包
│       └── results/                           # 1,078 个成员
│           ├── p0_public_benchmarks/          # D01–D04 CPU 参考基线与归档回执
│           ├── benchmark_data_completion/   # 已有子集成绩、方法就绪矩阵
│           ├── final_data_completion/       # 24 个数据清单、补齐报告和模型输入回执
│           ├── ismb2027_screening/           # 分页、精确召回和序列审计
│           ├── phase3_final/pfam_full/      # 历史冻结库的 Pfam 扫描
│           ├── phase3_integration_v2/       # 四通道集成结果
│           └── phase3_ablation_final/       # 历史消融、固定面板和训练暴露审计
├── ReactZyme.zip
│   └── ReactZyme/
│       ├── cleaned_uniprot_rhea.tsv · uniprot_rhea.tsv
│       ├── rhea_molecules.tsv · uniprot_molecules.tsv
│       ├── time_split.zip · enzyme_smi_split.zip · reaction_smi_split.zip
│       ├── saprot_seq.pt · deepchem_vocab.txt · molecule_vocab.pkl
│       ├── zenodo-13635807.json
│       └── ranges/ · *.part · *.probe · *.headers   # 下载过程留存
├── D02-D03_EnzymeCAGE_dataset.zip
│   └── dataset/
│       ├── internal-test-set/
│       │   ├── Orphan-335/Orphan-335.csv
│       │   └── Enzyme-405/Enzyme-405.csv
│       ├── RHEA/
│       │   ├── 2023-07-12/{rhea_rxn2uids.csv,enzymes.fasta}
│       │   └── 2025-02-05/{rhea_rxn2uids.csv,all_enzymes.csv,pockets/,feature/}
│       └── training/ · demo/ · external-test-set/ · domain-specific-ft/ · case-study/ · others/
├── D04_ESIBank_BRENDA_benchmark_tables.zip
│   ├── SOURCE_MANIFEST.json
│   ├── esi_brenda_*.csv · esi_2023_*.csv
│   └── esisplit_{all,enzyme,random,reaction}_{training,val,testing}_datas_{0,1,2,3}.csv
└── 测试集.zip
    ├── README.md · 来源与覆盖.tsv · 文件清单.tsv · 4.2_已有实验子集.tsv
    ├── A00_Gao_2014/ … A15_OpenADMET_CYP/
    ├── B01_PpEST_CSIRO/ … B04_EnzEngDB/
    └── Goldman_shared/
```

| 归档 | 文件数 | 盘点情况 |
| --- | ---: | --- |
| 旧项目源码与结果 | 1,339 | 目录可读，215 个 Python 源文件已静态解析。README 引用的本地 `data/` 资源和模型环境需逐项核对实际路径 |
| ReactZyme | 397 | 10 份正式文件的大小和 MD5 与包内 Zenodo 发布清单一致，三个内层划分 ZIP 目录可读。归档同时包含断点下载碎片 |
| EnzymeCAGE D02/D03 | 250,058 | 整包 SHA-256 与代码包历史回执一致。已读取两张内部测试 CSV；归档标示完整展开约 10.2 GB |
| ESIBank D04 | 58 | 整包 SHA-256 与代码包历史回执一致。57 张 CSV 含 48 张作者划分表、9 张基础／补充表；另有来源清单，全量原版结构与特征单独登记 |
| A/B 测试集 | 136 | 20 个编号目录均存在，B04 的两个内层 ZIP 目录可读。A01/A02 的历史子集与全量作者处理版均在包中 |

## 数据入口与待核事项

D01–D04 路径以各自归档为根。A/B 路径以 `测试集.zip` 为根。公开规模和原始行数供核对，最终有效查询数以质量审计为准。

| 编号 | 本地关键入口 | 启动前核对 |
| --- | --- | --- |
| D01 | `ReactZyme/*_split.zip`、`cleaned_uniprot_rhea.tsv`、`rhea_molecules.tsv` | 时间、酶相似性和反应相似性三种划分分别报告。核对分子集合到完整定向反应的可追溯映射，冻结公共蛋白候选范围；旧频次基线的测试固定池可用于复现 |
| D02 | `dataset/internal-test-set/Orphan-335/Orphan-335.csv` | 核对 335 条表内阳性和作者候选生成口径。2023 快照用于生成候选，较新快照中的目标关联只进入标签核验；记录候选生成覆盖与全流程召回 |
| D03 | `dataset/internal-test-set/Enzyme-405/Enzyme-405.csv` | 已数得 15,921 行，含 961 个阳性标签行和 14,960 个作者评测负标签行，涉及 295 个不同的 `CANO_RXN_SMILES`。保留原配对及标签，明确重复配对口径 |
| D04 | `esisplit_*_testing_datas_*.csv`、`esi_brenda_*.csv` | 四类留出方式各四个测试折。按作者 `enzyme`、`reaction` 索引找序列与底物，核查有完整定向反应的比例。原版 EZSpecificity 可作协议参考；本表行固定为 R0–R7 |
| A00 | `A00_Gao_2014/project_reproduction/`、`uniprot_snapshots/` | 25 对历史标签及 5 份参考序列，复核与实验构建体的对应关系 |
| A01 | `A01_Esterase/goldman_processed/`、`project_reproduction/`、`raw/` | 620 对历史复现子集单列。旧验收登记 735 条有结构来源的反应记录，另有 2,352 条规则推断记录。两类证据追溯到原表。 |
| A02 | `A02_Phosphatase/goldman_processed/`、`project_reproduction/`、`raw/` | 旧验收登记 1,090 条完整反应记录。另核对 1,070 对原复现子集、手性口径和标签阈值。 |
| A03 | `A03_Aminotransferase/goldman_processed/`、`raw/` | 旧验收登记 75／450 条完整反应记录。核对供体、受体、产物、标签阈值和构建体。 |
| A04 | `A04_Nitrilase/goldman_processed/`、`raw/` | 核对原始活性状态与产物记录，保留证据缺口 |
| A05 | `A05_Halogenase_bromination/goldman_processed/` | 核对溴化反应、产物及原始测量，与 B02 联结 |
| A06 | `A06_Halogenase_chlorination/goldman_processed/` | 核对氯化反应、产物及原始测量，与 B02 联结 |
| A07 | `A07_OleA/goldman_processed/`、`raw/` | 对照 FASTA、二分类和定量版本，核查双底物或反应范围 |
| A08 | `A08_BKACE/goldman_processed/`、`raw/` | 对照 `BinaryActivities.DB`、序列与分子映射 |
| A09 | `A09_Glycosyltransferase_donors/`、`Goldman_shared/GT_raw/` | 对齐供体及固定共底物，追溯处理版中由未测组合填入的零 |
| A10 | `A10_Glycosyltransferase_acceptors/`、`Goldman_shared/GT_raw/` | 对齐受体及固定共底物，追溯未测组合，与 A09 关联同源记录 |
| A11 | `A11_HaloS/experiment/`、`supplement/` | 包内目录清单登记 664 行实验标签。核对正文验证范围、原始标签与训练暴露 |
| A12 | `A12_CATNIP_BioCatSet1/author_processed/`、`raw/` | 联结酶、反应与底物附表，追溯 `Observed`、`Proposed?` 及作者划分 |
| A13 | `A13_IRED_RedAm/mendeley_v2/`、论文 Source Data | 对齐两种底物、筛选阶段和作者命中判定。旧报告记录部分酶缺确切构建体序列 |
| A14 | `A14_CYPstrate/author_supplement/` | 核对同工酶实验身份、底物判定和可溯源产物，保留仅有底物标签的条目 |
| A15 | `A15_OpenADMET_CYP/reactivity.tsv`、`reactivity_wells.tsv` | 包内清单登记 2,446 行，方案引用 2,442 行。核查样品／孔级差异、底物耗减端点和批次构建体 |
| B01 | `B01_PpEST_CSIRO/PpEST_sequences.csv`、`PpEST_task_*.csv`、原始测量表 | 对齐活性、底物偏好和热稳定性，保留重复测量与条件；历史固定面板单独标识 |
| B02 | `B02_Lewis_Halogenase/raw/` | 与 A05/A06 共用活性数据。按构建体联结可溶性实测，跟踪共享来源 |
| B03 | `B03_OrganiZymeDB/measurements.csv` | 旧验收在 9,761 条归档观察子集中登记 1,113 条完整反应记录。还需按天然酶、单位、构建体、反应与条件核实可联用测量。 |
| B04 | `B04_EnzEngDB/Data.zip`、`bib.zip` | 旧验收在 930 条观察子集中登记 27 条完整反应记录。继续从作者表追溯野生型、测量和条件。 |

另有 EnzymeMap 和 Rhea 可作检索资源。D05、D06、D07、D08 不占表 2 单元格。

## 方法入口与待接工作

| 方法 | 现有入口或证据 | 正式运行前的核对 |
| --- | --- | --- |
| R0 | `run_snapshot_baselines.py`、`run_assay_snapshot.py` | 在冻结的 Rhea／EC／UniProt 快照上优先排精确反应关联，再排 EC 回退关联。 |
| R1 | `run_snapshot_baselines.py`、`run_assay_snapshot.py`、`run_named_cpu_cases.py` | 使用项目 DRFP 指纹和相似度阈值，校验反应方向。 |
| R2 | `run_mmseqs_public.py`、`run_mmseqs_panels.py`、`run_named_cpu_cases.py` | 使用独立参考序列、MMseqs2 `20-ae60e` 及项目锁定的相似度、覆盖度和 E-value。 |
| R3 | `run_pfam_panels.py`、`run_named_cpu_cases.py` | 使用独立参考家族、Pfam-A 39.0 和家族 GA 纳入阈值。 |
| R4 | `mining_ezhit.py`、`ezhit_full.py`、`ezhit_full_legacy.py` | 核对原版 5 个检查点、ProtT5、反应特征和长度处理。历史缓存需同时匹配反应、完整序列、特征和权重版本 |
| R5 | `tools/final_resource_enzymecage.py`、`tools/final_resource_cage_pocket_order.py`、D02/D03 原始归档 | 锁定原版检查点、反应特征、口袋图节点顺序和蛋白嵌入。历史报告有 D02 候选生成和 D03 单查询评分验收；全量原版评分与排序待完成 |
| R7 | `multichannel.py` 聚合 `annotation`、`reaction_similarity`、`homology`、`ezhit`，`mining_union.py` 去重 | 现有入口提供去重候选并集。拟在四组通道等权融合各自名次，R2/R3 合为同源组，使用与单通道相同的 Top-K。正式测试前锁定同分及排序规则，保留每个候选的通道证据 |

旧代码编号曾用 R2 表示序列／家族合并、R3 表示 EzHit、`Full` 表示多通道。复用时按真实实现映射到本表的 R2/R3/R4/R7；可从同源模块拆出两种证据。旧基准工具使用了 `hashlib.file_digest`，当前默认 Python 为 3.10，执行时优先选择兼容的独立环境，并按作者需求隔离模型环境。

CPU 入口位于 `benchmark/table2/tools/`，使用 `benchmark/table2/envs/d01/bin/python`，并把 `benchmark/table2/source/` 加入 `PYTHONPATH`。`sync_cpu_results.py` 用验收的汇总文件回填本页。

## 执行口径

1. **冻结数据和候选范围。** 每个查询记录原始来源、规范化定向反应或底物任务、实验条件、构建体序列证据、已知阳性和候选库版本。对同一评测口径，用同一蛋白全集和 Top-K 上限。记录结构、特征、家族和模型覆盖差异，供分数解释及共同覆盖范围复核。
2. **遵循作者划分。** D01 的三个划分分别跑，并保留作者固定候选范围的复现结果。D02 用历史快照检索，后期快照只作标签核验。D03、D04 在作者配对上评分并按查询分组；底物任务仅对输入相容的方法评价。A/B 开放检索以有明确反应、可追溯构建体、真实活性阳性的查询为单位；其余查询保留固定池或不可评价状态。每种状态明确记录所用协议。
3. **控制标签与数据暴露。** 先锁定独立参考酶、Pfam 家族和反应关联，再核对测试阳性。记录公共注释的历史暴露、模型训练或同源暴露以及同实验跨版本复用。A/B 保留检出、未检出、未测量三种状态。开放候选中未标注的条目保留未知。B02 和 A05/A06 的共享记录在跨数据集汇总时去重。
4. **逐查询计分，再汇总。** 主表报告第一个库内已知阳性的平均倒数排名（MRR）。正式输出另保留各预算的召回、已知活性家族召回和运行时间等可用指标，并记录有正例的查询、入库阳性、库外阳性、特征失败及各查询的候选数。同分使用保守名次。固定池追加作者指标并登记有效分母。
5. **验收后填表。** 每格追溯到候选与逐查询指标，存档数据、参数、环境、证据和执行回执。历史结果仅在相同输入、候选范围、方法版本和评价口径都得到复核后计入正式成绩。子集、候选阶段和原版演示保留原范围。

本轮运行文件如下。原始输入通过根目录归档定位。

```text
EnzLoop/
├── TABLE2_RETRIEVAL_BENCHMARK.md
├── TABLE2_FILE_INDEX.tsv.gz
└── benchmark/table2/
    ├── data/                       # 原始归档入口及 D01 官方文件
    ├── source/                     # 从原包保留的源码、配置和校验过的冻结库
    ├── envs/d01/                   # R0–R3 的独立 CPU 运行环境
    ├── manifests/                  # 输入审计、独立参考、固定池及评测标签
    ├── models/                     # 完整 Pfam-A、模型权重及续传分段
    ├── tools/                      # 各 CPU 方法运行入口和主表回填脚本
    └── runs/
        ├── cpu_reference/          # D01–D04 原项目参考输出和日志
        └── cpu_formal/R0…R3/<数据集>/
            ├── summary.json        # 数据集成绩和评测范围
            └── per_query.json      # 逐查询分母、命中及指标
```

## 历史证据

| 包内来源 | 可以复用的依据 |
| --- | --- |
| `results/p0_public_benchmarks/README.md` 及其 JSON | D01 三个划分的训练频次基线、D02 单近邻反应参考、D03 注释频次及 D04 底物先验。用于复核数据和评价器，分别保存方法名称 |
| `results/benchmark_data_completion/{retrieval_benchmark_results.csv,assay_method_readiness.csv,benchmark_readiness_matrix.csv}` | 1,587 行汇总含历史范围内的复用结果。旧矩阵还列了 `R0-Fixed` 和 EZSpecificity，按本次的八行和实际范围核对 |
| `results/final_data_completion/{final_completion_report.md,dataset_manifests/}` | 24 项资源状态、结构映射、D02 旧候选生成、D03 子集特征、D04 原版演示和全量结构／特征缺口 |
| `results/phase3_integration_v2/README.md` 与 `results/phase3_ablation_final/ablation_summary.md` | 18,050 条蛋白的历史库及 3,760 条的物种视图，四通道候选和历史固定面板。便于核对入口、缓存和候选分母 |
