# EnzyMind P0 验收

## 第一阶段结果

任务 `cellobiose_hydrolysis`，5 条，K=2，四模型共同覆盖 5 条。四模型同池验收通过。

| 模型 | 本次原版实推数/请求数 | 复用数 | 有效评分条数 | 是否参与 V3 | 缺项或原因 |
|---|---:|---:|---:|---|---|
| EzHit | 5/5 | 0 | 5 | 是 | — |
| CatPred | 5/5 | 0 | 5 | 是 | — |
| EnzymeCAGE | 5/5 | 0 | 5 | 是 | — |
| EZSpecificity | 5/5 | 0 | 5 | 是 | — |

- A · 纤维二糖（5 条，K=2）EzHit 5 实推/0 复用，CatPred 5 实推/0 复用，EnzymeCAGE 5 实推/0 复用，EZSpecificity 5 实推/0 复用。历史阳性命中 EzHit/V3/V6 为 1/0/0。
- A · 木二糖（5 条，K=2）EzHit 5 实推/0 复用，CatPred 5 实推/0 复用，EnzymeCAGE 5 实推/0 复用，EZSpecificity 5 实推/0 复用。历史阳性命中 EzHit/V3/V6 为 1/1/1。
- B · A03 丙氨酸（25 条，K=5）EzHit 25 实推/0 复用，CatPred 24 实推/0 复用，EnzymeCAGE 4 实推/0 复用，EZSpecificity 0 实推/0 复用。历史阳性命中 EzHit/V3/V6 为 2/2/2。
  A03 缺项为 CatPred 原版模型不支持该序列 1 条；EnzymeCAGE 缺少结构或蛋白特征 21 条；EZSpecificity 缺少匹配序列与底物的复合物 25 条。
- A · 木二糖重复（5 条，K=2）EzHit 0 实推/5 复用，CatPred 0 实推/5 复用，EnzymeCAGE 0 实推/5 复用，EZSpecificity 0 实推/5 复用。历史阳性命中 EzHit/V3/V6 为 1/1/1。

A03 受控比较固定了权重、序列和 FP32 环境，切换历史中性与当前离子表示。

- `l_alanine_transamination` 的 25 条预测平均绝对差 0.371478，最大差 0.833064，Top-5 重合 1/5。两入口回读同一制品的最大差 0。
- `l_aspartate_transamination` 的 25 条预测平均绝对差 0.556696，最大差 0.981606，Top-5 重合 1/5。两入口回读同一制品的最大差 0。
- `l_valine_transamination` 的 25 条预测平均绝对差 0.488237，最大差 0.986389，Top-5 重合 1/5。两入口回读同一制品的最大差 0。
当前离子形式沿用主工程的有向反应输入。受控结果确认输入表示会改变分数与排名，旧运行的其余历史差异尚无完整对照。

EZSpecificity 换序列核查使用 A03 的中性丙氨酸输入，原版实推 19/25 条。缺少匹配序列与底物的复合物 6 条。该批次单列，未参与离子形式的 B 排名。

## 第二阶段结果

| 请求与方法 | 解析及完成状态 | U | D | T | Top-K 家族分布 | 历史命中和阳性家族 | 下载一致 |
|---|---|---:|---:|---:|---|---|---|
| C1 · V6 | RHEA:30680，确认后完成 | 147 / 2 | 9 / 2 | 5 / 2 | GH1 2、GH3 3、未知 0、待确定 0 | 1 / 1（GH1） | 是 |
| C1 · V3 | RHEA:30680，确认后完成 | 147 / 2 | 9 / 2 | 5 / 2 | GH1 2、GH3 3、未知 0、待确定 0 | 1 / 1（GH1） | 是 |
| C2 · V6 | 补充反应结构，补充输入后完成 | 48 / 0 | 10 / 0 | 5 / 0 | 未知 5、待确定 0 | 不可评 | 是 |

- C1（任务 1）annotation 完成 141 条、reaction_similarity 完成 0 条、homology 完成 5 条、ezhit 完成 2 条。
  公开注释查询记录为 UniProtKB 完成、NCBI 完成。
- C1 V6 参与模型 EzHit、CatPred。历史阳性/已测 U 2/2、D 2/2、T 1/1。F4H7E6 GH1 进入 Top-K、F4H4T8 GH3 已排名但未进入 Top-K。
  EzHit 联合决策实推 9 条，复用 0 条。其中检索回读 0 条。
  该轨迹运行时的缺项为 CatPred 缺少序列特征 7 条；EnzymeCAGE 缺少结构或蛋白特征 7 条、缺少该有向反应的特征 2 条；EZSpecificity 缺少匹配序列与底物的复合物 9 条。
  U 含多个家族、D 含多个家族、T 含多个家族。名单内仅一个家族有历史阳性。
- C1 V3 参与模型 EzHit、CatPred、EZSpecificity。历史阳性/已测 U 2/2、D 2/2、T 1/1。F4H7E6 GH1 进入 Top-K、F4H4T8 GH3 已排名但未进入 Top-K。
  EzHit 联合决策实推 0 条，复用 9 条。其中检索回读 0 条。
  该轨迹运行时的缺项为 CatPred 缺少序列特征 7 条；EnzymeCAGE 缺少结构或蛋白特征 7 条、缺少该有向反应的特征 2 条；EZSpecificity 缺少匹配序列与底物的复合物 7 条。
  U 含多个家族、D 含多个家族、T 含多个家族。名单内仅一个家族有历史阳性。
  保留首轮 V6 的评分记录。同一决策池切换到 V3 后，按新核验的复合物补算 EZSpecificity 2 条。
- C2（任务 2）annotation 不可用 0 条、reaction_similarity 无命中 0 条、homology 不可用 0 条、ezhit 完成 48 条。
  原句解析为木二糖水解，Rhea 未匹配到完整反应。在同一任务中提交 M-CSA 548 对应的反应结构后继续。[M-CSA 548](https://www.ebi.ac.uk/thornton-srv/m-csa/entry/548/)
- C2 V6 参与模型 EzHit。历史阳性/已测 U 0/0、D 0/0、T 0/0。F4H6T9 GH3 未检索到。
  EzHit 联合决策实推 0 条，复用 10 条。其中检索回读 10 条。
  该轨迹运行时的缺项为 CatPred 缺少序列特征 10 条；EnzymeCAGE 缺少结构或蛋白特征 10 条；EZSpecificity 缺少匹配序列与底物的复合物 10 条。
  U 家族证据不足、D 家族证据不足、T 家族证据不足。名单内历史证据不足。

开放检索四模型共同评分未达成。

历史命中仅统计排名冻结后能按有向反应和全长序列匹配的公开实验记录。历史反应未指定的糖异头构型允许匹配同一分子骨架和已指定手性。GH1、GH3 依据候选的催化家族域统计。表 1、表 2 及旧实验产物保持原样。 [Pfam GH1](https://www.ebi.ac.uk/interpro/entry/pfam/PF00232/) [Pfam GH3](https://www.ebi.ac.uk/interpro/entry/pfam/PF00933/)

运行目录 `results/EnzyMind_P0/p0_v2`。测试需使用主工程 Python 环境。运行配置从 `ENZYME_MINER_P0_CONFIG` 或 `results/EnzyMind_P0/resources/runtime.json` 读取，随代码提供 `tools/enzymind_p0_runtime.example.json`。

```powershell
python -m tools.run_enzymind_p0 --suite smoke --output-root results/EnzyMind_P0
```
