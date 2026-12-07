# 24 组测试数据补齐及检索实验

本轮处理 151,736 条 A/B 原始观察记录，另保留 D01–D04 的作者数据及原始划分。基于可复查证据，新执行了 26 个反应／划分单元的 DRFP 检索，另完成 8 个冻结范围内的精确注释检索。九种方法覆盖的 216 个组合中，28 个已有部分结果，21 个待运行，149 个受阻，18 个与原评价协议不适用。

| 按观察记录计数 | 补齐前 | 补齐后 |
| --- | ---: | ---: |
| 实验蛋白序列 | 132,150 | 132,150 |
| 可解析底物结构 | 53,731 | 116,885 |
| 可解析产物结构 | 6,522 | 23,171 |
| 有来源的完整反应 | 2,688 | 18,407 |

补齐前的完整反应列记录既有反应字符串数，补齐后要求两侧可解析、反应物与产物变化、元素和电荷守恒。原样记录仍可在标准化实验表中回查。来源未确认的产物和构建体留空。A13 双底物通过作者编号分别匹配。A15 只从同批次化合物表导入结构，保留浓度耗减端点。B02 对应 A05/A06 的共同原始实验，未重复计数。

B04 的原始反应记录保留。其中 892 条元素或电荷不守恒，17 条反应前后相同，21 条结构无法解析。

## 实际运行和证据

- 纤维二糖维持 *Cellulomonas fimi* 的 3,760 条序列视图。A01 主实验候选范围为 18,050 条。历史乙酸乙酯的 8 个精确阳性在这套冻结库外，历史召回为不可评价。A01 本轮逐底物另外使用原始完整 S3 面板。
- D02/D03 使用作者 Rhea 时间快照或官方固定配对，分别运行 1 和 4 个反应。其 DRFP 分数与 EnzymeCAGE 原版模型成绩分开。D01 核对了三个作者划分，检索范围内未确认可连到完整方向结构的测试配对。
- 严格敏感性分析剔除完全相同的反应或同篇试验来源，学术历史和未核实的来源分别标记。全库指标只在已知阳性存在于范围内时计算。没有实测活动的蛋白未用来构造阴性。
- 既有 EzHit 的训练暴露、序列同源和反应重叠输入见 `../phase3_ablation_final/testset_audit/` 与各固定面板的原有回执。本轮新增的是既有实验的结构与反应映射，未增加训练样本。尚需对补齐后新增可用任务做独立模型暴露审计。

## EZSpecificity

57 张原始数据及划分表保留。资源表逐条保存官方大小、校验状态、下载链接和剩余依赖。本轮 EZSpecificity 推理未执行，D04 原版成绩为空。远端 CCI SSH 超时，本机 WSL 没有安装 Linux 发行版。

## 序列补齐核验

CATNIP 的主表提供来源和部分数据库编号。CYPstrate 与 OpenADMET 主要提供同工酶信息。这些信息尚不能确认实际实验序列。IRED 作者 v2 序列目录目前提供 CSV 和 README，已核验的实验记录中仍有 10 个编号无法精确匹配。B03/B04 原始序列、突变和构建体字段随记录保留。

## 复现

需要本地测试集原始压缩包、前次标签审计、冻结蛋白库和 Rhea 索引。对应 SHA-256 可在 `data_standardization_receipt.json`、`drfp_actual_run.json` 及公开资源清单核对。

```powershell
.venv-agent/Scripts/python.exe -m tools.benchmark_completion_download
.venv-agent/Scripts/python.exe -m tools.benchmark_data_completion
.venv-agent/Scripts/python.exe -m tools.benchmark_completion_retrieval
data/tools/compatibility_env/Scripts/python.exe -m tools.benchmark_completion_public
.venv-agent/Scripts/python.exe -m tools.benchmark_completion_report
node tools/build_benchmark_completion_workbook.mjs results/benchmark_data_completion
```

工作簿步骤使用带 `@oai/artifact-tool` 的 Node 环境。

乙酸乙酯原始完整 S3 面板的 Top-10 范围核对见 `drfp_actual_metrics.csv`。
