# P0 公共酶评测数据

原始数据保存在本地项目的 `output/P0-benchmarks/archives`。EnzymeCAGE 的同一份原始 `dataset.zip` 含 D02 与 D03，两项共用本地归档 `D02-D03_EnzymeCAGE_dataset.zip`。D04 的 `D04_ESIBank_BRENDA_benchmark_tables.zip` 是作者公开 CSV 的本地重打包，含 48 张划分表和 9 张数据及映射表。包内清单保留每张表的来源、长度和 SHA-256。GitHub 发布代码、汇总结果与校验信息。

| 数据集 | 来源 | 运行结果 |
| --- | --- | --- |
| D01 ReactZyme | [Zenodo 13635807](https://zenodo.org/records/13635807) | 在作者时间、酶相似性、反应相似性划分的固定测试候选池上跑反应到酶的频次基线。每个划分的实际状态写入结果文件。 |
| D02 Orphan-335 | [EnzymeCAGE 作者发布](https://github.com/GENTEL-lab/EnzymeCAGE#dataset) | 使用作者标注的单个近邻反应在 2023 年快照中查找已记录的酶，以 2025 年快照中的阳性作评价。 |
| D03 Enzyme-405 | [EnzymeCAGE 作者发布](https://github.com/GENTEL-lab/EnzymeCAGE#evaluation) | 在作者发布的 15,921 行候选配对上按旧快照的注释频次排序，同时报告按完整反应和酶编号去重后的评价。 |
| D04 ESIBank | [论文数据入口](https://www.nature.com/articles/s41586-025-09697-2#data-availability) | 在 BRENDA 的随机、留出酶、留出反应和双留出划分分别跑四次作者测试折。用训练折的底物标签比例作为预测。 |

这些是 CPU 参考基线。D02 使用一个作者提供的近邻反应。D03 和 D04 的负标签沿用作者评测构造，指标描述这些标签上的表现。D04 归档覆盖表格评测，分子复合体结构与特征库由原作者另外发布。

[D01 结果](reactzyme_baseline.json) · [D02 与 D03 结果](cage_baseline.json) · [D04 结果](esibank_baseline.json) · [本地归档校验](archive_verification.json)

从项目根目录运行，默认读取本地归档并将指标写到本目录。

```text
python -m tools.p0_public_benchmarks cage
python -m tools.p0_public_benchmarks esibank
```

D01 下载器使用官方记录中公布的大小与 MD5。拿到已核验的划分后，可在有 PyTorch 的 Python 环境重跑。

```text
python -m tools.p0_reactzyme_download
python -m tools.p0_public_benchmarks reactzyme
```
