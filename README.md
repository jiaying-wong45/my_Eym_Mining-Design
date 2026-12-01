# Eym-Mining&Design Agent

智能体根据目标反应检索候选酶，结合序列、结构和文献证据进行筛选，并提供性能预测与突变设计计划入口。酶–反应特异性研究模块提供独立的数据准备和质量校验命令。

## 源码分类

| 模块 | 文件 |
| --- | --- |
| 网页工作台 | `app.py`、`combination_view.py`、`page_scrollbars.py`、`assets/workbench.css` |
| 命令行与 HTTP API | `enzyme_miner/__main__.py`、`enzyme_miner/api.py` |
| 智能体编排与筛选 | `enzyme_miner/agent.py`、`pipeline.py`、`review.py`、`report.py` |
| 反应识别与候选检索 | `reactions.py`、`compound_names.py`、`activity.py`、`discovery.py`、`kegg.py`、`seeds.py`、`sources.py` |
| 文献证据与位点核验 | `literature_review.py`、`residues.py` |
| 三维结构检索与比对 | `structures.py`、`af3.py`、`swiss.py`、`esmfold.py`、`template_model.py` |
| 性能模型及补充材料 | `models.py`、`prediction_materials.py` |
| 酶–反应数据准备 | `enzyme_miner/compatibility/`，负责结构标准化、证据与许可分流、候选池、序列聚类和数据校验 |
| 本地数据与运行校验 | `benchmarks.py`、`recover.py`、`verify.py`、`tests/` |

除已标明路径的文件外，表中 Python 模块均位于 `enzyme_miner/`。包内的小型 JSON 文件提供案例及证据规则。数据库快照、训练数据、预测权重、研究结果、个人配置和历史数据库均由运行环境在本地管理。

## 启动

在仓库根目录使用 Python 3.12 或更新版本运行。

```powershell
python -m pip install -r requirements.txt
python -m streamlit run app.py --server.address 127.0.0.1
```

候选检索可在网页启用联网。性能预测使用本地 `results/models/` 下通过校验的权重与模型卡，结构比对使用本地 US-align。卡片会显示缺少的数据或模型。首页可选图片位于 `assets/scaldo-2vfr.webp`。

```powershell
python -m enzyme_miner --help
python -m uvicorn enzyme_miner.api:app --host 127.0.0.1 --port 8765
```

## 酶–反应数据准备

准备数据的依赖可安装在独立环境中。输入采用项目下载并校验过的 CatPred-DB、Rhea 和 UniProt 本地快照。可通过命令帮助查看缓存和输出目录参数。序列聚类使用本机 MMseqs2。

```powershell
python -m pip install -r requirements-compatibility.txt
python -m enzyme_miner.compatibility.prepare --help
python -m enzyme_miner.compatibility.cluster --help
python -m enzyme_miner.compatibility.verify --help
```
