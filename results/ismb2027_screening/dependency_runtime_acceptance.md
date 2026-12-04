# 主智能体依赖与端到端验收

## 依赖归属

| 依赖或配置 | 实际调用 | 安装方式 |
|---|---|---|
| RDKit | ChEBI、PubChem 和用户补交 SMILES 的结构解析。结果保存规范异构 SMILES、已指定与未指定的立体位点 | 由 requirements-chemistry.txt 声明，由默认启动脚本自动安装 |
| DRFP | 同一运行环境可生成反应指纹，后续检索模块可直接使用 | 默认运行清单包含 DRFP 0.3.7，验收实算了 2,048 位指纹 |
| pysmiles | 离线化学检查的严格 SMILES 解析，用于基准构建和数据准备 | 独立的 requirements-compatibility.txt 固定为 2.1.1 |
| 完整测试环境 | 主智能体和离线兼容性测试共用的组合配置，测试运行器为 Python 自带的 unittest | 独立安装 requirements-test.txt |

`python run_agent.py` 自动创建并核验 `.venv-agent`。网页、API 和命令行都使用这套环境。依赖清单未变化且导入检查通过时复用环境。验收用本地 wheel 缓存完成了一次全新安装，复跑时安装收据时间保持一致。工作区旧 `.venv` 的原入口也补装并验证了 RDKit。

## 真实运行证据

纤维二糖水解 RHEA:30680 限定来源为 *Cellulomonas fimi*。使用已核验的 UniProt、NCBI 快照和现有模型权重，21 个候选全部取得 kcat、Tm 和可溶性预测。

| 入口 | 实际验收 |
|---|---|
| Streamlit 工作台 | 填入 Rhea 编号、来源物种，点击运行。结果页显示 21 个候选，历史写入临时数据库 |
| API /research | 提交同一目标反应并请求性质预测。实际 ASGI 路由返回 200、21 个候选和前 5 条结果 |
| 托管 CLI | 启动脚本复用环境。实际导出 JSON、候选 CSV 和 FASTA、SQLite、分析报告及来源清单 |
| 用户补交 SMILES | 模拟缺少一个 ChEBI 结构。主智能体暂停等待补交，RDKit 解析后恢复真实预测，三项完整预测达到 21 条 |
| 立体异构与 DRFP | 两个对映体的规范结构保持可区分，未指定立体位点单独记录。DRFP 在同一解释器实算 2,048 位向量，其中 7 位非零 |

CLI 验收发现旧 NCBI 收据只有 SHA-256 时，汇总报告会报错。报告现从收据文件名取得对应快照路径，再核对 SHA-256。端到端结果核验了该快照已列为校验通过。原始 SMILES 继续用于 kcat 特征，RDKit 生成的规范结构附在证据中。发布检出省略本地装饰图时，工作台仍可启动。文献 PDF 读取使用启动脚本所选环境中的 pypdf。

[端到端运行收据](dependency_runtime_e2e.json) · [端到端日志](dependency_runtime_e2e.log)

## 安装与复测

默认启动命令如下。端到端复测需要工作区已有的目标反应快照及属性模型。

```powershell
python run_agent.py
python run_agent.py check
.\.venv-agent\Scripts\python.exe -m enzyme_miner.runtime_acceptance
```

独立测试环境安装如下。

```powershell
python -m venv .venv-test
.\.venv-test\Scripts\python.exe -m pip install -r requirements-test.txt
.\.venv-test\Scripts\python.exe -m pip check
.\.venv-test\Scripts\python.exe -m unittest discover -s tests -v
```

默认托管环境通过 135 项，另有 3 项离线数据准备测试按设计跳过。独立完整环境 **138 项通过、0 项跳过、0 项失败**。另以独立环境安装 `requirements-compatibility.txt`，验证了依赖检查及离线数据准备入口加载。

[默认环境日志](dependency_runtime_default_tests.log) · [完整套件日志](dependency_runtime_full_tests.log)
