# 第二阶段独立兼容性测试报告

## 跳过原因与功能归属

原有三项测试都位于 `test_compatibility.CompatibilityDataTests`，共用一个 RDKit 检测条件。默认 `.venv` 已安装 pysmiles 2.1.1，缺少 RDKit。兼容性模块在导入时需要这两个包。[测试文件](../../tests/test_compatibility.py) · [可选依赖清单](../../requirements-compatibility.txt)

| 测试方法 | 验证功能 | 原跳过原因与所需依赖 |
|---|---|---|
| `test_candidates_preserve_a_fixed_roster_and_exclude_known_pairs` | 检查冻结候选名单可重复，已知配对从未标记集合排除 | 缺少 RDKit，`prepare` 的导入链也需要 pysmiles |
| `test_pair_keeps_each_measurement_and_groups_distinct_conditions` | 保留每条实验记录，区分实验条件，并标明重复记录和数据使用状态 | 缺少 RDKit，测量预处理也使用 pysmiles |
| `test_stereoisomers_and_directions_remain_distinct` | 区分立体异构体、未指定的立体位点和反应正反方向 | 缺少 RDKit，`chemistry` 模块也导入 pysmiles |

三项测试对应的是离线兼容性数据准备与基准评估。入口为 `python -m enzyme_miner.compatibility.prepare`，在独立环境中已成功加载。主智能体继续通过自身的反应解析、候选检索和性质预测链执行。默认依赖仍包含主流程已有的 pysmiles。[数据准备入口](../../enzyme_miner/compatibility/prepare.py) · [主智能体入口](../../enzyme_miner/agent.py)

## 运行结果

| 环境与范围 | 执行命令 | 通过 | 跳过 | 失败／错误 | 耗时 |
|---|---|---:|---:|---:|---:|
| 默认 `.venv`，完整套件 | `python -m unittest discover -s tests -v` | 135 | 3 | 0 | 22.808 秒 |
| 独立环境，原三项 | `python -m unittest discover -s tests -p test_compatibility.py -v` | 3 | 0 | 0 | 0.031 秒 |
| 独立环境，完整套件 | `python -m unittest discover -s tests -v` | **138** | **0** | **0** | 23.524 秒 |

两个完整套件发现了相同的 138 项测试，原来通过的 135 项继续通过。测试文件、预期结果、默认依赖和主流程代码均使用原版本。独立环境为工作区 `data/tools/compatibility_test_env`，使用 Python 3.15.0，复用基础解释器已有依赖，并在该环境内安装确切版本 RDKit 2026.9.2 和 pysmiles 2.1.1。[默认环境完整日志](sequence_compatibility_test_default.log) · [原三项日志](sequence_compatibility_test_target.log) · [独立环境完整日志](sequence_compatibility_test_full.log)

## 主智能体验证

在默认环境调用 `agent.execute`，以 RHEA:30680 和 `Cellulomonas fimi` 读取已核验的 UniProt、NCBI 快照。21 个去重候选均获得 kcat、Tm 和可溶性预测。该进程没有安装 RDKit，也没有加载离线兼容性模块。测试使用本地数据库快照与真实模型权重。[运行收据](sequence_compatibility_test_agent.json)

## 本地复跑

在项目根目录运行以下 PowerShell 命令。

```powershell
.\.venv\Scripts\python.exe -m venv --without-pip --system-site-packages data/tools/compatibility_test_env
.\data\tools\compatibility_test_env\Scripts\python.exe -m pip install --only-binary=:all: -r requirements-compatibility.txt
.\data\tools\compatibility_test_env\Scripts\python.exe -m unittest discover -s tests -p test_compatibility.py -v
.\data\tools\compatibility_test_env\Scripts\python.exe -m unittest discover -s tests -v
```
