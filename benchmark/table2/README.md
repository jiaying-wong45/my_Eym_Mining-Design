# 表 2 · 检索基准与通道消融

更新版延续 `my_Eym_Mining-Design-main` 的目录结构。`app.py`、`run_agent.py`、`enzyme_miner/`、`tools/`、`tests/` 和 `experiments/` 保留原项目的入口与组织方式。表 2 的评分、核验、消融和打包代码位于 `benchmark/table2/`，其中包含 EzHit 与 EnzymeCAGE 的运行脚本及上游模型源码。

## 恢复项目与结果

1. 解压 `my_Eym_Mining-Design-main_updated.zip`，进入生成的 `my_Eym_Mining-Design-main` 目录。
2. 把 `EnzLoop_Table2_R7_Adaptive_Update.zip` 解压到该目录。结果包已带四份原始数据归档、历史项目归档、新下载的数据和模型、全部冻结分数及最新版表 2。
3. 在项目根目录运行下面三条命令。恢复脚本从内嵌原始 ZIP 取回字节一致的共享文件，并建立相对路径。Linux x86-64 上的 Python 3.11 使用包内锁定依赖完成离线安装。重建结构口袋前可给恢复脚本加 `--unpack-tools` 解开 P2Rank 和 Java。

```bash
TABLE2_PYTHON=python3.11 bash benchmark/table2/setup_table2_layout.sh
python3.11 run_agent.py check
bash benchmark/table2/run_table2_ablation.sh --summarize
```

`python3.11 run_agent.py web` 启动界面，`python3.11 run_agent.py api` 启动本地 API。多通道检索默认使用 `adaptive`，可以显式指定其他排序器。

在已有的 Windows 平台上，从项目根目录运行 `python run_agent.py check` 查看当前检索环境，再用 `python run_agent.py web` 启动原网页。选择「自动」或「四通道候选检索」并提交反应后，结果页的「R7 优先验证名单」会显示请求策略、实际采用的排序方法及候选名次。若经核验的通道分数不足，结果会显示回退原因。

在 PowerShell 中可以直接重建恢复包的消融汇总：

```powershell
$env:PYTHONPATH = (Get-Location).Path
& .venv-agent/Scripts/python.exe benchmark/table2/tools/ablate_retrieval_channels.py --summarize
```

两包可以恢复历史输入、版本化模型、Agent 代码与缓存、运行日志和逐查询结果。重放已冻结的评测直接使用包内分数。对新反应重新执行重模型评分，或从头生成 GPU 分数时，需要配置相应的 Torch/CUDA 推理环境和计算设备。归档中的旧绝对路径保留为历史记录。

重新生成 GPU 分数时，按包内两套上游模型说明准备对应环境，用 `TABLE2_EZHIT_PYTHON`、`TABLE2_CAGE_PYTHON` 和 `TABLE2_PYTHON` 指向模型与基准解释器。Agent 为新反应运行 EzHit 时使用 `ENZYME_MINER_EZHIT_PYTHON` 指定该模型环境。已完成的 GPU 分数可以直接从结果包重放。

可用 `python3.11 benchmark/table2/tools/verify_recovery.py .` 逐文件核对恢复后的 SHA-256。全量校验会读取所有大文件。

## 重放检索消融

可使用现有的 `benchmark/table2/envs/d01/`。新环境使用 Python 3.11，安装 `requirements-ablation.txt` 后，通过 `TABLE2_PYTHON` 指向解释器。

```bash
python3.11 -m venv benchmark/table2/envs/d01
benchmark/table2/envs/d01/bin/python -m pip install -r benchmark/table2/requirements-ablation.txt
bash benchmark/table2/run_table2_ablation.sh
```

给脚本传 `D01 D02 D03 D04 A08` 可只重放指定数据集。`--summarize` 从已完成的各数据集结果生成总 TSV 与 JSON。重放读取数据包中原 R7、EzHit 和 EnzymeCAGE 的冻结输入与预测分数，CPU 即可运行。`run_table2_gpu.sh --check` 可在对应的 GPU 环境中校验原模型运行入口。

A08 的复测先运行 `tools/prepare_cage_a08_structure_inputs.py` 关联论文克隆表与已冻结序列，再以 EnzymeCAGE 环境运行 `tools/prepare_cage_public_structures.py --bkace`。数据包保存了最终评分输入、作者发布的反应特征和完整的 GPU 预测。

## 重放 R7 的追加调整

追加结果位于更新后的 `EnzLoop_Table2_R7_Adaptive_Update.zip`。其中的 `refinement/` 目录保存更细的查询特征、不同融合方案的逐查询成绩，以及前十名内部排序的候选特征、训练和留出结果。两类试验均以现有冻结分数为输入。

```bash
export PYTHONPATH=benchmark/table2/source:benchmark/table2/tools
benchmark/table2/envs/d01/bin/python benchmark/table2/tools/refine_r7_selector.py
benchmark/table2/envs/ezhit/bin/python benchmark/table2/tools/refine_r7_selector.py --summarize
benchmark/table2/envs/d01/bin/python benchmark/table2/tools/refine_r7_prefix.py
benchmark/table2/envs/ezhit/bin/python benchmark/table2/tools/refine_r7_prefix.py --summarize
benchmark/table2/envs/d01/bin/python benchmark/table2/tools/refine_r7_prefix.py --consensus
benchmark/table2/envs/ezhit/bin/python benchmark/table2/tools/refine_r7_prefix.py --guarded
benchmark/table2/envs/ezhit/bin/python benchmark/table2/tools/refine_r7_shortlist.py
```

准备阶段使用 Python 3.11 和表 2 的依赖，汇总阶段使用已有 scikit-learn 的环境。整组研究进入同一留出折，训练端排除留出组中出现过的等价反应。同预算补位结果写入 `refinement/shortlist/`。
