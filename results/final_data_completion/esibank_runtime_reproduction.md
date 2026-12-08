# D04 原版模型与早期发布资源复核

在独立的 Windows CPU 环境中使用 Python 3.10.11、PyTorch 2.1.0、PyTorch Lightning 1.9.0、LMDB 1.4.1 和 RDKit 2023.9.2。使用作者发布的模型类和配置，严格加载演示发布包中的 5 个检查点，并比较每个检查点的 76 个张量。 [原版软件与权重发布](https://zenodo.org/records/17981381)

在项目根目录执行以下验证命令。离线安装包及安装记录在 `source_checks/esibank_cpu_wheelhouse`。

```powershell
& data/tools/esibank_native_env/python.exe -m pip check
& data/tools/esibank_native_env/python.exe -u tools/final_resource_esibank_native.py
& data/tools/esibank_native_env/python.exe -u tools/final_resource_esibank_native.py --halos-lmdb-audit
```

D04 的检查点严格加载记录为 `esibank_native_model_receipt.json`。HaloS 反应特征数据库的键核验记录为 `halos_lmdb_key_receipt.json`。HaloS 原始目录的 974 个索引均有对应键，数据库还包含 5 个额外键。两项均为原始资源核验。

首版 ZIP 由发布者 MD5 和成员 CRC 验证，支持中断续传。断点状态保存在 `source_checks/esibank_zenodo_17129896/status.json`。按同一输出目录续接时，执行以下命令。 [首版 Zenodo 记录](https://zenodo.org/records/17129896)

```powershell
& .venv-agent/Scripts/python.exe -m tools.final_resource_esibank_releases --download
& data/tools/esibank_native_env/python.exe -u tools/final_resource_halos_native.py
```

原版 HaloS 权重实际对作者第 0 折留出集的 16 条 L-色氨酸配对执行推理。逐条原始模型输出和作者标签见 `halos_native_l_tryptophan_scores.csv`。运行凭证保留源归档和检查点的 SHA-256。

全量 ESIBank 与 HaloS 分别验收。全量 ESIBank 仍需要对应原版官方划分的结构数据和预计算特征库。

## ESIBank 官方随机划分的四折权重

在项目根目录运行下列命令。从已经校验的作者首版 ZIP 提取 0–3 折的配置和检查点，逐份检查 ZIP CRC、SHA-256 与原版模型加载结果。直接运行作者评测程序时，每折使用主 `best-checkpoint.ckpt`。 [首版权重来源](https://zenodo.org/records/17129896)

```powershell
& data/tools/esibank_native_env/python.exe -c "import sys; sys.path.insert(0, '.'); from tools.final_resource_esibank_folds import main; main()"
```

本地权重存放于 `model_inputs/D04/archived_random_fold_models`。`esibank_archived_random_fold_weights.json` 记录 20 个检查点的源成员、哈希、训练步数和对应的 BRENDA 划分。第 0 折的配置及 5 个检查点与后续演示版一致。本次验收限于已发布的随机划分权重及配置，正式推理仍需要对应的原始特征。

## D04 作者示例的端到端运行

作者 Zenodo `data.zip` 含 684 个复合体，作者示例测试表有 120 行。本次固定使用其中苯甲腈的 4 条原始配对，按作者示例脚本选用 `best-checkpoint.ckpt`。从已校验的 Git 对象取得 `task_labels.py`，并安装独立环境的三个作者固定版本。PyPI 校验值见 `source_checks/D04_author_demo_dependency_receipt.json`。[作者资料包](https://zenodo.org/records/17981381)

```powershell
curl.exe -fsSL -o results/final_data_completion/source_checks/D04_grover_task_labels.blob.json https://api.github.com/repos/antecede/EZSpecificity/git/blobs/44f6cb1fa60e0964dff966d955010979d09735ab
& data/tools/esibank_native_env/python.exe -m pip install --no-index --find-links results/final_data_completion/source_checks/esibank_cpu_wheelhouse descriptastorus==2.6.1 pandas-flavor==0.6.0 xarray==2023.12.0
& data/tools/dependency_test_env/Scripts/python.exe -m tools.final_resource_esibank_demo prepare
& data/tools/dependency_test_env/Scripts/python.exe -m tools.final_resource_esibank_demo audit-overlap
& data/tools/dependency_test_env/Scripts/python.exe -m tools.final_resource_esibank_demo audit-full-config
& data/tools/esmc_311_env/Scripts/python.exe -m tools.final_resource_esibank_demo esm
& data/tools/esibank_native_env/python.exe -u tools/final_resource_esibank_demo.py infer
```

CCI 的 SSH 连接超时，本次在 Windows CPU 上执行。ESM2 沿用先前已校验的 650M 原版权重。接触图输出头与下游无关，本次保留第 33 层逐残基表示。Windows 上的 32 位整数索引转换为 64 位，索引值保持相同。复合体特征使用作者原始对接结构，GROVER 继续使用作者的两个输出分支及其原始写入逻辑。

单条处理时，GROVER 的邻接填充宽度为 3。示例分子在作者的首批 32 个底物内，原批次宽度为 4。保留权重、蛋白特征、结构特征和输入行，只恢复邻接宽度，4 条原始模型分数均与发布分数相差不超过 `5e-5`。最大绝对差从 `0.364328384` 降到 `0.0000401139`。

```powershell
& data/tools/esibank_native_env/python.exe -c "import sys; sys.path.insert(0, '.'); from tools.final_resource_esibank_demo_context import main; main()"
```

`esibank_author_demo_context_scores.csv` 并列保存作者分数、单条方式与原批次方式的复跑分数。`esibank_author_demo_scores.csv` 保留此前单条方式的运行结果。作者测试示例的 120 条配对均出现在 A04，示例输出用于运行检查。完整 ESIBank 测试尚缺原版特征，49 条配置路径和早期归档的匹配情况见 `esibank_config_feature_inventory.csv`。

## 旧版 HaloS 作者划分的特征键核验

使用已经校验的 Zenodo 17129896 ZIP、此前解压的 HaloS LMDB 和 NPY，以及冻结的 D04 目录表。在项目根目录运行下列命令。

```powershell
& data/tools/esibank_native_env/python.exe -c "import sys; sys.path.insert(0, '.'); from tools.final_resource_halos_keys import main; main()"
```

核验比较了缓存文件的 ZIP CRC、LMDB 数字键、NPY 行索引、作者结构索引表与四折划分。旧版的 6,206 条记录按折累计检查 24,824 条，所需复合体特征键全部存在。36 条累计记录缺少配体回退键，旧版配置采用复合体模式，这些记录仍具备必需输入。公开归档中的五份 HaloS 权重配置均指向第 0 折，早先保存的 16 条推理继续沿用。本轮没有新增推理。见 `halos_original_split_key_audit.json`。

旧版 HaloS 的酶和底物编号与 D04 全量表逐位置比对时，383 个酶位置和 974 个底物位置均无完全一致的原始条目。D04 仍需与全量表匹配的作者特征。公开目录复查的连接超时已登记在 `source_checks/D04_public_provider_recheck.json`。
