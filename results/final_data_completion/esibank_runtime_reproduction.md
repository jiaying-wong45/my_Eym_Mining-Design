# D04 原版模型与早期发布资源复核

在独立的 Windows CPU 环境中使用 Python 3.10.11、PyTorch 2.1.0、PyTorch Lightning 1.9.0、LMDB 1.4.1 和 RDKit 2023.9.2。使用作者发布的模型类和配置，严格加载全部 5 个检查点并比较每个检查点的 76 个张量。 [原版软件与权重发布](https://zenodo.org/records/17981381)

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
