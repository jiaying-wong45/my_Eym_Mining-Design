# A14 CYPstrate 原版推理复现

本次使用 CYPstrate 0.1.6、Python 3.8.10、scikit-learn 0.23.2 和 RDKit 2022.9.5。原版软件包声明 `nerdd-module>=0.1.9`，本机使用作者历史提交 `b21a99829c38c89360c1f327a8434f50eba481a9` 的 0.1.11。开发环境和主智能体环境独立。 [CYPstrate 发布包](https://pypi.org/project/cypstrate/0.1.6/#files) · [NERDD 历史提交](https://github.com/molinfo-vienna/nerdd-module/tree/b21a99829c38c89360c1f327a8434f50eba481a9)

在项目根目录执行以下命令。已经下载的 Python 运行时、原版 wheel、依赖轮包和作者 XLS 均保存在项目本地。作者资源校验值见 `source_checks/A14_A15_publisher_followup.json`，离线依赖和实际安装版本见 `cypstrate_environment_receipt.json`。

```powershell
& data/tools/cypstrate_env/python.exe -m pip check
& data/tools/cypstrate_env/python.exe -u tools/final_resource_cypstrate.py
& data/tools/cypstrate_env/python.exe -u tools/final_resource_cypstrate.py --audit-substrate-parser
& .venv-agent/Scripts/python.exe -m tools.final_resource_data
& .venv-agent/Scripts/python.exe -m tools.final_resource_inventory
```

作者原试验表包含 12,403 个训练配对和 3,105 个留出配对。实际运行选择其中 36 个临床化合物配对，覆盖 8 个同工酶。对于同一同工酶，所选结构与作者训练表没有精确重叠。两种模式的逐条结果位于 `cypstrate_native_holdout_subset.csv`，结果哈希和运行配置位于 `cypstrate_native_receipt.json`。

原版最佳性能模式的 `No prediction` 保留为弃权。覆盖率以所有所选配对为分母，标签一致率以实际返回分类的配对为分母。完整留出集的正式评价仍未运行。

`a14_author_structure_parser_audit.csv` 记录用原版兼容 RDKit 查证的 549 个源行。项目当前 RDKit 对这些原始结构报告价态错误，通用结构表继续保留缺项原因和源行。
