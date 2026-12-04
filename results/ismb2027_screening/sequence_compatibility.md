# 第二阶段全长度候选与预测验收

## 候选池与模型输入

纤维二糖无物种限制的主智能体复跑使用第一阶段完整的 UniProt 快照和当时的 NCBI 缓存。按精确序列去重后有 49,732 个候选，第一阶段同一快照为 48,016。新候选中有 1,716 条至少触及一项旧长度或片段规则。全池有 7 条短于 35 aa、1,715 条标注为片段，两项有重合。长度为 15–4,882 aa。此处的 NCBI EC 下载覆盖仍沿用第一阶段的未完成标记。

此前的独立真实 API 工程样例 Q8WZ42 验证了 34,350 aa 序列可以完整入池。该样例属于反应筛选面板之外的数据。纤维二糖限定 *Cellulomonas fimi* 的主智能体运行对 21/21 个候选生成了 kcat、Tm 和可溶性预测，候选最长 1,745 aa。

收尾版本删除了 ExtraTrees 推理的 35–3,000 aa 硬门槛、片段排除和非标准残基比例门槛。原版权重、训练数据、特征定义和计分算法保持原样。组成特征对 20 种标准氨基酸按输入全长归一化，二肽特征对原始相邻残基做哈希，单残基输入没有二肽。片段分数只描述提交的片段。序列长度越出实际训练区间、片段和非标准残基分别保存在逐模型风险字段中。

## 全池实际运行

在冻结候选池上实际运行了三个 CPU 模型，`prediction_executed=true`。每个模型有 261 个批次，权重缓存各缺失一次，特征与预测缓存均关闭。各长度组全部完成，全池共有 18 条大于 3,000 aa、7 条短于 35 aa、1,715 条标注片段的序列。209 条序列含至少一种非标准残基。

| 模型 | 成功 | 不可用 | CPU 耗时 | 实际训练长度 | 越出训练长度 |
|---|---:|---:|---:|---:|---:|
| kcat | 49,732 | 0 | 24.02 秒 | 36–2,515 aa | 55 |
| Tm | 49,732 | 0 | 21.71 秒 | 35–2,000 aa | 129 |
| 可溶性 | 49,732 | 0 | 27.76 秒 | 49–810 aa | 12,072 |

训练长度来自逐条核验的冻结训练划分。全池值为模型预测，区间外预测的误差尚无独立标签估计。纤维二糖 kcat 使用冻结的反应物输入，温度和 pH 按缺失编码。

[全量预测 CSV.gz](sequence_global_predictions.csv.gz) · [逐模型运行收据](sequence_global_prediction.json) · [逐批运行日志](sequence_global_prediction.log) · [预测不可用清单](sequence_prediction_unavailable.json)

## 模型适用性清单

运行耗时与显存取决于具体实现、输入及硬件。已经实际运行的本地模型和 EzHit 使用 CPU，因而 GPU 峰值为缺失值。其他模型仅做原版源码审计，未测本机资源峰值或预测误差。

| 模型 | 审计到的输入、预处理与特征 | 长序列与运行状态 | 原版依据 |
|---|---|---|---|
| 智能体本地 kcat、Tm、可溶性 | 全序列长度、组成和二肽哈希，kcat 增加底物和测定条件 | 本地 CPU 全长分批。长度、片段和非标准残基按模型记录风险。非法序列不生成数值 | 项目 `enzyme_miner/models.py` 和冻结权重记录 |
| 项目可选 ESM2 特征 | ESM2-t6-8M 或指定编码器，掩码平均池化 | 历史训练入口为 1,024 token（常规 1,022 残基），发生截断时发出日志；现有三个上线模型使用组成特征 | 项目 `enzyme_miner/models.py` |
| EzHit | ProtT5 XL 编码器，歧义残基部分映射为 X；含 EOS 的掩码均值拼接 DRFP 和反应物 Morgan 指纹 | 原版默认前 1,022 aa，原脚本不逐候选提示。实际复用了原版权重和动态 token 批处理，以 FP32 CPU 和磁盘卸载跑通原版、全长及重叠窗口。窗口保留每个残基位置，对重叠处求均值，末窗提供 EOS；下游仍用原版分类头 | [EzHit 作者代码](https://github.com/ld139/EzHit/blob/fc8f7db48548d4b7ab2874e48db476020dc28516/predict.py) |
| EnzymeCAGE | ESM-C 600M 全蛋白特征、口袋残基特征、GVP 结构图及反应特征 | 审计的推理配置读入预提取特征，未查到适用于所有特征路径的单一序列上限。窗口不能替代空间口袋或位点对齐；未上机 | [作者推理配置](https://github.com/GENTEL-lab/EnzymeCAGE/blob/84997aab938d1c93fee21501ddc5325b5a15402d/config/demo/infer.yaml) · [模型](https://github.com/GENTEL-lab/EnzymeCAGE/blob/84997aab938d1c93fee21501ddc5325b5a15402d/enzymecage/model.py) |
| AlphaEnzyme | ESMC 600M、Protenix Pairformer 和口袋/反应特征，任务配置各异 | ESMC 脚本未见显式序列前缀裁剪；全端到端限制由各特征和任务配置决定，尚未实测。原版环境为 PyTorch 2.5.1/CUDA 12.4；窗口无法单独生成结构特征 | [作者发布库](https://github.com/GENTEL-lab/AlphaEnzyme) |
| EZSpecificity | ESM2-650M 与底物、口袋图；小家族数据流程先过滤 1,000 aa 以上，示例下游配置 `max_enzyme_length=1450` | 两个阈值对应不同阶段。生成脚本有 CUDA 路径，当前未运行端到端；必须逐残基保持口袋索引一致才能验证窗口替换 | [特征脚本](https://github.com/antecede/EZSpecificity/blob/88279eac84ac39e478b31b7b01e1f99f6d0f41bf/Datasets/create_features.py) · [作者示例](https://github.com/antecede/EZSpecificity/blob/88279eac84ac39e478b31b7b01e1f99f6d0f41bf/example.ipynb) |
| DLKcat | 两端加标记的蛋白 3-mer、CNN 和底物图网络 | 作者输入脚本可在 CPU 跑，未发现切片上限或静默截断。CNN 特征与 PLM 窗口无关；长度覆盖及内存尚未本地实测 | [作者输入脚本](https://github.com/SysBioChalmers/DLKcat/blob/7c15d0d4a7ac029f9d75564d9f2a93874aeaaec7/DeeplearningApproach/Code/example/prediction_for_input.py) |
| UniKP | 审计的批量脚本使用 ProtT5 残基均值（除 EOS）、SMILES Transformer 和 ExtraTrees | 超过 1,000 aa 时拼接前 500 和后 500，有隐式中段丢弃。脚本按 GPU 可用性选设备；尚未检验全长/窗口在同一原版权重下的误差 | [作者批量脚本](https://github.com/HanselYu/UniKP/blob/da0bdb242aee00e10b616bc832b0d5dc0f0e5f6d/UniKP_batch.py) |
| DEKP | ProtT5、底物编码及三维结构图 | 作者 ProtT5 提取脚本也采用首尾各 500 aa，未单独逐条标记。窗口替换还需要验证结构特征和序列对应关系；未上机 | [作者特征脚本](https://github.com/wang-yi-zhen/DEKP/blob/d2b8c1372b5c1855fd2de9aaadde19cf8cc7fa8d/DEKP/Encode/extract_prott5_feature.py) |
| CatPred | ESM2-650M 残基特征、自注意力和分子图 | 已审计版本限制 ESM 输入 2,048 token，部分路径有显式警告。作者支持 CPU 及 OOM 后减小 ESM 批量；重建后必须核对残基掩码和注意力头输入，未上机 | [作者 ESM 输入代码](https://github.com/maranasgroup/CatPred/blob/b314a28a84d388755237de90d9f336f951b291b3/catpred/data/esm_utils.py) |
| TmProt | 主推 ESM2-650M LoRA；另有冻结 ESM2 的 MLP 和依赖结构的 ESM3 路径 | 审计的 LoRA 配置为 1,024 token，输入集长度过滤可选，编码限制另行生效。窗口更换涉及原 LoRA 特征及回归头，未上机 | [作者配置](https://github.com/loschmidt/TmProt/blob/5f35209034f9cfc8a30d6a5ca1a91224f1b7e4d8/conf/training/esm_lora.yaml) · [推理入口](https://github.com/loschmidt/TmProt/blob/5f35209034f9cfc8a30d6a5ca1a91224f1b7e4d8/src/scripts/predict_dataset.py) |
| NetSolP | ESM-1b/ESM-1v 等官方 ONNX 集成，用于大肠杆菌可溶表达和可用性 | 作者两条预测路径都取前 1,022 aa；有 CPU/GPU provider 和量化路径。窗口会改变 ONNX 内部输入契约，尚未验证；未上机 | [作者推理脚本](https://github.com/tvinet/NetSolP-1.0/blob/2b46f418d240f09e143e497b100662d90f46f124/PredictionServer/predict.py) · [论文](https://doi.org/10.1093/bioinformatics/btab801) |

## 真实测量与分长度比较

冻结轻量模型的留出集输入及模型 SHA 均与原始产出核对。全序列逐条预测与已有预测文件的最大差异低于 10⁻¹²。下表中的前缀是对同一个轻量模型的人为输入敏感性实验。没有可用实验标签的长度段在机读表中保留空值。

| 性质和长度 | 标签条数／全长评分数 | 全长指标 | 1,022 aa 前缀指标 |
|---|---:|---:|---:|
| kcat，35–500 | 120／120 | MAE 1.255 | 1.255 |
| kcat，501–1,022 | 36／36 | MAE 1.190 | 1.190 |
| kcat，1,023–1,500 | 2／2 | MAE 0.184 | 0.363 |
| kcat，1,501–3,000 | 2／2 | MAE 1.845 | 1.823 |
| Tm，35–500 | 4,038／4,038 | MAE 5.580 °C | 5.580 °C |
| Tm，501–1,022 | 1,804／1,804 | MAE 4.330 °C | 4.330 °C |
| Tm，1,023–1,500 | 398／398 | MAE 3.805 °C | 3.798 °C |
| Tm，1,501–3,000 | 158／158 | MAE 4.139 °C | 4.177 °C |
| 可溶性，35–500 | 1,301／1,301 | AUROC 0.664 | 0.664 |
| 可溶性，501–1,022 | 22／22 | AUROC 0.924 | 0.924 |

kcat 误差单位为 log10(s⁻¹)。可溶性独立测试集的最长序列为 599 aa。Gao 2014、Esterase 2018、Huang 2015 长度均不超过 1,022 aa。结果 JSON 按反应、长度段报告仅 kcat 评分的覆盖率、AUROC、AUPRC 和 Top-K 指标；这些面板无从衡量长序列筛选精度。

## EzHit 滑动窗口收尾验证

三种模式实际执行了同一批 10 条序列和 50 个反应配对。指标仅使用有标签的匹配配对，保留作者权重和分类头。全长和窗口模式单独标记为试验。原版、全长和窗口三批的 CPU 耗时分别为 218.03、329.49 和 321.91 秒，均含权重载入。

| 有活性测量的长序列 | 长度 | 原版前缀分数 | 全长分数 | 窗口分数 | 实际重建形状 | 窗口数／重叠残基数 |
|---|---:|---:|---:|---:|---|---:|
| O60346 | 1,717 | 0.202868 | 0.205606 | 0.253905 | 1,717 × 1,024 | 2／128 |
| Q02401 | 1,928 | 0.137606 | 0.249501 | 0.310041 | 1,928 × 1,024 | 3／256 |
| Q2M2H8 | 2,515 | 0.079373 | 0.059296 | 0.143425 | 2,515 × 1,024 | 3／256 |

运行日志确认三个长样本均覆盖全部残基。窗口宽 1,022 aa，重叠 128 aa，按原残基位置对重叠特征取均值。末窗提供 EOS，作者的均值池化和分类头正常返回有限分数。单元测试额外验证了三窗重叠区域的数值合并。[PEPE 论文](https://doi.org/10.1093/bioinformatics/btag375) · [PEPE 代码](https://github.com/csi-greifflab/pepe-cli)

三种模式在 7 个不超过 1,022 aa 的实测对照上分数一致。Gao 的纤维二糖对照有 2 个阳性、3 个未检出，三个模式的 AUROC 均为 0.333，AUPRC 均为 0.450。已发布训练与验证归档中，10 条样本均无精确序列重合。按可解析记录的精确反应审计，乙酸乙酯和 O60346 对应的反应有重合，从独立子集排除。审计未覆盖不可解析反应及序列同源关系。剩余两个长样本只有阳性测量，无法估计长序列的判别性能或判定窗口的准确性优势。

[作者前缀完整日志](sequence_ezhit_author.log) · [全长完整日志](sequence_ezhit_full_sequence.log) · [窗口完整日志](sequence_ezhit_window_reconstruction.log) · [训练归档核对](sequence_ezhit_pilot_training_audit.json)

本地 HMMER 使用 InterPro 提供的两套有版本 Pfam 模型及其 gathering 阈值，给 Gao 面板的两条阳性与三条未检出序列都找到家族结构域。另一个 1,745 aa 的未测候选在 847–1,180 位有 PF00933 命中。结构域证据用于功能审查。整蛋白性质分数来自整条候选序列的预测。

## 复跑

使用工作区已有的冻结模型和测量文件运行 `python -m enzyme_miner.sequence_validation --global-prediction`，从冻结快照全量重算。传入 `--ezhit-dir data/tools/ezhit --ezhit-python data/tools/compatibility_env/Scripts/python.exe` 可重新执行三种 EzHit 试验。带 RDKit 的环境可用 `--ezhit-training-archive` 复核归档。

默认环境的原始收尾记录为 135 项通过、3 项跳过。补齐独立兼容性环境后，原三项均通过，完整套件达到 **138 项通过、0 项跳过、0 项失败**。[完整分组结果和耗时](sequence_compatibility_validation.json) · [独立兼容性测试报告](sequence_compatibility_test_report.md)
