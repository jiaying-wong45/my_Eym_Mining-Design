# 第二阶段全长度候选与预测验收

## 候选池与模型输入

纤维二糖无物种限制的主智能体复跑使用第一阶段完整的 UniProt 快照和当时的 NCBI 缓存。按精确序列去重后有 49,732 个候选，第一阶段同一快照为 48,016。新候选中有 1,716 条至少触及一项旧长度或片段规则。全池有 7 条短于 35 aa、1,715 条标注为片段，两项有重合。长度为 15–4,882 aa。此处的 NCBI EC 下载覆盖仍沿用第一阶段的未完成标记。

独立真实 API 工程样例 Q8WZ42 的 34,350 aa 序列已完整入池，并标记超出本地预测长度范围。该样例用于检查长度边界，属于反应筛选面板之外的数据。纤维二糖限定 *Cellulomonas fimi* 的实际主智能体运行对 21/21 个候选生成了 kcat、Tm 和可溶性预测，候选最长 1,745 aa。

全池的 1,739 条不满足本地模型输入条件，分别为片段 1,715 条、超出冻结模型长度规则 18 条、超出冻结模型残基规则 6 条。清单为输入适用性检查；这一全池复跑未执行性质模型。模型只尝试其支持的候选，记录逐候选状态及原因。完整性缺少来源注释时标记 `unreported`。

## 模型适用性清单

运行耗时与显存取决于具体实现、输入及硬件。已经实际运行的本地模型和 EzHit 使用 CPU，因而 GPU 峰值为缺失值。其他模型仅做原版源码审计，未测本机资源峰值或预测误差。

| 模型 | 审计到的输入、预处理与特征 | 长序列与运行状态 | 原版依据 |
|---|---|---|---|
| 智能体本地 kcat、Tm、可溶性 | 全序列长度、组成和二肽哈希；kcat 增加底物和测定条件；ExtraTrees | 冻结输入规则 35–3,000 aa，保留原有残基规则。本地 CPU 分批执行；超范围或已知片段保留候选并给出缺失原因。全序列无截断 | 项目 `enzyme_miner/models.py` 和冻结权重记录 |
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

| EzHit 实际推理 | 1,928 aa 实验阳性样本的分数 | 运行时间（整批，含载入） | 结果定位 |
|---|---:|---:|---|
| 作者默认前缀 | 0.137606 | 122.4 秒 | 原版输入 |
| 完整序列 | 0.249501 | 118.1 秒 | 原版权重、扩展输入的试验 |
| 重叠窗口 | 0.310041 | 132.7 秒 | 重建特征的试验 |

三种 EzHit 模式对两个短序列对照给出相同分数。长序列只有一个明确实验阳性，训练暴露未核实，无法计算长序列判别指标。窗口参考 PEPE 的逐残基重建方案；重建后的上下文与一次性全序列编码并不等价。[PEPE 论文](https://doi.org/10.1093/bioinformatics/btag375) · [PEPE 代码](https://github.com/csi-greifflab/pepe-cli)

本地 HMMER 使用 InterPro 提供的两套有版本 Pfam 模型及其 gathering 阈值，给 Gao 面板的两条阳性与三条未检出序列都找到家族结构域。另一个 1,745 aa 的未测候选在 847–1,180 位有 PF00933 命中。结构域证据用于功能审查。整蛋白性质分数来自整条候选序列的预测。

## 复跑

使用工作区已有的冻结模型和测量文件运行 `python -m enzyme_miner.sequence_validation`。传入 `--ezhit-dir data/tools/ezhit --ezhit-python data/tools/compatibility_env/Scripts/python.exe` 可重新执行三种 EzHit 试验。准备有 SHA 记录的 Pfam 模型并让 Python 能导入 PyHMMER 后，可分别用 `--pfam-profile` 指定两个模型。传入 `--live-length-fixture` 会重复真实 UniProt 超长序列检查。

[完整分组结果和耗时](sequence_compatibility_validation.json) · [超出本地模型支持范围的逐候选记录](sequence_prediction_unavailable.json)
