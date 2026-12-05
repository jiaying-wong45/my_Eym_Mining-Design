# EzHit 多物种蛋白库全长评分

对冻结的 14,072 条蛋白完成了 RHEA:30680 和 RHEA:58149 两项水解反应的 EzHit 评分。
从本机检查点保留 4,559 条已验证记录，其余 9,513 条在单张 NVIDIA H100 80 GB 上完成。失败和待处理记录均为 0。

- [per_protein.tsv](per_protein.tsv) 记录每条蛋白的评分状态。
- [fusion.tsv](fusion.tsv) 含 28,144 条反应与蛋白的融合评分。
- [checkpoints.tsv](checkpoints.tsv) 含 140,720 条单模型评分。
- [scores.sqlite3](scores.sqlite3) 保留可复用的完整评分数据库。
- [status.json](status.json) 和 [resume_validation.json](resume_validation.json) 记录覆盖率、输入与文件校验值。

编码使用固定的 ProtT5 权重、FP32 和完整序列。CUDA 运行使用 PyTorch 2.15.0+cu132 和 Transformers 4.57.6。
蛋白库位于 [phase3_multispecies_protein_library.json.gz](../../experiments/phase3_multispecies_protein_library.json.gz)。
