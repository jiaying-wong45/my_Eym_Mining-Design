# Huang 2015 糖磷酸开放式回测

五个反应使用同一版 18,050 条冻结蛋白库。实测标签来自原始历史面板，按完整蛋白序列 SHA-256 和确切目标反应加入评价。未测候选保留独立状态，Precision@K 仅在标签覆盖完整时计算。所有结果属于回顾性评价。

- R0 使用冻结库中的方向性 Rhea 和完整 EC 注释。
- R1 在完整方向性 DRFP 索引中检索，去除目标反应本身，保留结构近邻与可追溯的蛋白关联。
- R2 使用已有独立文献参考酶、MMseqs2 和缓存的完整 Pfam-A 扫描。所有固定面板序列都排除在参考种子之外。
- R3 使用原版模型的五个检查点。已发布固定面板的预测仅按完全匹配的模型输入和序列复用。

D-半乳糖-6-磷酸缺少精确的 Rhea 映射和已核验参考酶，R0、R2 的状态为不可评价。R1 仍比较完整的 Reaction SMILES。

[运行与候选索引](retrieval_receipt.json) · [固定评分复用输入](input_receipt.json) · [历史标签来源凭据](frozen_assay_evidence_receipt.json)

[断点续跑核验](recovery_receipt.json) · [评价结果校验](evaluation_receipt.json) · [独立目录复验](offline_replay_validation.json)

保留发布的冻结输入、历史标签、通道候选及两份 EzHit 评分归档后，从项目根目录重建评价表。

```text
python -m tools.phase3_a02_open evaluate
```
