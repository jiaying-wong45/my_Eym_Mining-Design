# EnzyMind 表 3 · D v2 离线验收

**部分完成**　基线 258/320 已复现。现为 266/320，可评 266/288，非随机 248/270。新增 8 格，原有 8 格覆盖增加，无原格丢失或覆盖下降。F01 仅为理论期望 0.5。每个查询计算不等标签对的排序正确率，再对查询等权平均。不同覆盖范围的分数不宜直接比较。

- 打开 `EnzyMind_Table3_D.html` 查看每格分母和原因。`delta.csv` 对比未舍入数值。`queries.csv.gz` 与 18 份轨迹支持逐对复算。18 列均值为 F13 0.58309 → 0.56005，只按模型数 0.55551 → 0.51808，RRF 按来源取均值 0.52878 → 0.54148，F18 0.53861 → 0.55208。
- 找回同版归档分数的新增格为 F05 的 A08、A10、B01。A02 合用归档和本轮推理。新增实推格还有 F08 的 A05、A06、A15 及 F02 的 B03。13 个成功的 CCI 批次共 19,270 个有效模型输入，映射至 19,538 行测量。另从归档补回 4,639 行。B03 的 F03 仅一条五种子均分进入融合。原研究[附表 3.S6](https://www.research-collection.ethz.ch/bitstream/handle/20.500.11850/122042/eth-49894-02.pdf?isAllowed=y&sequence=2)支持第 16 组 D 到 L 的方向。所有标签保留原值，原始描述冲突见 `review/B03_join.csv.gz`。
- DEKP 低覆盖项中，A01 780→2407、A08 99→2736、A09 32→484、A10 100→2491、A14 26→463。B04 的 F06 从 240 增至 271，F07 和 F09 均从 230 增至 286。未增加的低覆盖项为A05 F05 38/439、A06 F05 6/95、B04 F08 109/5754。B04 有 287/5745 个入评位置至少两个模型有效（5.00%）。实验 exp_LLM20 的 9 个位置仍缺单一底物和明确反应。
- 22 个模型格尚未计分。缺反应位点、产物或方向的各列需原测量映射。F05 的 A14、A15 需原 AutoGrid、AutoDock-GPU 和 Meeko 环境重建失败复合物。B03 与 B04 未满足同组比较要求。逐格见 `issues.csv`，逐个输入见 `review/queue.csv.gz`。A12 缺实验对照。B02 原终点为可溶性，同研究的 52 条可连接序列仅供独立复核，见 `review/endpoints.json`。

## 复算与续跑

使用 Python 3.12，在解压目录运行。第二条命令接收 484f6dff 的原始 A/B 工程压缩包、工程目录或 benchmark1 目录，目标目录必须是新路径。原始参数和折划分不变。主复算无需模型权重。

```powershell
python -m pip install -r code/requirements.txt
python code/replay.py "EnzyMind-main(3).zip" replay_output
python code/check.py .
python code/verify_html.py .
python code/resume.py F05 A14 pending_A14
```

最后一条导出未补测量键，可替换行列。原生评分文件在 `native/`，样本映射在 `evidence/`。另有同版合格输出时，用新目录运行 `python code/resume.py F05 A14 next_A14 --snapshot "EnzyMind-main(3).zip" --verified-evidence verified.csv.gz`。必须先核对完整序列、底物、版本和原始单位。新增证据沿用 evidence 的列并保留原始输出摘要。此命令只生成复核副本。
