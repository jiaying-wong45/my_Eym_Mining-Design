# EnzyMind 表 3 第二轮 · 方案 D

**266 → 266 格**，新增 0、丢失 0。320 格中，A12、B02 的 32 格保留原状态，另 22 格尚无可比结果。打开 `EnzyMind_Table3_D_Round02.html` 查看覆盖和缺项，默认原版 F18。预览仅切换该行 18 个数值。主 CSV 不含预览。表 1、表 2、线上 V6 和综合榜均未调整。

## 实测结果

- **补分**　B04 从作者存档的完整结构链恢复 10 个 DEKP 输入，CCI 单卡预测成功 10/10。F08 有分位置 113 → 123，分属 9 个受影响实验，各组仅 1 或 2 条可用，未达 5 条。入评仍为 109/5,754、13/101、575 对。B04 至少一模型有分 5,745，多模型 287，两者净增均为 0。七个低覆盖格的入评候选、查询、比较对和得分全部不变，见 `delta.csv`。
- **EZSpecificity**　A14 和 A15 分别核对 463 和 2,442 个输入，恢复复合物、出分、入评、比较对均为 0。查询分别为 0/165 和 0/1,221，无得分。AutoGrid 阶段失败 459 和 2,436，另有配体准备 4 和嵌入失败 6。原日志不全，根因未定。A10 另有同阶段 2,184 条。历史成功批次可复核，缺少原环境，未完成这两列的端到端重跑。
- **原始证据**　16 个反应模型缺口恢复 0 格。原记录缺产物、位点、构型或唯一测量映射，A11 有 89 条两侧相同。B03、B04 另四格无法在原协议同组比较。B03 的 F02 保留四组 0.38968，去掉第 16 组为 0.44021。详见 `issues.csv`。
- **收益集中，待独立验证。** 18 列等权，S1 按数据集留出，F18-v3 为 0.569785，固定基线 F12-T 为 0.565266，标准 RRF 为 0.559585，原 F18 为 0.552078。v3 相对 F12-T 为 10 胜 4 平 4 负，均差 +0.004519，去掉 A15 后 +0.001124，去掉 A14 和 A15 后 −0.001183。按来源块留出时 v3 为 0.569517，去掉该块后均差 −0.001484。列与来源块重采样区间都跨零。A05、A06 仍低于 0.5。v3 仅处理并列，734 对中排对 475、排反 258、仍并列 1，未翻转非并列对。
- `F18_comparison.csv` 中 S0 为冻结输入，S1 加入上述 10 条。按 split 区分两种留出。MEAN 行的 v3_diff 为 v3 减该行方法，change_from_S0 为同方法相对 S0 的变化。原 F18 从 0.552079 变为 0.552078。没有把方法收益归给补分。

## 离线复算

解压后在包根目录用 Python 3.12 运行。输出目录须为新目录。第一条复算命令从冻结输入、增量和逐候选轨迹核验，第二条另重新拟合正式表和四次 F18 实验。均不需要模型权重或 GPU。请保留 Python 断言。

```powershell
python -m pip install -r code/requirements.txt
python code/replay_round02.py replay_01
python code/replay_round02.py replay_02 --refit
```

在原工程根目录运行过的汇总命令及恢复示例。后两条仅用于取得原协议资源后续跑，按实际路径替换 A14 或改为 A15、A10。需要原 V4 的 AutoGrid4、AutoDock-GPU、Meeko 对应构建及 RDKit 2026.03.6，或具备 selected_tasks、complex_manifest、complex_audit、run_config 和 complexes 的同协议报告目录。仅生成任务清单后提交。原始资料核查脚本另依赖作者归档、gemmi、openpyxl 和 xlrd。

```powershell
$R = "results/EnzyMind_Table3_D"
python "$R/round02/code/export_round02.py" "$R/delivery" "$R/round02"
python "$R/round02/code/table3_pack.py" "$R/round02" "$R/round01" A14 "$R/round02/jobs/ez14_01" --report "D:\V4\reports\A14"
if (Test-Path "$R/round02/jobs/ez14_01/cci_job.json") { python tools/cci_job.py "$R/round02/jobs/ez14_01/cci_job.json" }
```
