# 主智能体四通道验收

网页、`POST /research`、CLI 和 `agent.execute` 使用同一套检索调度。自动工作流在已验证的化学范围内进入四通道检索。显式选择 `multichannel` 可以查看结构不全、方向未定或资源缺失时的逐通道状态。候选按完整序列 SHA-256 去重，并保留通道来源和编号。未使用新的联合评分或排序。

## 已有评分复用

对乙酸乙酯水解实际操作三个入口。网页验收使用 Streamlit AppTest 点击「运行分析」并核对结果表。API 验收提交底物与产物列表至真实 ASGI `/research` 路由。CLI 验收使用完整反应 SMILES。三个入口均解析到 `RHEA:58149`，实际使用 EC `3.1.1.113`。

| 入口 | 精确注释 | DRFP | MMseqs2 / HMMER | EzHit | 去重并集 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 网页 | 638 | 1 | 76 | 2,146 | 2,791 |
| API | 638 | 1 | 76 | 2,146 | 2,791 |
| CLI | 638 | 1 | 76 | 2,146 | 2,791 |

每个入口都校验并复用 14,072 条全长评分及五个检查点，无新增推理。表中的 EzHit 候选数采用现有试运行阈值，评分覆盖率另行报告。精确注释使用数据库查询范围，序列家族与 EzHit 使用共同冻结的多物种库。[网页回执](web_cached.json) · [API 回执](api_cached.json) · [CLI 回执](cli_cached.json)

## 新反应全库推理

由 CLI 输入 D-来苏糖异构化，主智能体自动解析到 `RHEA:14202` 并提交 CCI H100。使用原版 ProtT5 和五个 EzHit 检查点完成冻结库 **14,072 / 14,072** 条全长序列评分，核对了 **70,360** 个检查点输出。归档保存每条序列的完整长度、反应特征版本、原始分数和融合值。失败为 0。[CCI 评分归档](../ezhit_agent_runs/aacfdf54ce279782fee46643065f30fc0599f551db338844adf5ca89a50db3eb) · [完整性校验](new_cci_verified.json)

重新以 `RHEA:14202` 调用主智能体，复用 14,072 条已校验的新反应评分并得到完整四通道结果。回传包在 Windows 首次解包时遇到长路径，随后通过原远端任务恢复归档，GPU 评分只完成一次。[实际运行清单](new_reaction/run_manifest.json) · [候选并集](new_reaction/union.json)

| 目标反应 | 精确注释 | DRFP | MMseqs2 / HMMER | EzHit | 去重并集 |
| --- | ---: | ---: | ---: | ---: | ---: |
| D-来苏糖异构化 | 3,265 | 0 | 2 | 248 | 3,514 |

反向请求 `RHEA:58150` 与缺少产物的 `CCO>>` 已实测。对应模型通道报告方向或结构问题，注释通道独立返回状态。当前回归测试共 **168 项**，全部通过。CCI 启动器的本机实时 URL 经实际 HTTP 请求验证，可连续读取更新后的进度文件。[不可用通道回执](unavailable_examples.json)

## 复跑方式

```powershell
python run_agent.py check
python run_agent.py web
python run_agent.py api
python run_agent.py cli 'CCOC(C)=O.O>>CC(=O)O.CCO' --workflow multichannel --sync
```

项目管理环境会自动处理 RDKit 和 DRFP。MMseqs2、HMMER 及 EzHit 使用项目已有工具和模型环境。部署中存在受信任的 CCI 模型配置时，新反应由 CCI 作业启动器自动运行，结果验证通过后由同一契约复用。本机缺少可用快照且关闭 `sync` 时，对应通道报告缓存缺失。
