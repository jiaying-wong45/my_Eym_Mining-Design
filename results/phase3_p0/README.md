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

## 复跑方式

```powershell
python run_agent.py check
python run_agent.py web
python run_agent.py api
python run_agent.py cli 'CCOC(C)=O.O>>CC(=O)O.CCO' --workflow multichannel --sync
```

项目管理环境会自动处理 RDKit 和 DRFP。MMseqs2、HMMER 及 EzHit 使用项目已有工具和模型环境。部署中存在受信任的 CCI 模型配置时，新反应由 CCI 作业启动器自动运行，结果验证通过后由同一契约复用。本机缺少可用快照且关闭 `sync` 时，对应通道报告缓存缺失。
