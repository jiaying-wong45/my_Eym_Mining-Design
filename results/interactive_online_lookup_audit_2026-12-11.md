# 智能体默认联网审计

核查范围包括原平台网页、`/research` API、`python -m enzyme_miner` CLI、直接调用 `agent.execute` 和 `run_agent.py mine`。本表核查实际参数及执行分支。普通入口以 `sync=False` 关闭批量资源同步，按需查询则由单独参数控制。

## 12 月 13 日主流程更新

下方表格保留 12 月 11 日的审计基线。网页、API 和 CLI 的 P0 路径随后有以下变化。

- 反应查询按需补查 Rhea 有向编号、EC 以及人工审核方向证据。KEGG 回查采用单次公开查询。对于明确方向且能解析所有参与物的 Rhea 记录，使用准确的 ChEBI 条目补齐 SMILES，并保留原始方向、化学计量和结构来源。
- 旧版分析和单步四通道可按反应补查公开 UniProt/NCBI。指定物种可缩小查询范围；精确方向可用时优先按方向查询。新增序列与冻结库按完整序列做匹配，数据库编号、版本、序列哈希和查询证据随候选输出。公开补查范围与冻结库评测保持独立。
- 单步与多步的交互结构对照均可按需读取已有公开坐标。在未提供示例酶时，参考选择优先使用带目标方向实验文献的酶；审核过的精确反应注释可作为次级参考。缺结构时保留候选和对应缺项。
- 旧版 kcat 输入可按需核对 ChEBI 或 PubChem，三项性质仍使用现有本地模型。网页先输出可计算的性质与排名，再提供可选的底物结构补充。

模型缓存、同源计算索引和论文评测数据沿用其冻结版本。交互入口收到新反应时，EzHit 先核对反应结构与蛋白库是否已有可复用评分。缺分时提交单卡 CCI 推理，验收回传评分后继续筛选。连接超时等传输故障会先通知用户并重试，仍无法连接且未提交远端时才转本机 CPU。SSH 认证被拒会显示原因，允许在恢复权限后用原清单重试。

## 普通入口仍依赖本地数据的查询

| 环节 | 当前行为 | 代码 |
| --- | --- | --- |
| KEGG 反应回查 | 旧版流程的 `recover_reactions` 使用 `sync=False`，只读 KEGG 缓存；从 KEGG 特定反应给出通用 Rhea 选项时，只匹配项目内的已登记证据。 | [调用](../enzyme_miner/agent.py#L979) · [KEGG 回查](../enzyme_miner/kegg.py#L42) |
| Rhea 方向映射和人工审核方向证据 | 有向编号依赖本地方向表；旧版反应选择的人工审核方向证据读取本地 `rhea2uniprot_sprot.tsv`，缺失时记为来源不可用。 | [方向映射](../enzyme_miner/reactions.py#L433) · [方向证据](../enzyme_miner/agent.py#L141) |
| Rhea→EC 额外交叉引用 | 本地 Rhea 交叉引用表缺失时，普通入口无实时补查。按需查回的反应记录若自带 EC，可以使用。 | [Rhea→EC](../enzyme_miner/pipeline.py#L427) |
| 四通道目标反应结构 | 已识别的 Rhea 编号按本地有向 SMILES 索引查结构。索引缺失时没有实时按 Rhea 编号重建结构的回退；可接收用户输入的完整 Reaction SMILES。 | [流程](../enzyme_miner/multichannel.py#L136) · [结构目录](../enzyme_miner/drfp_catalogue.py#L112) |
| 旧版多步或性质分析的候选池 | 默认从本地 UniProt、NCBI 快照和案例资料读取。四通道的按需候选注释分支不会用于此路径。 | [同步条件](../enzyme_miner/agent.py#L1074) · [读取候选](../enzyme_miner/pipeline.py#L619) |
| 旧版流程的蛋白结构查询 | 结构搜索接收 `StructureSearch(sync=False)`。普通结构坐标检索走本地缓存；可用的本地比对、建模按原有配置处理。 | [调用](../enzyme_miner/agent.py#L1098) · [结构查询](../enzyme_miner/structures.py#L298) |
| 旧版性质预测的化学输入 | `sync_model_inputs=False`，ChEBI 和 PubChem 缺本地数据时没有按需补查；单步四通道 kcat 直接使用当前反应 SMILES 提取的底物。 | [旧版调用](../enzyme_miner/agent.py#L1101) · [化学输入](../enzyme_miner/activity.py#L195) · [四通道输入](../enzyme_miner/mining_evaluation.py#L107) |
| 仅贴氨基酸序列的身份与功能注释 | 旧版的序列校验和、UniProt 注释按默认参数只读本地；四通道直接接受提交序列，在冻结库中按序列哈希关联元数据，未接入“仅凭序列联网反查蛋白注释”。结构核验可单独尝试 UniParc 匹配。 | [旧版](../enzyme_miner/agent.py#L464) · [四通道](../enzyme_miner/mining_evaluation.py#L20) · [结构核验](../enzyme_miner/structures.py#L314) |
| 旧版示例酶的 UniRef 家族扩展 | 在需要由示例酶帮助恢复未解析步骤时，UniRef 簇和成员读取本地缓存。示例酶按编号联网核验后，也不会因此启用实时家族扩展。 | [家族查询](../enzyme_miner/agent.py#L437) · [调用条件](../enzyme_miner/agent.py#L631) |
| 四通道同源检索的独立参考酶 | 交互版的新反应从冻结库挑选带实验文献的参考酶。本地缺少合格种子时返回对应状态；预配置反应使用项目内已准备参考酶。 | [参考酶分支](../enzyme_miner/multichannel.py#L1043) |
| 四通道 DRFP 命中的酶关联 | 相似度由本地索引计算；关联蛋白使用本地归档注释和冻结库。只取得结构相似结果时可以有相似反应记录而无蛋白候选。 | [相似反应与候选](../enzyme_miner/multichannel.py#L260) |

## 已有按需联网的路径及其边界

| 环节 | 当前行为 | 代码 |
| --- | --- | --- |
| 反应名称和 Rhea 记录 | 输入反应从本地开始；未确认时可查询化合物及 Rhea。反应文本查询、方向证据和结构索引各有独立的可用范围。 | [反应解析](../enzyme_miner/agent.py#L648) |
| 手填示例酶编号和案例文献参考酶 | 默认先查本地，缺失时按编号公开核验。已命中本地序列的编号可直接使用。API 和 CLI 可以显式关闭编号的联网回退；网页开启。 | [示例酶调用](../enzyme_miner/agent.py#L426) · [案例参考酶](../enzyme_miner/agent.py#L1051) |
| 文献摘要、公开全文和位点 | 网页、API、CLI 已使用 `QUERY_ONLY`，相关文献按篇核验。缺少公开文本仍可继续筛选。 | [网页](../app.py#L1204) · [API](../enzyme_miner/api.py#L64) · [CLI](../enzyme_miner/__main__.py#L56) |
| 四通道精确注释 | 仅当本地缺少精确反应命中才联网查 UniProt 元数据；仍要求编号及序列版本与冻结库匹配。普通四通道入口没有联机扩展到冻结库外的 UniProt/NCBI 蛋白。 | [触发条件](../enzyme_miner/multichannel.py#L659) · [联网范围](../enzyme_miner/online_proteins.py#L117) |
| 四通道结构比较 | 提供示例酶后可按需查已有 PDB/AlphaFold DB 等坐标。有结构参考并可运行比对后，才联网查候选结构；否则候选端只查本地。没有示例酶时，当前分支返回缺参考状态。 | [参考酶条件](../enzyme_miner/mining_evaluation.py#L134) · [候选联网条件](../enzyme_miner/structures.py#L741) |

## 本地计算、评分缓存和可选调用

| 环节 | 当前行为 | 代码 |
| --- | --- | --- |
| DRFP、MMseqs2、HMMER/Pfam 和 InterPro | 在固定版本的反应索引、蛋白库及 Pfam-A 扫描结果上计算；InterPro 注释使用已归档交叉映射。 | [Pfam 与 InterPro](../enzyme_miner/mining_pfam_cache.py#L76) |
| 交互版 EzHit | 复用与反应结构和蛋白库严格匹配的评分。缺分时先尝试 CCI 单卡 GPU。符合回退条件时用本机 CPU 计算。同一任务复用清单和检查点。 | [交互配置](../enzyme_miner/multichannel.py#L73) · [推理分支](../enzyme_miner/multichannel.py#L621) |
| EnzymeCAGE 结构复核 | 读取本地 SQLite，按方向和序列匹配已有的表 2 评分。缺分时跳过对应比较。 | [复核缓存](../enzyme_miner/mining_structure_review.py#L24) |
| 结构预测与三项性质模型 | 单步四通道只使用已有结构，当前入口不提交新的 AF3、SWISS-MODEL 或 ESMFold 任务。kcat、Tm 和可溶性通过本地模型推理。 | [结构预测分支](../enzyme_miner/structures.py#L758) · [性质预测](../enzyme_miner/mining_evaluation.py#L107) |
| DeepSeek 结果摘要 | 旧版代码仅在 `online_summary` 开启时调用，普通入口该值沿用 `sync=False`；四通道在此逻辑之前返回。网页显示的是实际阶段事件。 | [摘要条件](../enzyme_miner/agent.py#L112) · [开关来源](../enzyme_miner/agent.py#L1160) |

直接调用 `agent.execute(...)` 时，反应和候选联网开关默认继承 `sync=False`，与网页提供的显式参数不同；四通道在线文献核验需要显式传入 `sync_literature=QUERY_ONLY`。独立的 `run_agent.py mine` 则分流到 `enzyme_miner.multichannel`，其 `online` 默认值为真。普通 CLI 的 `--sync` 是兼容参数，普通 CLI 仍单独设置各项按需查询开关。
