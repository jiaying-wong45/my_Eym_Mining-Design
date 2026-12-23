# 跨酶家族酶挖掘智能体

项目代码位于方案书同一目录。智能体将反应式或中文研究任务路由到反应识别、候选下载与检索、证据分级、去冗余、级联检查、论文回测和结果导出。CTP 与青霉素 G 可直接按预设案例运行。反应优先通过 Rhea 匹配，未匹配的步骤通过 KEGG 公开学术接口补查。自发反应需有文献依据，不参与酶候选组合。

收到代码 ZIP 和结果 ZIP 后，按 [两包恢复与重放说明](benchmark/table2/README.md) 恢复 Agent、表 2、EnzymeCAGE 结构补测和逐查询结果。多通道检索默认使用 `adaptive`。

## 运行闭环

在本目录运行。联网会使用已配置的系统 HTTPS 代理，或 `data/network.local.json` 的 `https_proxy` 地址。未配置代理时使用 curl 直连。已下载的快照和默认结果随项目存放，离线复跑无需重新下载。

    python -m enzyme_miner
    python -m enzyme_miner "请分析胞苷 → CTP，活性权重 0.7，可溶性权重 0.3，前 10 个" --out results/custom
    python -m enzyme_miner "uridine + ATP -> UMP + ADP" --sync --top 10 --out results/sync_verification
    python -m enzyme_miner "D-glucose + ATP -> D-glucose 6-phosphate + ADP" --sync --out results/open_reaction
    python -m enzyme_miner.verify

通过 --sync 让智能体执行所选反应的 UniProt 下载和 NCBI 交叉核验工具。每步的下载状态和缓存命中记录在 result.json 的 tool_trace。候选保留实际证据等级。performance_score 缺值表示所选指标缺少可比数据。

联网分析可通过 DeepSeek 官方 API 生成结果统计摘要。使用进程环境变量 `DEEPSEEK_API_KEY`，或在本地 `data/deepseek.local.json` 的 `api_key` 字段配置密钥。运行 `python -m enzyme_miner.deepseek` 可检查连通性。模型 ID `deepseek-flash` 对应 V4.1-Flash-1017。摘要使用候选数量、证据等级计数和预测覆盖数，记入 `result.json` 与分析报告。 [DeepSeek 官方文档](https://api-docs.deepseek.com/en/)

在界面填写「示例酶」即可用参考序列扩展数据库检索。支持氨基酸序列、FASTA、已登记简称、可唯一匹配的 UniProt 审核蛋白名称、UniProt 编号和带版本号的 NCBI 蛋白编号。多步反应可乱序填写，也可只填部分示例。程序根据已核验文献和蛋白催化注释对应步骤，并为其余步骤自动检索参考酶。纯序列通过 UniParc 校验和检索，再逐字符核对数据库记录。编号列表用逗号分隔，例如 PuDHT, ScAldO。也可在任务后加「例如ScAldO,PuDHT」，或用命令行的 --seeds 参数。输入 NCBI 核酸编号时，智能体读取 CDS 注释并使用唯一的带版本蛋白编号，首次查询需联网。有多个蛋白时，按提示填写目标蛋白编号。按目标反应或相关酶家族查询到的记录与参考酶进行全局比对。初筛阈值为 35% 一致性和两端各 75% 覆盖，已证实目标反应的文献候选可保留。示例和完全相同的序列退出新增候选列表。同源性是筛选依据，实验依据另见每条候选的证据等级与论文。

首页始终尝试预测 kcat、Tm 和可溶表达，并按所选主要目标加倍对应的组合权重。来源物种和表达宿主可分别选择，选定来源物种时表达宿主默认跟随。三项性能在组内分别归一化，来源证据 A、B、C 分别计 1、⅔、⅓，通过阈值且未共享模板的比对计入 TM-score。每组成员使用相同的评分权重。缺项留空并且没有得分贡献，评分覆盖率显示已计入权重。组合综合分为各成员加权分数的平均值。

结果页将各反应步骤中检索且去冗余的候选组合后，按综合分分页浏览，可按成员编号、来源证据和独立结构比对过滤。单个反应指定两个不同示例酶时，按对应参考酶组做两两比较。网页可展开每个组合成员的性能、文献位点和结构比对证据。两组运行的命令行结果会生成完整排序 `combinations.csv`，每组的候选证据也保存在 `result.json`。网页运行时显示实际分析阶段。

项目内置大肠杆菌可溶表达模型。运行前，网页显示选中的宿主和实际调用的模型。系统依次检查同宿主模型，全部不可用时才提示使用大肠杆菌后备模型。结果和报告记录实际打分的模型及宿主。其他宿主通过 `results/models/solubility_hosts/<模型目录>/` 注册与现有序列特征兼容的二分类模型。模型卡 `metrics.json` 填写 `kind: solubility`、`encoder: composition`、`expression_host` 的物种学名和 `target`，用 `artifact_sha256` 核验 `model.joblib`，可用 `model_name` 标注显示名。成功注册后可用网页的表达宿主下拉框或命令行的 `--expression-host` 选择。

活性模型使用反应物 SMILES、蛋白序列和可获得的温度与 pH。反应物通过 Rhea 匹配到 ChEBI，打开联网选项可下载尚未存档的化学结构，已缓存的记录可离线使用。模型是探索性基线，当前案例缺少独立校准。

输入示例酶后，智能体按蛋白编号、可获得的名称和物种及所选目标查询 Europe PMC，补查 Crossref，并收录 UniProt 条目附带的文献引用。未提供示例时，程序可对有反应证据的候选补查文献。网页显示文献线索、来源及检索状态。当前已核对甘油路线的 ScAldO、PuDHT，以及葡萄糖磷酸化的酵母己糖激酶 Hxk2（P04807）。只有匹配精确参考序列和目标反应的已核验文献位点进入筛选。序列比对提供初始位置，出现差异也继续进入结构复核。用参考酶的实验结构叠合候选的实验或预测结构，核查关键残基及其邻域。必需残基与参考一致的候选优先，结构证据不足及对应残基不同的候选随后。有目标反应直接实验依据的候选可正常参与排序。条件相关的耐热位点用于辅助比较。

结构比对比较单链 Cα。TM-score 采用两种长度归一化结果的较低值，阈值为 0.50，两条蛋白的全长覆盖率均须达到 70%。AlphaFold 预测结构采用 pLDDT 至少为 70 的残基。文献位点的 Cα 及其前后三位中至少两个邻近 Cα 在叠合后须相距小于 5 Å。与参考酶共享已知模板的模型分数列作参考。智能体优先检查 PDB 实验结构，参考酶的交叉引用无可用坐标时再查 PDBe 独立映射，随后查 AlphaFold DB。未填写示例时，可用有实验依据或人工审核反应注释的候选作结构参考。公开下载带 SHA-256 校验。Windows 版 US-align 放在项目的 `data/tools/USalign.exe`，其他系统可把 US-align 放到 PATH。

本地 AlphaFold 3 已配置时，缺少可用结构的序列将批量送入官方 Docker 镜像。把环境变量 `ENZYME_MINER_AF3_MODELS` 和 `ENZYME_MINER_AF3_DATABASES` 设为官方模型参数与数据库目录，模型目录须包含 `af3.bin.zst`。镜像默认名为 `alphafold3`，可用 `ENZYME_MINER_AF3_IMAGE` 指定已有镜像。预测器使用 Linux NVIDIA GPU 环境，模型文件和校验记录保存于 `data/raw/af3`。运行环境未就绪时，报告会列出结构缺口。 [AlphaFold 3 官方部署](https://github.com/google-deepmind/alphafold3/blob/main/docs/installation.md)

AlphaFold 3 仍无法提供可用结构时，智能体查询 SWISS-MODEL 公开仓库，优先使用 QMEANDisCo 至少为 0.50 且序列覆盖合格的同源模型。开启联网且在运行智能体的进程中配置 `ENZYME_MINER_SWISSMODEL_TOKEN` 后，仓库仍未覆盖的候选序列按序列去重提交官方建模，再统一回查任务。缺少参考酶或 US-align 时仍继续补齐三维结构。任务编号和坐标会缓存，网页可点击「续查缺失结构」。 [SWISS-MODEL 官方接口](https://swissmodel.expasy.org/docs/help)

仍缺结构时，程序尝试 ESMFold v1 公开预测和本地 PDBFixer/OpenMM 同源建模。ESMFold 公开接口面向少量单序列预测，本项目最多提交三条且仅提交不超过 400 个残基的序列，坐标按 pLDDT 与序列覆盖率核验。离线建模复用已缓存的合格模板，无需服务令牌。优先采用序列一致性至少 70%、可锚定主链覆盖至少 92% 的近缘模板。主链建模可尝试一致性至少 40%、可锚定覆盖至少 86%、连续缺口最多 16 个残基的模板。输出需覆盖完整目标序列且通过 Cα 连续性校验。主链模型供整体叠合，模板依赖的比对仅作为参考。 [ESMFold 官方接口](https://esmatlas.com/about#api) · [PDBFixer 官方说明](https://github.com/openmm/pdbfixer)

本地运行环境优先使用 `data/tools/template_model_env` 中的 Python，也可通过 `ENZYME_MINER_TEMPLATE_PYTHON` 指定已安装 OpenMM 和 PDBFixer 的解释器。项目中的环境使用 OpenMM 8.4.0 和 PDBFixer 1.12.0。结果页面、JSON 和报告分别列出公共接口不可用、模板质量门槛和模型校验等实际状态。

通用反应查询支持标准英文底物和产物名称、部分常见中文名称、ChEBI 编号和 Rhea 编号。已知中间体时可输入如「甘油 → 甘油酸 → 丙酮酸」的路线，程序逐步查询并保留每步的匹配状态。启用联网时，本地反应未匹配会先按编号或底物、产物补查 Rhea，需要时再尝试更新完整索引。首次查询新反应的候选需要联网，同一查询取得快照后可离线复跑。反应信息不足且匹配到多个条目时，界面会列出可选编号。

本地实测数据可通过 --measurements 文件路径 和 --assay 测定批次 用于多目标排序。CSV 列为 step、accession、metric、value、unit、assay 和 source。单位分别采用 kcat 的 s^-1、km 的 mM、tm 的 C、solubility 的 fraction、specificity 的 ratio。仅比较具有全部所选目标值的候选，并导出 Pareto 状态、原始依据与归一化分项。assay 代表已确认可比的实验体系及条件。

## 数据和训练

    python -m pip install -r requirements.txt
    python -m enzyme_miner.sources knowledge
    python -m enzyme_miner.sources ncbi
    python -m enzyme_miner.sources references
    python -m enzyme_miner.benchmarks
    python -m enzyme_miner.sources models
    python -m enzyme_miner.sources stability
    python -m enzyme_miner.sources solubility
    python -m enzyme_miner.models all
    python -m enzyme_miner
    python -m enzyme_miner.verify

CPU 基线使用 Extra Trees 与轻量蛋白特征。可选的 ESM-2 模式需要兼容的 PyTorch、Transformers 和预训练权重。安装这些依赖后可用 python -m enzyme_miner.models kcat --encoder esm2 --esm-model PATH 运行冻结嵌入。项目目录中保留的是实际训练并评估过的模型产物。

命令行可通过 `--exploratory-models` 及 `--weight` 选择预测目标。候选的模型字段保留预测目标、模型校验值和校准状态。

    python -m enzyme_miner ctp --exploratory-models --weight tm=0.5 --weight solubility=0.5 --expression-host "Escherichia coli" --out results/exploratory_screening
    python -m enzyme_miner.sensitivity

如果大文件传输中断，可运行 python -m enzyme_miner.recover kcat。续传命令检查每个服务器字节区间和 Git 原始文件校验值。获取失败的请求保留错误记录，成功写入的快照附有 SHA-256 元数据。

## 交互界面和服务

在 Windows 资源管理器双击 `Start-Agent.cmd` 可打开使用 CCI 的工作台。启动脚本先核对本机 SSH 别名，即使 CCI 尚未开机也可以打开页面。提交任务时，工作台会重新检查 CCI 和 GPU。若当前会话缺少 SSH 配置或认证，任务保留进度，重新打开工作台后可以继续原任务。在 Codex 中打开支持 CCI 的工作台时，使用平台审批的执行入口启动同一脚本。

在有权读取 CCI SSH 配置的 Windows 会话运行 `python tools/network_watch.py`，可在 [本机网络状态](http://127.0.0.1:8767/) 查看 CCI、工作台、GitHub、UniProt 和 Rhea 的连通性。常规检查间隔为 60 秒，发现服务不可用时每 15 秒复查。`--once` 可单次检查并生成 `logs/network-health.json`。

在项目目录运行启动脚本。首次启动会创建独立的 `.venv-agent`，自动安装并核验默认依赖。之后复用该环境，依赖清单变化或运行库缺失时自动检查并补装。以下命令共用该运行环境。

    python run_agent.py
    python run_agent.py api
    python run_agent.py cli RHEA:30680 --species "Cellulomonas fimi" --exploratory-models --out results/example
    python run_agent.py check

网页和 API 默认监听本机。网页支持手动输入反应式，也可点击「反应示例」填入后编辑。ChEBI、PubChem 和用户补交的结构都经过 RDKit 解析。结果保留原始 SMILES，并单独记录异构体规范结构及立体位点信息。kcat 模型继续使用原始 SMILES 作为输入。

服务使用 GET /health 查看预设案例，使用 POST /research 运行分析。新反应的首次查询可以在请求体中开启联网。将 `exploratory_models` 设为 `true` 可执行性质预测。请求示例如下。

    {"request":"胞苷 → CTP","limit":10,"weights":{"kcat":0.7,"tm":0.3}}
    {"request":"D-glucose + ATP -> D-glucose 6-phosphate + ADP","limit":10,"sync":true,"exploratory_models":true}

## 依赖和完整测试

`requirements.txt` 是启动脚本使用的运行清单。RDKit 由主流程和离线化学工具共享，定义在 `requirements-chemistry.txt`。DRFP 在同一运行环境中提供反应指纹编码，供相应检索模块使用。`requirements-compatibility.txt` 是独立的离线数据准备配置，其中 pysmiles 用于严格读取实验数据的 SMILES。完整测试清单组合运行和离线配置，测试运行器使用 Python 的 `unittest`。外部模型仍按各自章节配置权重和运行依赖。

在项目根目录执行以下 PowerShell 命令，建立独立的完整测试环境。

    python -m venv .venv-test
    .\.venv-test\Scripts\python.exe -m pip install -r requirements-test.txt
    .\.venv-test\Scripts\python.exe -m pip check
    .\.venv-test\Scripts\python.exe -m unittest discover -s tests -v

现有测试使用的快照和模型可按数据准备说明取得。单独准备离线实验数据时，可在独立环境安装 `requirements-compatibility.txt`。[主智能体依赖与端到端验收](results/ismb2027_screening/dependency_runtime_acceptance.md)

## 结果目录

| 路径 | 内容 |
|---|---|
| data/raw/ | UniProt、RefSeq、Rhea、论文附件和训练数据。每份已入清单的数据提供来源及校验值。 |
| data/benchmarks/ | 论文构建体指纹、参考名单和论文测量数据 |
| results/analysis_report.md | 两套案例及模型评估的中文报告 |
| results/ctp/ 与 results/penicillin_g/ | JSON、CSV、FASTA 和 SQLite 结果 |
| results/sync_verification/ | 带实时下载记录的单步闭环 |
| results/models/ | 基线模型、模型卡、划分清单和测试预测 |
| results/data_manifest.json 与 results/verification.json | 数据存档与交付校验 |

原型采用可审计的规则编排。通用单步检索依赖 Rhea 反应收录与 UniProtKB 的对应注释。Pfam 和 InterPro 信息来自数据库交叉注释。自动拆解开放多步路线、BLAST/HMMER 扩展、催化口袋比对、家族留一验证与案例性能校准尚未形成实跑结果。

## 历史实验回放

开发面板来自 Gao 和 Wakarchuk 的天然糖苷与显色底物实验。外部面板从 Martínez-Martínez 等的补充表 S1、S3 选取五种烷基乙酸酯和八个已命名酯酶家族。对每个反应，所有方法共享已测候选名单、Top-K 名额和实验读数。未测和未检出分别记录，定量比较限定在同一反应和测定体系。[糖苷酶原始论文](https://doi.org/10.1128/JB.02194-14) · [酯酶原始论文及补充表](https://doi.org/10.1021/acschembio.7b00996.s002)

可先运行性质模型基线。生成外部面板需要 `xlrd` 和镜像工作簿，文件与工作簿哈希列在 `enzyme_miner/screening_panels.py`。提交或分发前请核对各来源的数据授权。

    python -m enzyme_miner.screening_panels
    python -m enzyme_miner.screening --panel gao2014 --out results/ismb2027_screening/gao2014_properties.json
    python -m enzyme_miner.screening --panel esterase2018 --top 5 --budget 12 --out results/ismb2027_screening/esterase2018_properties.json

EzHit 运行器复用作者的五个通用模型检查点、原版推理脚本和 ProtT5 编码器。资产按 SHA-256 校验，编码器通过可续传的区间下载。Windows 上已验证的依赖包括 PyTorch 2.15.0+cpu、Transformers 4.57.6、SentencePiece 0.2.3、DRFP 0.3.7 和 RDKit 2026.9.2。用 `--model-python` 指定安装这些依赖的解释器。

    python -m enzyme_miner.screening_assets --download
    python -m enzyme_miner.screening --panel esterase2018 --top 5 --budget 12 --model-dir data/tools/ezhit --model-python data/tools/compatibility_env/Scripts/python.exe --encoder-dtype float32 --offload-encoder --max-tokens 2000 --encoder-cache data/tools/ezhit/replay_batch_cache --out results/ismb2027_screening/esterase2018_ezhit.json

低内存 CPU 模式需要在 EzHit 独立环境安装 `accelerate==1.12.0`。它用磁盘暂存原始权重，由 PyTorch 按 FP32 执行同一模型。保留编码批次缓存可在进程中断后复用已完成的输入批次。

当前 Windows 主机可选用 `--encoder-dtype float16 --max-tokens 1600` 降低编码器内存占用。CPU 的 FP16 模式默认对线性计算临时使用 FP32，仍以 FP16 保存权重。运行精度和批次预算会写入结果。若编码器区间传输超时，可用 `--range-mib 1` 续传。

比较项包括 EzHit 单模型、固定三项性质融合、全池证据融合、固定预算融合、自适应分配和仅活性消融。自适应分配按候选接近 Top-K 分界的程度和 EzHit 集成分歧，选择要调用性质模型的候选。报告包含每个候选的证据贡献、模型调用数和按反应配对的指标差值。热稳定性和可溶表达只作为排序辅助。

可用冻结的本地 PU 模型快速复跑固定预算与自适应策略。该运行在两个冻结检查点之间计算分歧，结果单独注明评分来源。

    data/tools/compatibility_env/Scripts/python.exe -m enzyme_miner.screening --panel esterase2018 --top 5 --budget 12 --local-pu --out results/ismb2027_screening/esterase2018_local_pu.json

数据审计使用 MMseqs2 以 40% 序列一致性和双向 80% 覆盖检测两套面板之间的同源簇，并比对三个性质模型的训练及验证序列清单。`--property-homology` 同时搜索本地模型训练近邻。提供 EzHit 作者的训练 CSV 时可附加 `--ezhit-training-csv`，核对精确序列和规范化反应。公开数据库检索覆盖率见审计中的 `database_retrieval` 字段。

    python -m enzyme_miner.screening_audit --mmseqs data/tools/compatibility_mmseqs2_20/mmseqs/bin/mmseqs.exe --property-homology --out results/ismb2027_screening/study_split_audit.json
    python -m enzyme_miner.screening --panel esterase2018 --top 5 --budget 12 --reuse-specificity results/ismb2027_screening/esterase2018_ezhit.json --exclude-property-homologs results/ismb2027_screening/study_split_audit.json --out results/ismb2027_screening/esterase2018_ezhit_filtered.json

### 候选召回与精确 Top-K

智能体联网检索按 UniProt 返回的游标获取完整结果，直至累计唯一主编号达到同一版本的数据库匹配数。默认每页 500 条，已审核和未审核蛋白一起获取。已下载的页面本地缓存，遇到网络中断可重跑继续。对限流遵循 `Retry-After`。查询失败、页数不足或版本发生变化时显示检索未完成与已下载数量。旧版离线快照会标记完整性未经核验。结果按精确序列合并，保留各条记录的 UniProt 主编号、次级编号、NCBI 交叉引用、审核状态与反应证据。Top-K 仅控制筛选结果的展示数量。[UniProt 查询说明](https://www.uniprot.org/help/api_queries)

召回实验先冻结 Rhea、EC 和既有域通道的完整 UniProt 查询，再凭精确序列和已有实验名单核对。已知阳性的 UniParc 校验和查询、GenBank CDS 与蛋白编号核对仅用于诊断。限定来源菌株的纤维二糖案例单独报告。原版研究快照仍可用 `--snapshot results/ismb2027_screening/uniprot_retrieval_snapshot.json` 复算。[UniSave 说明](https://www.uniprot.org/help/entry_history)

    python -m enzyme_miner.screening_retrieval freeze
    python -m enzyme_miner.retrieval_validation
    python -m enzyme_miner.screening_retrieval rank --top 5

`retrieval_validation` 单独报告数据库匹配数、实际下载量、按序列去重后的候选和已知阳性召回。误差审计记录未命中的目录及编号证据。已下载快照及页面保存在 `results/ismb2027_screening`。[前后实测对照](results/ismb2027_screening/uniprot_retrieval_comparison.json)

联网候选池同时保留 UniProt 和 NCBI 的来源。名称查询使用正式名称、同义名、功能注释和 EC。已有 UniProt 序列也按 RefSeq 或 GenBank 的交叉引用批量核验 NCBI 蛋白版本。需要时通过核酸记录的 CDS 核对翻译。序列不同的版本各自保留，精确相同的序列合并并保留可溯源的编号。NCBI 独立搜索按反应、EC、名称和相关功能冻结 Entrez History 并逐批核对下载量。UniParc 的精确序列交叉引用保存于同一份检索证据快照中。

乙酸乙酯候选池预先冻结并运行现有预测，再用原始实验面板评估。完整的真实 API、逐阳性映射和性质预测统计见[乙酸乙酯实测审计](results/ismb2027_screening/ncbi_retrieval_validation.json)。单元测试使用模拟 API 和本地夹具。

    python -m enzyme_miner.screening_retrieval pool --reaction RHEA:58149 --predict --out results/ismb2027_screening/ethyl_acetate_mixed_pool.json
    python -m enzyme_miner.retrieval_validation --pool results/ismb2027_screening/ethyl_acetate_mixed_pool.json
    python -m unittest discover -s tests -p test_ncbi_candidates.py

工程验收通过主智能体入口运行两个反应，使用真实数据库和现有性质模型。结构服务与在线文本摘要在验收中关闭。按 UniRef 完整成员接口分页，长查询分批下载并合并重合编号。NCBI 记录提交表达式和 Entrez 实际表达式。省略的条件需单独查询证实为零命中。纤维二糖的纯 Rhea 入口和历史 Rhea＋EC 通道单独报告。[工程验收记录](results/ismb2027_screening/retrieval_engineering_acceptance.json)

    python -m enzyme_miner.retrieval_acceptance run-agent --refresh
    python -m enzyme_miner.retrieval_acceptance run-cellobiose
    python -m enzyme_miner.retrieval_acceptance audit

主智能体在请求 UniProt 和 NCBI 前合并已有 EC 与 Rhea 映射 EC。Rhea 的直接映射优先，缺少直接映射时，沿 Rhea 发布的 KEGG 反应交叉引用读取 EC。每步的 `ec_retrieval` 保存原始值、实际查询值及来源。第一阶段验收报告的 `rhea_ec_main_flow_integration` 记录新增回归，查询范围与下载完成状态随每次运行保存。

    python -m enzyme_miner.retrieval_acceptance run-ec-integration --refresh
    python -m enzyme_miner.retrieval_acceptance audit-ec-integration

候选池保留完整的数据库序列、长度及片段证据。本地模型的逐候选预测状态和输入适用范围独立于检索结果；使用种子筛选时，`raw_candidate_pool` 额外保存种子筛选前的数据库候选。第二阶段报告包含冻结性质模型的分长度复跑、EzHit 长序列试验和 Pfam 结构域证据。[全长度候选与预测验收](results/ismb2027_screening/sequence_compatibility.md)

### 第三阶段多通道检索

`python run_agent.py mine` 使用主智能体管理的 Python 环境。每条通道独立输出完整序列、候选证据、预测缺失记录和完成状态。运行 `mine all` 会额外保存 R7 联合排序。[第三阶段运行与验收报告](results/phase3_multichannel/README.md)

```powershell
$config = "experiments/phase3_hydrolysis.json"
$out = "results/phase3_reproduction"
python run_agent.py mine prepare --config $config --output $out
python run_agent.py mine library --config $config --output $out
python run_agent.py mine annotation --config $config --output $out
python run_agent.py mine reaction_similarity --config $config --output $out
python run_agent.py mine homology --config $config --output $out
python run_agent.py mine ezhit --config $config --output $out
python run_agent.py mine audit --config $config --output $out --library data/phase3/protein_library.json
```

以上配置以方向明确的 Rhea 反应号选择目标。可用 `--target 30680` 单独运行纤维二糖水解。MMseqs2 及 PyHMMER 可用 `--mmseqs`、`--hmmer-deps` 指定本地工具路径。EzHit 资产和推理环境沿用作者模型安装说明，`--ezhit` 和 `--ezhit-python` 可指定其他位置。在同一输出目录重复运行 EzHit 时会读取已校验的批次检查点。

### 扩展 DRFP 索引

`drfp` 入口记录整版 Rhea 的反应覆盖，并查询具有完整结构的糖类和短链脂肪族酯水解反应。离线结果包含 DRFP 相似度、方向、EC 和 Swiss-Prot 蛋白注释来源。可用 `--live-uniprot` 补查 UniProtKB 及关联文献证据。[覆盖审计与查询结果](results/drfp_expansion/README.md)

```powershell
python run_agent.py drfp build --fetch --output results/drfp_expansion
python run_agent.py drfp query RHEA:30680 --index results/drfp_expansion/reaction_index.json --output results/drfp_expansion/cellobiose.json
```

### 第三阶段多物种运行

现用多通道检索使用 18,050 条冻结序列、13,125 个有效 Rhea 主反应和已校验的完整 Pfam-A 39.0 扫描。EzHit 按目标反应复用历史分数并补齐扩展库序列。验收报告包含网页、API、CLI 和原始候选、缓存审计。[第三阶段主流程集成验收](results/phase3_integration_v2/README.md)

用一次目标输入调度彼此独立的四条通道。统一清单记录每条通道的结果路径、校验值和运行状态。预设反应的 EzHit 通道读取与反应输入及蛋白全长哈希匹配的已核验分数。已验证的工业反应范围可以通过 `--target` 输入新 Rhea 编号或完整反应 SMILES。新反应可使用全长 EzHit 运行器处理缓存缺失，实际验收状态见报告。使用原版长度处理需显式指定 `--ezhit-mode author`。[第三阶段验收和复跑命令](results/phase3_closeout/README.md)

### 主智能体四通道入口

网页、API 和 CLI 的交互入口在本地冻结蛋白库上并行运行四条检索通道，并按完整序列的 SHA-256 合并候选。随后使用已有结构与示例酶执行 US-align，并复核可核验的文献位点。筛选保留的候选进入现有 kcat、Tm 和可溶性模型，再根据结构、位点核对状态及三项性质的权重生成综合排名。网页显示综合排名和相关证据，通道明细保留在运行文件。缺少可校验结构或文献位点时标明缺项，并保留其余可用结果。EzHit 仍按反应和模型版本复用已有分数。

网页、API 和 CLI 先解析目标反应。当方程需要补齐参与物或核对构型与方向时，显示候选记录及需要核对的步骤。网页可从当前任务或历史记录补充标准名称、ChEBI 编号、有向 Rhea 编号或完整反应 SMILES。具有数据库交叉引用的案例可确认通用 Rhea 反应，同时保留具体反应来源。通道需要具体结构时，可提交反应 SMILES 后继续，也可先运行已有证据支持的通道。

```powershell
python run_agent.py cli '乙酸乙酯水解' --workflow multichannel --sync
python run_agent.py cli 'CCOC(C)=O.O>>CC(=O)O.CCO' --workflow multichannel --sync
python run_agent.py api
```

网页先查本地反应、蛋白与注释，缺项时自动发出定向查询。反应查 Rhea，示例酶按编号查询 UniProtKB、EMBL-EBI 或 NCBI。候选缺少精确注释时，在线查询同一冻结物种范围的 UniProt 元数据，只有编号和序列版本一致的蛋白会纳入候选。查询响应直接用于核对，候选序列复用本地冻结库。

结构复核同样优先使用本地核验过的坐标。缺项时按当前蛋白编号查询 PDB、PDBe 或 AlphaFold DB 已有结构，核对序列后用临时 Cα 文件执行 US-align。结果保存结构来源、覆盖率和比对分数，坐标响应和临时文件用于本次分析。

`POST /research` 接受 `{"request":"RHEA:58149","workflow":"multichannel"}`，也可用 `substrates` 和 `products` 两个名称列表替代 `request`。API 和 CLI 也默认按需查询，旧请求的 `sync` 和 `--sync` 参数可以继续传入。复跑时可用 API 的 `protein_lookup_online` 和 CLI 的 `--no-protein-lookup-online` 控制示例酶编号补查。

需要选择反应时，API 返回 HTTP 409 和 `reaction_confirmation_required`，其中 `steps` 列明各步骤的候选。若步骤标记为 `resume_multichannel`，用原请求和所选 `confirmed_rhea` 继续；其他步骤用 `reaction_choices` 提交步骤到编号的映射。CLI 输出同样的选择信息，可用 `--confirm-rhea` 或 `--reaction-choice STEP=RHEA` 继续。

需要补充反应或结构时，API 返回 `reaction_details_required`。已有反应式或编号时返回 HTTP 409。缺少可识别的反应输入时返回 HTTP 422。修正名称或构型后，以更新后的 `request` 重新提交。对于已核对的反应，可保留原请求及 `confirmed_rhea` 并提供 `reaction_structure`。使用 `allow_partial_structure=true` 可先运行可用通道。CLI 对应参数为 `--reaction-structure` 和 `--allow-partial-structure`。

`multichannel.r7_ranking.shortlist` 提供优先验证名单，`multichannel.r7_ranking.ranking` 提供前 100 名在对应通道证据下的顺序。网页、API、CLI 和 `mine all` 的多通道检索默认采用 `adaptive`。有同类反应校准时，可用 `r7_reranker` 或 `--r7-reranker` 指定 `r7`、`sequence_weighted`、`mmseqs2` 或 `ezhit`。重排保留原 R7 前 100 名成员、来源通道及原排名。通道缺失时返回可用证据的 R7 顺序，并记录回退原因。工作目录的 `r7_ranking.json` 保存相同结果。

`adaptive` 根据候选数、通道覆盖率及通道排序的一致程度选排序器。`adaptive_selection` 记录实际输入特征、预计的 MRR 和前十召回变化。候选池中任何一条缺少 EzHit 分数时回退原 R7。选择模型可由 `benchmark/table2/tools/validate_r7_selector.py` 从冻结结果重建。它在表 2 的独立研究与反应留出组上对照测试，新研究仍需验证。

可显式试用 `r7_reranker=adaptive_prefix` 或 `--r7-reranker adaptive_prefix`。候选池超过 100 条且证据齐全时，候选模型比较现有前三名。得分优势超过 0.05 才调整名次。查询使用独立的同任务校准策略时，调用方可直接指定该排序器。`prefix_refinement` 给出是否执行和原因，调整后的候选记录原先名次。该模式保留原前十成员，属于表 2 的追加试验。

没有独立的同任务校准时，可试用 `r7_reranker=adaptive_shortlist` 或 `--r7-reranker adaptive_shortlist`。候选池超过 100 条、证据齐全且预算正好为 10 条时，Agent 先运行前三重排。若 MMseqs2 的三条首选和当前前三完全不重合，且其中至少一条在前十之外，Agent 保留首位并交替安排两路候选。MMseqs2 并列分数用当前融合排名决胜，两路排名都并列时跳过。`shortlist_refinement` 记录是否执行及新入围候选。

Agent 通过 `multichannel.structure_review` 自动返回 EnzymeCAGE 结构复核决策。它按定向反应与全长序列精确匹配本地已评分的候选。无分数时跳过，部分覆盖时只复核有分数的候选，覆盖完整时检查两路首选。唯一首选一致时交叉确认，分歧或并列时返回两路首选及名次。结果含候选数、结构分数覆盖数及决策原因，并保存为 `structure_review.json`。新配对需要先生成结构评分。

本地缓存默认读取 `data/agent_multichannel/enzymecage.sqlite`，也可通过 `ENZYME_MINER_CAGE_CACHE` 指向已生成的缓存。表 2 工具 `build_agent_structure_cache.py` 根据完成的评分结果重建缓存，运行时无需启动结构模型。

### CCI 远程 GPU

运行 `python tools/cci_job.py --check-connection` 检查 SSH 别名与单张 GPU。随后用 `python tools/cci_job.py <任务清单.json>` 提交任务或恢复跟踪。上传前会主动给出本机浏览器可打开的实时监控 URL。网页入口会在运行区显示监控链接，CLI 会将链接打印到终端。任务结束后可以打开保留的 `monitor.html`。Codex 中这两条命令均通过平台审批的执行入口读取现有 SSH 配置并连接 CCI。

`CCI_SSH_AUTHORIZATION_REQUIRED` 表示当前进程无法加载 SSH 别名，或 SSH 认证及主机密钥校验出错。恢复访问权限后可用原清单重试。`CCI_UNREACHABLE` 表示启动阶段的远程连接失败，确认尚未提交远端任务并告知用户后才使用 `--local-after-notice`。已提交的任务沿用原任务状态，重连时继续跟踪、校验和回传。

```powershell
python run_agent.py mine all --target RHEA:30680 --config experiments/phase3_multispecies_hydrolysis.json --sources data/phase3_multispecies --output results/new_multispecies_run
```

### EzHit 全长评分

`python run_agent.py ezhit-full` 使用锁定的 3,760 条蛋白和两项水解反应，调用独立的 EzHit 推理环境。运行器保存每个检查点的 logit、概率和作者的融合分数，按蛋白写入可续跑数据库。已经过验证的全长结果直接复用。发布版附带可校验的蛋白库与反应输入，并沿用上面的作者资产安装步骤。[全长评分运行记录与资源数据](results/ezhit_full_library/README.md)

```powershell
python run_agent.py ezhit-full --threads 8 --max-tokens 3000
python run_agent.py ezhit-full --snapshot-to results/ezhit_full_progress
```

    python -m enzyme_miner.sequence_validation --global-prediction

`rank` 使用已冻结的纤维二糖来源菌株候选池，以三项性质固定分权排序。导出文件同时记录候选来源、预测分数和与历史名单的重合，未测候选保持未标记。

固定性质排序的精确 Top-K 支持按剩余贡献上界省略无法改变前 K 名的模型调用。在同一批反应、同一表达宿主下，可复用每条序列的 Tm 和可溶性预测。kcat 仍按反应、底物和条件计算。实验输出逐反应核验前 K 名及报告分数，与重复全池评分对照。

    python -m enzyme_miner.screening --panel esterase2018 --top 5 --budget 12 --certify-property-top-k --reuse-sequence-properties --out results/ismb2027_screening/esterase2018_reused.json

### ISMB/ECCB 2027 历史筛选复跑

在现有兼容性 Python 环境运行下列命令。构建附表面板还需要 `xlrd==2.0.2` 和 `openpyxl==3.1.5`。`--fetch` 下载固定版本的公开镜像，并校验每份文件的 SHA-256。Huang 面板依据原始工作簿单元格读取检测值，家族字段记录原文的 HAD 超家族亚群。

```powershell
python -m enzyme_miner.screening_panels --panel esterase2018 --fetch
python -m enzyme_miner.screening_panels --panel huang2015 --fetch
python -m enzyme_miner.screening_audit --mmseqs data/tools/compatibility_mmseqs2_20/mmseqs/bin/mmseqs.exe --property-homology --local-pu-homology --out results/ismb2027_screening/submission_training_audit.json
python -m enzyme_miner.screening_comparison --panel gao2014 --ezhit-scores results/ismb2027_screening/gao2014_ezhit.json --out results/ismb2027_screening/gao2014_matched_ezhit.json
python -m enzyme_miner.screening_comparison --panel esterase2018 --local-pu --out results/ismb2027_screening/esterase2018_matched_local_pu.json
python -m enzyme_miner.screening_comparison --panel huang2015 --local-pu --out results/ismb2027_screening/huang2015_matched_local_pu.json
python -m enzyme_miner.screening_comparison --panel esterase2018 --local-pu --exclude-local-training results/ismb2027_screening/submission_training_audit.json --out results/ismb2027_screening/esterase2018_matched_local_pu_strict.json
python -m enzyme_miner.screening_comparison --panel huang2015 --local-pu --exclude-local-training results/ismb2027_screening/submission_training_audit.json --out results/ismb2027_screening/huang2015_matched_local_pu_strict.json
python -m enzyme_miner.screening_submission --audit results/ismb2027_screening/submission_training_audit.json --sensitivity results/ismb2027_screening/esterase2018_matched_local_pu_strict.json --sensitivity results/ismb2027_screening/huang2015_matched_local_pu_strict.json
```

外部面板每个反应输出 5 条候选，固定与自适应方法各分配 12 条候选的三项性质预测。方法各自从空缓存开始。复跑对照使用相同规则跨反应复用固定宿主的 Tm 和可溶性，并按反应重新计算 kcat。JSON 区分名额、缓存命中和实际请求量。

训练暴露敏感性分析会移除达到 40% 比对序列一致性和双向 80% 覆盖的本地模型训练或验证近邻，以及与本地 PU 训练或验证特征范围精确匹配的反应。筛选后的候选池和反应同时用于所有比较方法。该分析覆盖的范围以审计文件为准。

`screening_submission` 会按冻结面板验证 Top-K 的命中数和测量值，然后生成稿件表格。全量模型复跑使用本机 `results/models`、冻结的 PU 检查点或校验通过的官方 EzHit 资产。复跑包包含逐候选评分证据、生成脚本、结果表和校验清单。[复跑包](output/ismb2027_replay.zip) · [结果表](output/ismb2027_manuscript)

给 `screening_comparison` 加上 `--evidence-out 路径` 可导出冻结的逐候选分数和实测标签。解压复跑包后，按 `REPLAY.txt` 的命令用 `python -S` 运行独立表格复算。它从逐候选证据重新执行排序和缓存策略，再计算命中数、AUROC、AP、Recall 与调用次数。全量模型推理仍依赖上面列出的模型资产。

EzHit 训练归档使用 Zenodo 的版本记录 `20278478`。运行 `python -m enzyme_miner.ezhit_training --fetch --list-csv` 可断点下载、按公布的大小和 MD5 校验，并列出归档中的 CSV。`screening_audit --reuse-study-audit` 接收已有划分报告，配合 `--ezhit-training-archive` 检查选定的归档成员。本次使用 `internal-training-test-set/train.csv` 和 `internal-training-test-set/valid.csv` 各作为一个 `--ezhit-training-member`。用 `screening_comparison --exclude-ezhit-training` 复跑已见反应和训练序列剔除后的结果。[版本记录](https://zenodo.org/records/20278478) · [训练暴露审计](results/ismb2027_screening/submission_ezhit_archive_audit.json)

酯酶扩展审计复核无法解析的反应字段，检查电荷归一化后的目标反应，并搜索归档训练与验证序列的同源近邻。用上面的兼容性环境运行以下命令。[扩展审计](results/ismb2027_screening/submission_ezhit_scope_audit.json)

```powershell
python -m enzyme_miner.screening_ezhit_scope --exact-audit results/ismb2027_screening/submission_ezhit_archive_audit.json --mmseqs data/tools/compatibility_mmseqs2_20/mmseqs/bin/mmseqs.exe --out results/ismb2027_screening/submission_ezhit_scope_audit.json
python -m enzyme_miner.screening_comparison --panel esterase2018 --ezhit-scores results/ismb2027_screening/esterase2018_ezhit.json --exclude-ezhit-scope results/ismb2027_screening/submission_ezhit_scope_audit.json --out results/ismb2027_screening/esterase2018_matched_ezhit_scope.json
```

### 最小发表闭环的补充验证

补充材料包含数据库召回与排序、三项性质模型误差、六种排序方法、冷缓存同等调用数对照、逐反应配对、消融、整家族敏感性分析及论文图。Esterase 为主外部面板，Huang 为超家族内部的外部验证，Gao 为开发面板。现有全局数据库快照的召回为零，限定来源菌株的结果用于说明流程的适用范围。[补充报告](output/ismb2027_closure/README.md) · [结果与复跑包](output/ismb2027_closure.zip)
