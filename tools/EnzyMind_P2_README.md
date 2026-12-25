# P2 独立 kcat 预测

在现有主工程根目录按相对路径安装本补丁。已有工作台、公共候选库、P0/P1 归档、EnzyMind 配套工程及单卡 CCI 访问权限由原项目提供。仓库中的实例配置不含账号、机器实际路径、权重或凭据。

## 使用与复跑

1. 在已保存的单反应多通道结果中展开「按需预测 kcat」，选择一个或多个候选与模型。多底物优先使用任务已指定的目标，无法判断时必须从反应物中选择。点击「运行 kcat 预测」，稍后刷新进度或重新打开同一历史任务，选择计算记录并下载独立的 CSV。
2. 正常浏览不启动模型。用户和任务的标识用于隔离记录。工作台结果默认保存在 `results/EnzyMind_P2/workbench_live/tasks/`，固定池与验收运行按运行 ID 隔离。原决策文件、综合榜和原下载不作为预测输出位置。
3. 固定池要求 P0 v4.1 的主运行 CSV 和对应版本候选库。方向、底物和序列通过 P1 已存任务交叉核对。缺少任务时用本轮工作台原请求重建并核对，候选身份不符时停止比较。C1 保留原确认，C4 明确选 L-丙氨酸。原任务和本轮任务 ID 分别保存。
4. 使用主工程的 Python 环境运行下列命令。已有成功预测走精确缓存。中断时保留原清单续跑。可追加 `--models DLKcat UniKP` 单独运行部分模型。完整执行两个模式才会得到完整汇总。使用新运行 ID 可隔离上次验收的计数。

```powershell
python -m tools.run_enzymind_p2 --mode fixed --run-id p2_v1
python -m tools.run_enzymind_p2 --mode workbench --run-id p2_v1 --resume
python -m unittest discover -s tests -p 'test_enzymind*.py'
```

## 运行环境与来源

将 `tools/enzymind_p2_runtime.example.json` 复制为本机 `results/EnzyMind_P2/resources_v1/runtime.json`，也可用环境变量 `ENZYME_MINER_P2_CONFIG` 指定其他位置。各模型按实际部署填写 remote_root 和 remote_python。默认使用项目原有的 tools/cci_job.py、SSH 别名和单卡调度。模板以本次已核验的模型文件 SHA-256 为依据。必须对照可信的配套版本核对实际文件，路径适配导致的摘要变化也要逐项确认。不要用未验证的模型填补缺失配置。

- 根目录下的 ab/ 由配套工程 484f6dff 的 models/ab/ 提供，包含 settings.py 和三个独立预测程序。public_models/ 下保留 05_DLKcat、06_UniKP、07_DEKP 的原目录。cache/pretrained/ 放置 [ProtT5](https://huggingface.co/Rostlab/prot_t5_xl_half_uniref50-enc)。envs/ 下的 dlkcat、unikp、dekp 分别提供独立的 bin/python。程序按运行目录传入 ENZYMIND_MODELS、ENZYMIND_ENVS、ENZYMIND_CACHE、ENZYMIND_WORK，输出路径和锁按请求隔离。
- 本轮 CCI 环境使用 Python 3.10、PyTorch 2.3.1+cu121、RDKit、Transformers。UniKP kcat 使用官方回归器及官方编码器，底物表示在前、蛋白表示在后。回归器训练时的 scikit-learn 为 0.24.2，当前读取用 1.1.3。DEKP 的 ET_latent 使用 1.5.2。两个模型原版蛋白编码器会保留长于 1,000 残基的序列首尾各 500 位，标记 truncated。P2 不使用滑窗。长于 218 字符的底物需复核编码长度，避免静默裁剪。
- DEKP 是项目复现版 best.pt 与 ET_latent.joblib，使用原实验的配置、检查点、划分和回放材料。按实际目录校正提取驱动中的根路径、UniKP 路径、ProtT5 路径，核对 tokenizer 的 bert_vocab.txt、模型和特征文件。先核实配套训练数据 kcat 单位、log₁₀ 标签与适配器定义，再在本地把 DEKP 的 units_verified 设为 true。可参见 [DEKP 方法](https://academic.oup.com/bib/article/26/2/bbaf187/8119324)。首次完整回放通过后，复用机制仍由配套脚本核查设备、版本和文件摘要。
- DEKP 按候选原结构来源、本地结构与公开库读取坐标。可在 coordinate_roots 中列出额外只读 PDB 所在目录，online 设为 false 时不访问公开库。仅使用完整、同序、主链齐全的匹配链，记录来源文件与送入模型的单链摘要。未取到匹配链时，保留请求并留空数值。缺少结构不等同于已证明全球不存在对应结构。

## 复核

prediction_key 标识任务、反应、底物、序列、模型版本、端点、预处理与结构。calculation 对应 jobs 下前 16 位目录和校验回执中的完整 scope。raw 为原始值，raw_scale 表示尺度，kcat 为从适配器读取并验算的物理量，unit 为 s^-1。零原始值保留。source 中 live 是新推，exact_cache 是精确复用，receipt 是恢复的同次计算，not_submitted 是未送入模型，interrupted 表示执行未完成。固定池另存第二次请求的 repeat_source。历史表中的分数不用于物理量。工作台保存每次独立调用，不用模型输出来改动任何排名输入。
