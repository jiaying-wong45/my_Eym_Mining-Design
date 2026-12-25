"""Emit only the three requested deliverables, using complete proteins as the unit."""
import csv
from collections import Counter

from enzyme_miner.enzymind_longseq import METHODS, load
from enzyme_miner.enzymind_p1 import P1
from enzyme_miner.long_sequence import split_plan
from enzyme_miner.sources import ROOT, digest
from tools.enzymind_longseq_data import evaluate
from tools.enzymind_p1_worker import compare_author


NAMES={"native":"原版截断","score_mean_1022":"简单平均 1,022","score_overlap_1022":"重叠校正 1,022",
       "feature_510":"特征 510","feature_1022":"特征 1,022","pooled_feature_1022":"窗口 CLS 向量 1,022",
       "api_prefix_1022":"Python 接口前 1,022 位"}
FIELDS=("dataset","condition","sample_id","sequence_id","model","original_length","unit")
PRED=FIELDS+("method","max_window_length","n_windows","n_ok","covered_residues","coverage","input_length",
             "status","source","score","label","unknown_residue_positions","key")
WIN=FIELDS+("width","window_index","start","end","fragment_id","overlap_weight","status","score",
            "feature_status","tm_unrounded","native_score","native_status","api_prefix_1022")


def num(value, precision=5):
    if value is None:
        return ""
    return f"{value:.{precision}f}"


def table(lines,header,rows):
    def add(items):
        lines.append("| "+" | ".join("" if x is None else str(x).replace("|"," / ") for x in items)+" |")
    lines.append("")
    add(header)
    add(["---"]*len(header))
    for row in rows:
        add(row)
    lines.append("")


def metrics(model,rows,data):
    methods=METHODS[model]
    ids=[r["sequence_id"] for r in rows]
    if len(ids)!=len(set(ids)):
        raise ValueError("split different experimental conditions before scoring")
    successful={m:{k for k in ids if data.get(k,{}).get(m,{}).get("status")=="ok"} for m in methods}
    active=[s for s in successful.values() if s]
    common=set.intersection(*active) if active else set()
    if not successful["native"]:
        common=set()
    def paired(m,group):
        pool=[r for r in rows if r["sequence_id"] in group]
        def pred(method):
            return [data[r["sequence_id"]][method]["score"] for r in pool]
        return evaluate(model,[r["label"] for r in pool],pred(m),pred("native"))
    values={}
    for m,ok in successful.items():
        res=paired(m,common & ok)
        res["success"]=len(ok)
        extra=ok & successful["native"]
        if len(extra)>len(common):
            res["pair"]=paired(m,extra)
        values[m]=res
    return values


def metric_rows(dataset,values,tm=True):
    for method,result in values.items():
        for extra,v in [("",result),("（单独配对）",result.get("pair"))]:
            if v is None:
                continue
            names=("mae","rmse","scc") if tm else ("auroc","ap","brier")
            n=v["n"] if tm else f"{v['n']} ({v.get('pos',0)}/{v.get('neg',0)})"
            ci=("["+", ".join(num(item) for item in v["ci"])+"]") if method!="native" and "ci" in v else ""
            yield [dataset+extra,NAMES[method],result["success"],n,*[num(v.get(k)) for k in names],
                   num(v.get("delta")),ci]


def read_raw(results):
    records={}
    for model,parents in results.items():
        for sid,methods in parents.items():
            origin=methods["native"]["origin"]
            if origin in records:
                continue
            folder=ROOT/origin
            status=load(folder/"status.json")
            if not status["complete"] or any(digest(folder/name)!=sha for name,sha in status["files_sha256"].items()):
                raise ValueError("mismatched transport archive")
            check=load(folder/"check.json")
            raw=load(folder/"results.json")
            if check["model"]!=model or check["scope"]!=raw["scope"]:
                raise ValueError("model identity mismatch")
            records[origin]=(check,raw)
    return records


def display_score(record, positions=""):
    """Human-readable CSV cell. Numeric metrics always use the untouched model record."""
    if record.get("status")=="ok" and record.get("score") is not None:
        return record["score"]
    reason=record.get("status")
    if reason=="cli_nonstandard_residue" and positions:
        where="、".join(positions.split(","))
        return f"未预测，原序列第 {where} 位为 X，作者程序不支持"
    if reason=="cli_length_limit":
        return "原版未预测，序列超过 2,000 位，分窗预测另列"
    if reason=="cli_nonstandard_residue":
        return "未预测，含作者程序不支持的氨基酸符号"
    if reason=="feature_error":
        return "未预测，特征提取或融合失败"
    if record.get("n_ok",0)<record.get("n_windows",0) and record.get("n_windows",0)>1:
        return f"未预测，仅 {record['n_ok']}/{record['n_windows']} 个窗口成功"
    return "未预测，模型未返回有效数值"


def write_csv(out,samples,results,records):
    dest=out/"predictions.csv",out/"windows.csv"
    temps=[f.with_suffix(".csv.tmp") for f in dest]
    with temps[0].open("w",encoding="utf-8-sig",newline="") as a,temps[1].open("w",encoding="utf-8-sig",newline="") as b:
        pred=csv.DictWriter(a,fieldnames=PRED,extrasaction="ignore",lineterminator="\n")
        win=csv.DictWriter(b,fieldnames=WIN,extrasaction="ignore",lineterminator="\n")
        pred.writeheader()
        win.writeheader()
        seen=set()
        for r in samples:
            sid=r["sequence_id"]
            seq=r["sequence"]
            for model,parents in results.items():
                if r.get("model",model)!=model:
                    continue
                tag=(r["dataset"],r["condition"],sid,model)
                if tag in seen:
                    raise ValueError("duplicate parent in dataset")
                seen.add(tag)
                values=parents[sid]
                baseline=values["native"]
                common=dict(r,model=model,original_length=len(seq),unit=baseline["unit"],
                            unknown_residue_positions=",".join(str(i) for i,aa in enumerate(seq,1) if aa=="X"))
                raw=records[baseline["origin"]][1]
                for m,v in values.items():
                    source=r.get("sources",{}).get(model,{}).get(m,v["source"])
                    if r["dataset"]!="workbench" and source=="exact_cache":
                        source="native_short" if len(seq)<=1022 and m!="native" else "author"
                    pred.writerow({**common,**v,"source":source,
                                   "score":display_score(v,common["unknown_residue_positions"])})
                widths=(1022,510) if len(seq)>1022 and model=="NetSolP" else (1022,)
                for width in widths:
                    method="pooled_feature_1022" if model=="TmProt" else f"feature_{width}"
                    feat=raw["features"].get(sid,{}).get(method,{})
                    unrounded=dict(zip(feat.get("keys",[]),feat.get("raw",[])))
                    for i,(start,end,k,w) in enumerate(split_plan(seq,width),1):
                        score=raw["scores"].get(k) if width==1022 else None
                        status="feature_only" if width==510 else ("ok" if score is not None else "missing")
                        if status=="missing":
                            score=display_score(dict(status="cli_nonstandard_residue" if "X" in seq[start:end] else "no_output"),
                                                common["unknown_residue_positions"])
                        state="ok" if k in feat.get("keys",[]) else "missing"
                        if len(seq)<=1022 and model=="NetSolP":
                            state="single_window_control"
                        win.writerow(dict(common,width=width,window_index=i,start=start+1,end=end,fragment_id=k,
                                          overlap_weight=w,status=status,score=score,feature_status=state,
                                          tm_unrounded=unrounded.get(k),
                                          native_score=display_score(baseline,common["unknown_residue_positions"]) if width==1022 and i==1 else None,
                                          native_status=baseline["status"] if width==1022 and i==1 else None,
                                          api_prefix_1022=feat.get("api_prefix") if width==1022 and i==1 else None))
    for temp,final in zip(temps,dest):
        temp.replace(final)


def compare_fixed(samples,results):
    with (P1/"p1_v1/p1_results.csv").open(encoding="utf-8-sig",newline="") as stream:
        prior=list(csv.DictReader(stream))
    old={r["sequence_id"]:r for r in prior if r["run_type"]=="fixed"}
    fixed={r["sequence_id"]:r for r in samples if r["dataset"]=="fixed"}
    if not (fixed.keys()==old.keys()=={r["sequence_id"] for r in prior if r["run_type"]=="workbench"}):
        raise ValueError("fixed pool changed")
    f4,=[k for k,r in fixed.items() if r["sample_id"]=="F4GY55"]
    errors={}
    for model,d in results.items():
        keys=[k for k,r in fixed.items() if len(r["sequence"])<=1022]
        for k in keys:
            if any(v["score"]!=d[k]["native"]["score"] for v in d[k].values()):
                raise ValueError("unexpected short sequence change")
        errors[model]=max(compare_author(model,{k:float(old[k][model+"_score"]) for k in keys},
                                         {k:d[k]["native"]["score"] for k in keys}).values())
    return f4,old[f4],errors

def write_results(out,samples,info,results,mode):
    from enzyme_miner.enzymind_p1 import config_profiles
    records=read_raw(results)
    checks=[c for c,_ in records.values()]
    f4,prior,errors=compare_fixed(samples,results)
    write_csv(out,samples,results,records)
    fixed=[r for r in samples if r["dataset"]=="fixed"]
    lib=[r for r in samples if r["dataset"]=="library"]
    wb=info.get("workbench",{})
    full=mode=="full"
    configs=config_profiles()
    lines=["# EnzyMind 长序列验证 · "+out.name,""]
    def group(m,method,rows):
        return [results[m][r["sequence_id"]][method] for r in rows]
    def totals(m,method,rows):
        a=group(m,method,rows)
        n=sum(r["status"]=="ok" for r in a)
        cov=sum(r["status"]=="ok" and r["covered_residues"]==r["original_length"] for r in a)
        return len(a),n,cov,len(a)-n
    def value(m,k,method):
        return results.get(m,{}).get(k,{}).get(method,{}).get("score")
    def feature_done(m):
        if m not in results or not full or not lib:
            return "未完成"
        ok=all(totals(m,x,lib)[2]==len(lib) for x in METHODS[m][3:])
        return "通过" if ok else "部分完成"
    if full:
        library=info["library"]
        n=library["long"]
        segments=library["windows"]
        passed=(len(results)==2 and all(totals(m,x,lib)[2]==n for m in results for x in METHODS[m][1:3]))
        lines.extend([f"- P0-1 通过。库中 {library['n']:,} 条序列，长序列 {n} 条，最长 {library['longest']:,} 位。1,022 和 510 分窗各 {segments['1022']:,} 和 {segments['510']:,} 次，逐片核对了首尾、间隔与全覆盖。",
                      f"- P0-2 {'通过' if passed else '部分完成'}。每种模型的两种分数融合共用一批原版逐窗输出。",
                      f"- P0-3 {feature_done('NetSolP')}。NetSolP 逐折重建，两种窗口分别验证。",
                      f"- P0-4 {feature_done('TmProt')}。TmProt 使用窗口 CLS 向量和原非线性回归头。",
                      f"- P0-5 工作台验收 {len(wb)}/4。长序列实测按数据集分别评价，见下表。",""])
    lines.extend(["## F4GY55 · 1,745 个残基",""])
    matrix=[["历史 P1 截断记录",1,1022,prior["TmProt_score"],prior["NetSolP_score"]]]
    for m in ("native","score_mean_1022","score_overlap_1022","feature_510","feature_1022","pooled_feature_1022"):
        active=[d[f4][m] for d in results.values() if m in d[f4]]
        if active:
            counts=list(dict.fromkeys(str(v["n_windows"]) for v in active))
            cov=list(dict.fromkeys(str(v["covered_residues"]) for v in active))
            matrix.append([NAMES[m]," / ".join(counts)," / ".join(cov),
                           value("TmProt",f4,m),value("NetSolP",f4,m)])
    table(lines,["方法","窗口数","实际覆盖残基数","Tm (°C)","NetSolP 概率"],matrix)
    plan=split_plan(next(r["sequence"] for r in fixed if r["sequence_id"]==f4),1022)
    def window_score(m,k):
        if m in results:
            return records[results[m][f4]["native"]["origin"]][1]["scores"].get(k)
    table(lines,["原序列坐标（含首尾）","覆盖权重","原窗 Tm (°C)","原窗 NetSolP"],
          [(f"{a+1}–{b}",num(w,10),window_score("TmProt",k),window_score("NetSolP",k)) for a,b,k,w in plan])
    lines.append("原版截断实际使用前 1,022 位。融合方法仅在全部计划窗口成功、覆盖区间并集等于全长时给出结果。窗口之间没有完整的长距离上下文。")
    if full:
        lines.extend(["","## 库中长序列实推"])
        table(lines,["模型与方法","计划蛋白数","成功数","全部位置参与","未输出数"],
              [[m+" "+NAMES[x],*totals(m,x,lib)] for m in results for x in METHODS[m]])
        extra=[r for r in lib if len(r["sequence"])>2000]
        if extra and "TmProt" in results:
            count=len(extra)
            api=totals("TmProt","api_prefix_1022",extra)[1]
            all_ok=sum(all(results["TmProt"][r["sequence_id"]][x]["status"]=="ok" for x in METHODS["TmProt"][1:]) for r in extra)
            lines.append(f"超过 2,000 位的 {count} 条全部送入分窗，三种 TmProt 融合均成功 {all_ok}/{count}。作者 CLI 对整条输入有长度限制。另用相同 LoRA 权重和分词器确认首窗等同于整条截断输入，单列 api_prefix_1022 对照 {api}/{count}，仅覆盖前 1,022 位。")
        if lib:
            longest=max(lib,key=lambda r:len(r["sequence"]))
            key=longest["sequence_id"]
            lines.append(f"\n最长样本 {longest['sample_id']} 共 {len(longest['sequence']):,} 位。")
            table(lines,["模型","方法","成功窗口 / 计划","覆盖残基","结果"],
                  [[m,NAMES[x],f"{v['n_ok']} / {v['n_windows']}",v["covered_residues"],display_score(v)]
                   for m in results for x,v in results[m][key].items()])
    lines.extend(["","## 实际预测头与短序列回归",""])
    for model in results:
        checks_m=[r for r in checks if r["model"]==model]
        c=max(checks_m,key=lambda v:v["planned"])
        rev=configs[model]["version"]
        lines.append(f"**{model} {rev}**。固定池原版短序列与历史同版本最大绝对差 {errors[model]:.8g}。本轮作者 CLI 逆序复跑最大差 {max(c['cli_reverse'].values(),default=0):.8g}，已核对首窗与可用整条截断输出，最大差 {c['first_window_error']:.8g}。")
        if model=="TmProt":
            lines.append(f"\nfacebook/esm2_t33_650M_UR50D 加载 LoRA，右截断，含两个特殊标记时最多 1,024 个 token。对 {c['short_checked']} 条短序列强制执行单窗特征提取和原回归头。进入 EsmClassificationHead 的 CLS 经覆盖加权，再经过原 dense、tanh 和 out_proj，推理时 dropout 关闭。未舍入回归复现最大差 {c['max_error']:.8g} °C，CLI 按两位小数核对。头直接给出 °C。窗口向量融合保留非线性，未做逐残基重建。")
        else:
            fold=", ".join(f"{v:.3g}" for v in c["fold_max_error"])
            lines.append(f"\nESM12 S 的五个量化 ONNX 图在 final_ln 后、掩码前提取张量，节点 {c['layer'][0]}，每残基 {c['dimension']} 维。排除 BOS 和 padding，无 EOS。每折在原位置按人工边界降权重建，保留原 ReduceSum、长度归一与 Gemm 分类头。逐折先 sigmoid，再取五折均值。窗口 510 和 1,022 各强制验证 {c['short_checked']['510']} 和 {c['short_checked']['1022']} 条。各折最大绝对差依次为 {fold}。集成最大差 {c['max_error']:.8g}，混合长度逆序去填充后最大差 {c['reversed_padded_error']:.8g}，容差 2⁻²³。概率表示大肠杆菌表达条件下的可溶类概率，不能换算成产量。")
        lines.append("")
    lines.append(f"固定池含 {len(fixed)} 条，≤510 位 {sum(len(r['sequence'])<=510 for r in fixed)} 条，511–1,022 位 {sum(510<len(r['sequence'])<=1022 for r in fixed)} 条。常规短序列各方法沿用原版单次输出。强制单窗仅用于验证特征路径。按完整序列摘要反序请求时复用独立缓存并核对所有数值。")
    if full:
        evaluation(lines,info,results,samples)
        lines.extend(["","## 工作台和原有结果隔离"])
        table(lines,["案例","新任务","状态","决策候选","综合榜人数","两榜及下载前后相同"],
              [[c,r["task"],r["state"],r["n"],r["overall"],"是" if r["unchanged"] else "否"] for c,r in wb.items()])
        if wb:
            lines.append("同一新任务分别在性质调用前后核对完整决策、综合榜、D、投票和原性质字段。复开工作台切换 V6 → V3 → V6 并核对导出摘要。structure_pending 表示已出榜，结构比对待补。")
        lines.append("\n本轮仅启用独立预测接口。未改表 1、表 2、原 V6、综合榜和 EZSpecificity 辅助逻辑，未把任何融合方法设为默认。")
    lines.extend(["","## 复跑","",
                  "从工程根目录运行，使用现有 ENZYME_MINER_P1_CONFIG 或 results/EnzyMind_P1/resources_v1/runtime.json。CCI 的 P1 环境需可导入 onnx 1.17.0 和 protobuf 5.29.5。本轮依赖位于该环境的 longseq_deps 子目录。已有目录使用 --resume。","",
                  "```powershell",
                  "python -m unittest discover -s tests -p 'test_enzymind_longseq.py'",
                  "python -m unittest discover -s tests -p 'test_long_sequence.py'",
                  "python -m unittest discover -s tests -p 'test_enzymind_p1.py'",
                  f"python -m tools.run_enzymind_longseq --mode {mode} --run-id {out.name} --resume",
                  "```","",
                  "新目录省略 --resume。仅核对分窗和标签时使用 --mode plan，固定池使用 --mode fixed。--model TmProt 或 --model NetSolP 单独执行后可不指定模型续跑合并。","",
                  "predictions.csv 按数据集、条件、完整序列、模型与方法列出结果。score 栏直接显示数值或未预测原因，数值统计仅取 status 为 ok 的记录。unknown_residue_positions 标明 X 在原序列中的位置，从 1 开始。windows.csv 使用 1 起始的闭区间，窗口权重为覆盖校正权重。510 仅取特征。未计算的评价指标留空，完整序列的原版状态单列在首窗。"])
    temp=out/"SUMMARY.md.tmp"
    temp.write_text("\n".join(lines)+"\n",encoding="utf8")
    temp.replace(out/"SUMMARY.md")

def evaluation(lines,info,results,samples):
    lines.extend(["","## TmProt 独立长序列实测对比",""])
    test=[r for r in samples if r["dataset"]=="test_promelt_seq"]
    fire=[r for r in samples if r["dataset"]=="FIREPROT"]
    lines.append("以完整蛋白为单位，按作者划分与训练集做精确排重，同条件重复测量取中位数。各数据集在可用方法都成功的公共样本上比较。Δ 为融合减原版，负数代表误差更低。按蛋白配对自助抽样 4,000 次，固定种子 20261225。")
    if "TmProt" in results and test:
        tm=results["TmProt"]
        main=metrics("TmProt",test,tm)
        rows=list(metric_rows("ProMelt 测试",main))
        for condition in sorted(set(r["condition"] for r in test)):
            sub=[r for r in test if r["condition"]==condition]
            rows.extend(metric_rows(condition,metrics("TmProt",sub,tm)))
        if fire:
            rows.extend(metric_rows("FIREPROT",metrics("TmProt",fire,tm)))
        table(lines,["测试集 / 来源","方法","成功数","公共 N","MAE ↓","RMSE ↓","SCC ↑","ΔMAE","95% 区间"],rows)
        details=info["test_promelt_seq.csv"]
        counts=Counter(tm[r["sequence_id"]]["native"]["status"] for r in test)
        x_count=sum(r["sequence"].count("X") for r in test)
        lines.append(f"[ProMelt 作者测试集](https://zenodo.org/records/20067528) 有 {details['rows']:,} 条记录，其中 {details['unique']:,} 条为唯一序列。长序列 {details['long_rows']} 条，按全序列去重后 {details['long']} 条，与训练集精确重合 {details['train_overlap']} 条。其中 {counts['cli_nonstandard_residue']} 条含作者 CLI 不支持的字符（共 {x_count} 处 X，氨基酸种类不确定）。未替换或删除这些位置，保留失败明细。所有方法都用同一批成功序列比较。FIREPROT 仅 {len(fire)} 条长序列。小样本和分来源数字仅作描述。")
        if main["native"]["n"]>1:
            decisions=[]
            for method,v in main.items():
                if method=="native" or "ci" not in v:
                    continue
                label=("误差降低" if v["ci"][1]<0 else "误差升高" if v["ci"][0]>0 else "差异不确定")
                decisions.append(NAMES[method]+" "+label)
            lines.append("\n**TmProt** "+"，".join(decisions)+"。以上仅对应预设方法和本次公共样本。ProMelt 最长 2,000 位，不能外推到更长蛋白。")
    else:
        lines.append("没有满足要求的 TmProt 预测与测试标签。")
    lines.extend(["","## NetSolP 独立长序列实测对比"])
    ns=[r for r in samples if r["dataset"]=="NESG_testset"]
    if "NetSolP" in results:
        values=metrics("NetSolP",ns,results["NetSolP"])
        table(lines,["数据集","方法","成功数","公共 N（正/负）","AUROC ↑","AP ↑","Brier ↓","ΔBrier","95% 区间"],
              metric_rows("NESG",values,False))
    details=info.get("NESG_testset.csv")
    if details:
        lines.append(f"[NetSolP 官方 NESG](https://services.healthtech.dtu.dk/services/NetSolP-1.0/) 实际有 {details['unique']:,} 条完整唯一序列（正 {details.get('positive',0)}、负 {details.get('negative',0)}），最长 {details['max']} 位，大于 1,022 位的有 {details['long']} 条。")
    for key,name in [("soluprot_data/test_set","SoluProt 独立测试"),("nesg","NESG 扩展数据")]:
        if key in info:
            r=info[key]
            lines.append(f"{name}有 {r['rows']:,} 条，最长 {r['max']} 位，长序列 {r['long']} 条。")
    if "soluprot_data/training_set" in info:
        r=info["soluprot_data/training_set"]
        lines.append(f"[SoluProt](https://loschmidt.chemi.muni.cz/soluprot/?page=download) 训练资料另有 {r['long']} 条长序列（正 {r['classes'].get('1',0)}、负 {r['classes'].get('0',0)}），[TargetTrack 生产阶段推定标签](https://academic.oup.com/bioinformatics/article/37/1/23/6070085)不能确认是相同实测终点，全部排除。")
    if not ns:
        lines.append("\n**NetSolP 标签不足**。可用长序列为 0，正负各 0。Brier、AUROC、AP 和区分能力变化均无法评价。短序列一致性与无标签的库内覆盖不计入准确性。")
    lines.append("\n温度单位为 °C。测试标签仅用于评价，未提交给推理程序，未用于调参、排序或筛选。")
