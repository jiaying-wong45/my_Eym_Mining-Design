"""Update only the offline run queue from native failures, identities and assay evidence."""
import csv,gzip,sys,collections,json,hashlib
from pathlib import Path
def stream(p):
    with (gzip.open if p.suffix=='.gz'else open)(p,'rt',encoding='utf-8-sig',newline='')as f:yield from csv.DictReader(f)
def write(file,data):
    with gzip.open(file,'wt',encoding='utf8',newline='')as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
def run(w):
    v=w/'resources/02-benchmark_v4/EnzLoop/benchmark_v4';z=v/'auxiliary/v4_auxiliary/structures'
    def key(r):return (r['dataset_id'],r['subtask'],r['sample_id'],r['sequence_hash'])
    ledger=collections.Counter((r['dataset_id'],r['evidence_grade'])for r in stream(v/'data/observations/REACTION_RECOVERY_LEDGER.csv'))
    notes={}
    def put(ds,m,case,reason,attempt,need):
        notes[ds+'_'+m]=dict(case=case,reason=reason,attempt=attempt,action=need)
    endpoints=json.loads((w/'review/endpoints.json').read_bytes())
    a,b=endpoints['A12'],endpoints['B02']
    put('A12','all','无对照',f"原表 {a['rows']} 行中 {a['flags']['X']} 行标记已观察，{a['flags']['']} 行空白，没有实验阴性或可比定量值。","核对 CATNIP 原始反应表和标记。","补同条件实测对照或定量标签，空白不能作为阴性。")
    put('B02','all','异终点',f"现有 {b['sequences']} 条测量是可溶性，未指定活性底物。",f"按完整序列核对作者两份附件，{b['linked']} 条能连接同研究转化率，不能证明属于同一底物任务。","仅在另行确认任务、底物和去重规则后评价转化率。")
    explain={
    'A05':('NaBr 溴化筛选没有逐条指明取代位置。','与 NaCl 分开核查作者 HTS 数据。','补与原测量逐条对应的溴化产物及位点。'),
    'A06':('NaCl 氯化筛选没有逐条指明取代位置。','与 NaBr 分开核查作者 HTS 数据。','补与原测量逐条对应的氯化产物及位点。'),
    'A09':('供体筛选没有唯一确定受体位点及产物异头构型。','单独核对原供体筛选及共底物。','补供体、受体、位点和立体构型的配对记录。'),
    'A10':('受体筛选未逐条给出糖基化位点和产物。','核对原受体结构和供体，未沿用 A09 映射。','补每条受体的实际产物和方向。'),
    'A11':('原始反应串两侧相同，不能确定产物。',f"逐条检查编号和分隔符，{endpoints['A11']['unchanged']}/{endpoints['A11']['source']} 条均为占位。",'补作者校正的有向反应和产物。'),
    'B01':('代理测量没有唯一的完整反应。',f"核对原始汇总值，仅 {endpoints['B01']['single_butyrate_mean_matches']}/{endpoints['B01']['n']} 条与单底物均值相等，数值相等不能证明测量身份。",'补原始测量到单一反应的对应表。'),
    'A14':('底物分类未指定测量对应的氧化产物。','核对 CYPstrate 分类及原始反应记录。','需要逐酶、逐底物的实测代谢产物和反应方向。'),
    'A15':('底物消耗比例无法区分产物。','分别核对两个 CYP 的原始反应性记录。','需要与相同测量关联的产物及方向。')}
    for ds,(why,attempt,need) in explain.items():
        n=ledger[ds,'PRODUCT_UNKNOWN'if ds in ('A14','A15')else 'AMBIGUOUS_REACTION']
        assert n>0
        for m in ['F02','F03']:
            put(ds,m,'缺明确产物' if ds in ('A14','A15')else '反应歧义',why,attempt+f' 已核对 {n} 组来源记录。',need+(' 还须核实天然酶、对应结构和口袋。'if m=='F03'else''))
    links=list(stream(w/'review/B03_join.csv.gz'))
    wt=collections.Counter(set((x['group'],x['sequence_hash'])for x in links if x['author_wt']=='True'))
    assert max(collections.Counter(g for g,k in wt).values())==1
    put('B03','F03','无合格组','4 组中各只有 1 条作者标为天然型的不同序列。','核对原始测量、天然酶编号、结构及口袋要求，未借用亲本打分。','同一查询需至少两条合规天然酶及各自结构、口袋和五种子输出。')
    if (w/'evidence/03_B03_F03.csv.gz').is_file():
        ok=[r for r in stream(w/'evidence/03_B03_F03.csv.gz') if r['prediction_status']=='OK']
        assert len(ok)==1
        put('B03','F03','组内不可比','仅有 1 条可用五种子均分，同组不能构成比较对。','区分亲本和变体。四组各有 1 条天然型序列，2 条结构不精确，1 条缺对应结构，仅 1 条通过全长匹配和口袋检查，已实推并参与融合。','同一查询需至少两条合规天然酶及各自结构、口袋和五种子输出。')
    parent=[r for r in stream(w/'benchmark1/B04.csv.gz')if r['EnzymeCAGE']]
    assert len(parent)==5 and len({r['sequence_hash'] for r in parent})==1
    put('B04','F03','无合格组','5 条亲本记录只对应一个序列，其中 4 条缺共反应物。','查原始实验编号、亲本身份与五种子输入，未转用亲本分。','同一实验需至少 5 条符合天然酶要求的不同序列及完整反应。')
    put('B04','F05','缺配对','V4 入口未支持 B04，已知两组配对分别为 4 条和 2 条。','核对入口、重复测量和同版复合物。当前队列 287 个不同输入键中仅 1 个有天然型结构，未发现同实验可追加的合格复合物。','需要同协议 B04 入口、至少 5 条同实验有效配对和不同标签。')
    base=w/'round01'
    assert base.exists()
    queue=list(stream(w/'queue.csv.gz'));ids={key(x)for x in queue}
    columns=['dekp_key','dlkcat_key','unikp_key','catpred_key','sequence_len']
    lab={key(x):tuple(x[k] for k in columns) for x in stream(v/'labels_v4/DEKP_v4_label_map.csv')if key(x)in ids}
    assert ids==set(lab)
    ez={r['prediction_key']:(r['structure_status'],r['skip_reason'])for r in stream(v/'model_inputs_v4/EZSpecificity_v4_pairs.csv')}
    err={}
    for ds in ('A02','A10','A14','A15','A05','A06','A08','B01','B03'):
        for parent in (z,z/'additional',z/ds,z/'halo'):
            f=parent/'docking_v4/reports'/ds/'failed_tasks.csv'
            if not f.is_file():continue
            for r in stream(f):
                err[ds,r['prediction_key']]='autogrid4' if 'autogrid4' in r['error']else r['stage']
    evidence={}
    for f in sorted((w/'evidence').glob('*.csv.gz')):
        for r in stream(f):
            identity=(key(r),r['model'])
            assert identity not in evidence
            evidence[identity]=(r['prediction_key'],r['prediction_status'],r['error_code'],'evidence/'+f.name,r['source'])
    b03={key(r):r for r in links}
    rawfail={r['prediction_key']:r['error_code']for r in stream(v/'server_predictions_v4/DLKcat/kcat.csv')if r['prediction_status']!='OK'}
    for x in queue:
        d,m=x['dataset_id'],x['method'];code=key(x);dk,dl,uk,cp,length=lab[code]
        rec=evidence.get((code,x['model']))
        if rec:
            k,status,error,path,src=rec
            x.update(input_key=k,status=status,artifact=path,reason=error,version=x['version']+'/'+src)
            if status=='OK':continue
        x['status']='blocked'
        if m in ('F02','F03'):
            if d=='B03':x['input_key']=b03[code]['prediction_key'] if m=='F02'else ''
            x['reason']=notes[d+'_'+m]['case']
            if m=='F03'and d=='B03':
                t=b03[code]
                x['reason']='NOT_WILD_TYPE'if t['author_wt']!='True'else ('MISSING_WT_STRUCTURE' if t['group']=='16'else 'NO_EXACT_WT_STRUCTURE')
        elif m=='F05':
            x['input_key']=dk
            status,skip=ez.get(dk,('NO_PAIR',''))
            x['reason']=skip or err.get((d,dk)) or x['reason'] or ('NO_B04_ROUTE'if d=='B04' else ('NO_VERIFIED_COMPLEX' if status.startswith('READY')else status))
            x['version']='AB-484f6dff/V4/EZSpecificity-v2'
        elif m=='F08':
            x['input_key']=dk
            x['reason']=x['reason']or ('NO_EXACT_FULL_CHAIN'if dk else 'NO_V4_PAIR')
        elif m=='F06':
            x['input_key']=x['input_key']or dl
            x['reason']=x['reason']or rawfail.get(dl)or 'NO_V4_PAIR'
        elif m in ('F07','F09'):
            x['input_key']=x['input_key']or (uk if m=='F07'else cp)
            x['reason']=x['reason']or 'NO_V4_PAIR'
    def counts(d,m):
        unique={(x['group'],x['sequence_hash']):x['reason'] for x in queue if x['dataset_id']==d and x['method']==m and x['reason']}
        return collections.Counter(unique.values())
    for d in ('A14','A15'):
        c=counts(d,'F05');n=c['autogrid4'];assert n>0
        put(d,'F05','缺复合物',f'{sum(c.values())} 个位置缺合格复合物，其中 {n} 个对应 AutoGrid 失败。','逐键核对受体、配体、错误日志及原版依赖，未找到相同二进制的完整环境。','恢复原版 AutoGrid、AutoDock-GPU 和 Meeko 环境，按原清单重建失败配对。')
    put('B03','F05','组内不可比','原有分数只有一条，不能形成比较对。','回连补测归档的 12 个有效输出，均未命中待补位置。','需要同组其他候选自身的复合物和 v2 分数。')
    for ds in ['A05','A06','A15']:
        put(ds,'F08','组内不可比','已有分数未构成标签不同的同组候选对。','逐键核对原始底物和完整结构链。','补足同一查询缺失条目的精确全长结构和原版预测。')
    for x in queue:
        if x['dataset_id']=='B04' and x['group']=='79' and x['status']=='blocked':
            x['reason']='NO_SINGLE_SUBSTRATE_OR_SIGNED_REACTION'
    for x in queue:assert x['status']in ('OK','blocked') and (x['reason']or x['artifact'])
    write(w/'review/queue.csv.gz',queue)
    for d in sorted({x['dataset_id']for x in queue}):
        for m in ('F05','F08','F06','F07','F09'):
            c=counts(d,m)
            if c:print(d,m,dict(c))
    (w/'review/issues_input.json').write_text(json.dumps(notes,ensure_ascii=False,indent=2),encoding='utf8')
if __name__=='__main__':run(Path(sys.argv[1]).resolve())
