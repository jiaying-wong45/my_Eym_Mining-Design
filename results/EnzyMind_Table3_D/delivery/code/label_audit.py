"""Review label scope, separately from the untouched D v2 estimand."""
import sys,hashlib,json,io,csv,zipfile,statistics,collections
from pathlib import Path
from table3_ez import rows,save,h
def audit(w,project):
    import openpyxl
    ab=w/'EnzyMind-main/results/benchmark1'
    frozen=rows(ab/'B02.csv.gz')
    assert len(frozen)==93 and all(r['subtask']=='solubility' for r in frozen)
    index={r['sample_id'].split(':')[-1]:r for r in frozen}
    assert len(index)==93
    refs={}
    with zipfile.ZipFile(project/'output/测试集.zip')as z:
        def fetch(ds,suf):
            names=[k for k in z.namelist()if k.startswith(ds+'_') and k.endswith(suf)]
            assert len(names)==1
            data=z.read(names[0])
            refs[names[0]]=hashlib.sha256(data).hexdigest()
            return data
        def sheet(suffix):
            wb=openpyxl.load_workbook(io.BytesIO(fetch('B02',suffix)),read_only=True,data_only=True)
            it=wb.active.values;headers=next(it)
            t=[dict(zip(headers,r)) for r in it];wb.close()
            return t
        ssn=sheet('oc9b00835_si_005.xlsx')
        assays=sheet('oc9b00835_si_004.xlsx')
        same={}
        for i,r in enumerate(ssn,2):
            key=r['fdh_id']
            if key not in index:continue
            assert key not in same and h(r['sequence'],20)==index[key]['sequence_hash']
            same[key]=(index[key],i)
        assert same.keys()==index.keys()
        matches=[];active=set();pairs=collections.defaultdict(list)
        for i,r in enumerate(assays,2):
            key=r['fdh_id']
            if key not in same:continue
            a,ssn_row=same[key]
            active.add(key);pairs[r['halide'],r['substrate'],key].append(float(r['conversion']))
            matches.append(dict(sample_id=a['sample_id'],sequence_hash=a['sequence_hash'],ssn_row=ssn_row,activity_row=i,fdh_id=key,halide=r['halide'],substrate=r['substrate'],endpoint='conversion',use_in_D='no'))
        groups=collections.defaultdict(list)
        for (salt,sub,key),measure in pairs.items():groups[salt,sub].append(statistics.mean(measure))
        comparable=sum(len(x)>1 and max(x)>min(x)for x in groups.values())
        save(w/'review'/'B02_linkage.csv.gz',matches)
        t=fetch('A12','/reaction_table.csv')
        cats=list(csv.DictReader(io.StringIO(t.decode('utf-8-sig'))))
        assert not any('kcat' in k.lower() or 'activity' in k.lower() for k in cats[0])
        controls=collections.Counter(x['Observed']for x in cats)
        halo=list(csv.DictReader(io.StringIO(fetch('A11','/reactions.csv').decode('utf-8-sig'))))
        identity=sum(x['reactions'].split('>>')[0]==x['reactions'].split('>>')[-1] for x in halo)
        avg=fetch('B01','/PpEST_collated_activity_mean.csv')
        avg={r['accession']:r for r in csv.DictReader(l for l in avg.decode('utf-8-sig').splitlines()if not l.startswith('#'))}
        b01=rows(ab/'B01.csv.gz')
        matched=sum(abs(float(x['label_continuous'])-float(avg[x['sample_id'].split(':')[2]]['butyrate'] or 'nan'))<1e-7 for x in b01)
    control={'sources':refs,'A12':dict(rows=len(cats),flags=dict(controls),unreported_is_negative=False),
             'B02':dict(sequences=len(index),linked=len(active),assays=len(matches),unique_pairs=len(pairs),queries=len(groups),potential_comparisons_with_replicate_means=comparable,
                        extra_cells_D=0,upper_bound_in_separate_protocol=16,
                        note='同研究、同序列的转化率记录。原可溶性任务无指定底物。同底物同卤盐、重复测量按均值仅估算可比组数，尚未引入标签。与 A05/A06 同源，须防止重复评价。'),
             'A11':dict(source=len(halo),unchanged=identity),'B01':dict(n=len(b01),single_butyrate_mean_matches=matched)}
    (w/'review'/'endpoints.json').write_text(json.dumps(control,ensure_ascii=False,indent=2),encoding='utf8')
    print({k:v for k,v in control.items()if k!='sources'})
if __name__=='__main__':
    w=Path(sys.argv[1]).resolve()
    audit(w,w.parents[2])
