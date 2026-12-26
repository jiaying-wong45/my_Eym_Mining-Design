"""Stand-alone interactive development results, with a static fallback."""
from core import *
from html import escape
import sys
kinds=['随机筛选']+['单模型']*7+['平均分数融合','固定权重融合','排名融合','监督融合','学习排序','条件化融合','分层融合','可靠性证据融合']
def method_name(i):
    return names[i]+('（Ours）' if F[i]=='F18' else '')
def render(root):
    cells=pd.read_csv(root/'cells.csv')
    full=cells.pivot(index="method",columns="dataset",values="value").reindex(index=F,columns=DS)
    labels=cells.pivot(index="method",columns="dataset",values="status").reindex(index=F,columns=DS)
    for c in DS:
        full[c]=[f"{v:.5f}" if pd.notna(v) else status for v,status in zip(full[c],labels[c])]
    full.insert(0,'需拟合',['是' if i>=11 else '否' for i in range(len(F))])
    full.insert(0,'类型',kinds)
    full.insert(0,'方法',[m+" · "+method_name(i) for i,m in enumerate(F)])
    full.to_csv(root/'EnzyMind_Table3_D.csv',index=False,encoding='utf-8-sig')
    a=cells.set_index(['method','dataset'])
    issues=pd.read_csv(root/'issues.csv').set_index(['method','dataset'])
    per=pd.read_csv(root/'sensitivity.csv').set_index('dataset')
    num=int(cells.value.count())
    from diagnose import run_context
    ref=pd.read_csv(run_context(root)/'baseline_cells.csv').set_index(['method','dataset'])
    gained=set(a.index[a.value.notna() & ref.value.reindex(a.index).isna()])
    problem=320-num
    means=per[['RRF','count_only','mean_rrf','F18','F12','F16']].mean()
    css="""
:root{--navy:#19334b;--ink:#1f364c;--muted:#536e7a;--teal:#006f66;--line:#d8e3e6}
*{box-sizing:border-box}body{margin:0;background:#f3f6f7;color:var(--ink);font:14px/1.55 system-ui,"Microsoft Yahei",sans-serif;font-variant-numeric:tabular-nums}
main{max-width:1980px;margin:auto;padding:26px 2.6vw 42px}h1,h2,p{margin:0}h1{font-size:28px;letter-spacing:-.6px}h2{font-size:17px}p{color:var(--muted);margin:7px 0 13px}
header,.line{display:flex;align-items:center;justify-content:space-between;flex-wrap:wrap;gap:10px}.logo{font-size:12px;color:var(--teal);font-weight:750;letter-spacing:2px}
.num{font-size:26px;color:var(--navy);font-weight:650;margin-right:6px}.kpis{display:flex;gap:25px;flex-wrap:wrap}
section{background:white;border:1px solid var(--line);border-radius:9px;padding:16px;margin:14px 0}
nav{display:flex;gap:5px;flex-wrap:wrap}button,a{font:inherit;cursor:pointer;color:#21575d;text-decoration:none;border:1px solid #cbdcdd;border-radius:5px;background:#fff;padding:5px 12px}button:hover,button.on{background:#125b56;border-color:#125b56;color:white}
.scroll{overflow:auto;max-height:68vh;overscroll-behavior-x:contain;border:1px solid var(--line)}
table{width:100%;border-spacing:0;font-size:13px;text-align:center;white-space:nowrap}
th,td{padding:7px 9px;min-width:78px;border-bottom:1px solid #e6ecef;border-right:1px solid #fff}
th{background:var(--navy);color:white;position:sticky;top:0;z-index:2;font-weight:550}
td:first-child,th:first-child{text-align:left;position:sticky;left:0;z-index:1;min-width:205px;background:#f4f8f9;font-weight:560}
th:first-child{z-index:3;background:var(--navy)}td:first-child b{min-width:39px;display:inline-block;color:#34756e}small{display:block;font-size:11px;letter-spacing:.2px;line-height:1.5;font-weight:400}
th small{color:#c0d9db}td small{color:#4e6f77}td.v{background:#e8f4f1;color:#0d574f}td.weak{background:#fff1d9;color:#8b4c0d}
.fresh{border-top:3px solid #166aaf}.fresh small{font-weight:650}td.none{background:#f3f4f6;color:#687787;font-size:12px}td.stop{background:#f4eaf0;color:#824762;font-size:12px}
#grid td[data-title]{cursor:pointer}#grid td:nth-child(20){border-left:2px solid #a7b9c4}.rule td{border-top:2px solid #b8c9d1}td.chosen,td:focus{outline:2px inset #007e78;outline-offset:-2px}
tr:hover td{box-shadow:inset 0 -1px #8bb8bb}#grid td:hover{background:#d5ebef}
#info{border-left:3px solid #24877d;margin:10px 0 0;padding:7px 13px;background:#f5f9fa;min-height:56px;line-height:1.65}
#info b{margin-right:9px}.help{font-size:12.5px;color:#466375}.stress{font-weight:650;color:#8a4715}.wide{max-height:48vh}.wide td{white-space:normal;min-width:102px}.wide td:first-child{min-width:95px}
#i td:nth-last-child(-n+2){text-align:left;min-width:240px}#i td:nth-child(2){min-width:165px}
footer{font-size:12px;color:var(--muted)}details{padding:6px 0}summary{font-weight:620;cursor:pointer}.sum td{background:#dbefed!important;font-weight:700}
@media(max-width:700px){main{padding:14px 8px}section{padding:9px}td:first-child,th:first-child{min-width:122px;max-width:130px;white-space:normal;line-height:1.3}h1{font-size:22px}.kpis{gap:12px}.num{font-size:21px}td,th{min-width:73px;padding:6px}button,a{font-size:13px;padding:4px 8px}}
@media print{main{padding:0}.scroll{max-height:none;overflow:visible}body{background:#fff}td,th,small{font-size:7px!important;min-width:0;padding:4px 2px}td:first-child,th:first-child{min-width:100px}#info,nav{display:none}section{break-inside:avoid} @page{size:A3 landscape}}
"""
    text=f"""<!doctype html><html lang="zh-CN"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>EnzyMind 表 3 · D 方案</title><style>{css}</style></head><body><main>
<header><div><div class="logo">ENZYMIND　/　TABLE 03　 ·　D</div><h1>酶候选排序　离线评测</h1></div><div class="kpis"><div><span class="num">{num}</span>有值 / 320 格</div><div><span class="num">{problem}</span>格未计分</div><div><span class="num">{len(gained)}</span>本轮新增</div></div></header>
<p>D 方案 v2 · 本轮实推与归档补分　·　单模型用各自可比较的候选，融合按候选使用实际可用模型。每个查询先算成对排序正确率，再对查询等权平均。越高越好，F01 为随机解析期望。</p>
<section><div class="line"><h2>16 种方法 × 20 个数据集</h2><nav><button class="on" data-v="score">得分和覆盖率</button><button data-v="sample">候选数</button><button data-v="query">查询数</button><button data-v="pair">有效候选对</button><a href="#issue">问题记录</a></nav></div>
<p class="help">每列标题下为合格候选数。点击单元格查看分母与状态。蓝线和“新增”表示本轮首次计分。橙色表示候选覆盖低于 10%。不同分母不能直接比较名次。</p>
<div class="scroll"><table id="grid"><thead><tr><th>方法</th><th>类型</th><th>需拟合</th>"""
    for ds in DS:
        n=a.loc[('F01',ds),'N']
        text+=f'<th>{ds}<small>{n:,}</small></th>' if n else f'<th>{ds}<small>—</small></th>'
    text+='</tr></thead><tbody>'
    for ix,(method,nm) in enumerate(zip(F,names)):
        h=('需拟合' if ix>=11 else '无需拟合')
        text+=('<tr class="rule">' if ix in (8,11) else '<tr>')+f'<td title="{h}"><b>{method}</b>{escape(method_name(ix))}</td><td>{kinds[ix]}</td><td>{"是" if ix>=11 else "否"}</td>'
        for ds in DS:
            r=a.loc[(method,ds)]
            k=f'{method} {nm} · {ds}'
            if pd.notna(r.value):
                cssclass='weak' if r.coverage<.10 else 'v'
                cap=f'{r.coverage:.1%}' if r.n<r.N else '100%'
                if r.n<r.N and cap=='100.0%':cap='>99.9%'
                extra=('　其中仅有一个模型给分的候选占 '+f'{int(r.solo):,}/{int(r.n):,}。' if ix>=8 else '')
                if ix==0:extra='　随机基线采用解析期望。'
                detail=f'得分 {r.value:.6f}　候选 {r.n:,}/{r.N:,}（{r.coverage:.2%}）　查询 {r.q:,}/{r.Q:,}　比较对 {r.pairs:,}。'+extra
                tag=''
                old=ref.loc[(method,ds)]
                if (method,ds) in gained:
                    tag='新增 · ';cssclass+=' fresh';detail+=' 本轮新增，基线为'+old.status+'。'
                elif old.n!=r.n:
                    detail+=f' 基线候选 {old.n:,}/{old.N:,}，查询 {old.q:,}/{old.Q:,}。'
                if r.coverage<0.10:detail+=' 低覆盖，谨慎解释。'
                if ix in range(1,8):detail+=f' 有真实分数 {r.n_available:,} 条，恒分查询 {r.constant_queries:,} 个。'
                show=f'{r.value:.5f}<small>{tag}{cap}</small>'
                text+=f'<td tabindex="0" class="{cssclass}" data-sample="{r.n:,}/{r.N:,}" data-query="{r.q:,}/{r.Q:,}" data-pair="{r.pairs:,}" '
            else:
                issue=issues.loc[(method,ds)]
                cssclass="stop" if ds in SKIP else "none"
                detail=f'{r.status}　候选 {r.n:,}/{r.N:,}　查询 {r.q:,}/{r.Q:,}　比较对 {r.pairs:,}。有分 {r.n_available:,} 条。{issue.reason} {issue.attempt} {issue.action}'
                show=issue['status']
                text+=f'<td tabindex="0" class="{cssclass}" '
            text+=f'data-id="{method}-{ds}" data-title="{escape(k)}" title="{escape(detail)}">{show}</td>'
        text+='</tr>'
    text+='</tbody></table></div><div id="info" aria-live="polite">单击任一格查看计算范围或无法计分的原因。小样本结果仅供检查。</div></section>'
    text+=f"""<section><h2>融合方法的同池对照</h2>
<p>F13 将已有模型的倒数名次相加。分数来源越多，累加项越多。为检查这种影响，另算两个对照，分别只按分数个数排序、按有效模型数取倒数名次均值。主表仍保留标准 F13。</p>
<div class="scroll wide"><table><thead><tr><th>数据集</th><th>候选</th><th>仅一模型</th><th>F13 RRF</th><th>只看模型数</th><th>RRF 取均值</th><th>F12 固定</th><th>F16 门控</th><th>F18 可靠性</th></tr></thead><tbody>"""
    for ds,row in [('等权平均',means),*per.iterrows()]:
        summ=ds=='等权平均'
        text+=('<tr class="sum">' if summ else '<tr>')+f'<td>{ds}</td>'+('<td>—</td><td>—</td>' if summ else f'<td>{int(row.n):,}</td><td>{int(row.solo):,}</td>')
        for col in ['RRF','count_only','mean_rrf','F12','F16','F18']:text+=f'<td>{row[col]:.4f}</td>'
        text+='</tr>'
    text+='</tbody></table></div><p class="help">A15 只含两种 CYP 的相对表现。B04 的“仅一模型”位置不支持多模型互补结论。指标按数据集等权，不以候选数加权。</p></section>'
    text+='<section id="issue"><h2>未计分项目与后续处理</h2><p>无对照、终点不同和组内不可比不填成 0。单元格提示与本轮问题清单使用相同的核验记录。</p><div class="scroll wide"><table id="i"><thead><tr><th>列</th><th>方法</th><th>状态</th><th>原因</th><th>处理</th></tr></thead><tbody>'
    for idx,row in issues.reset_index().groupby(["case","reason","attempt","action"],sort=False):
        ds='、'.join(row.dataset.unique());meth='全部 16 行' if len(row.method.unique())==16 else '、'.join(row.method.unique())
        text+=f'<tr><td>{ds}</td><td>{meth}</td><td>{idx[0]}</td><td>{escape(idx[1])} {escape(idx[2])}</td><td>{escape(idx[3])}</td></tr>'
    text+='</tbody></table></div><p class="help">相同原因合并展示。逐格详情见主表或 issues.csv。</p></section>'
    text+='<footer>EnzyMind 484f6dff · 2026-12-18 基线与 V4 增量 · 按数据集留出并剔除目标完整池的同序列记录。只在训练时对大查询抽样。评测使用全部标签不等候选对。A13 仅取 amine / carbonyl 分屏，A07 使用连续值。基模型训练样本重叠不明。本表未更改线上推荐。</footer></main>'
    text+="""
<script>
const cells=[...document.querySelectorAll('#grid td[data-title]')],msg=document.getElementById('info');
function selectCell(el){cells.forEach(c=>c.classList.remove('chosen'));el.classList.add('chosen');const t=document.createElement('b');t.textContent=el.dataset.title;msg.replaceChildren(t,document.createTextNode('　'+el.title))}
cells.forEach(el=>{el.dataset.score=el.innerHTML;el.addEventListener('click',()=>selectCell(el));el.addEventListener('focus',()=>selectCell(el));});
document.querySelectorAll('[data-v]').forEach(el=>el.onclick=()=>{document.querySelectorAll('[data-v]').forEach(b=>b.classList.toggle('on',b===el));const view=el.dataset.v;cells.forEach(c=>{if(c.dataset[view]!==undefined)c.innerHTML=c.dataset[view]})});
</script></body></html>"""
    (root/'EnzyMind_Table3_D.html').write_text(text,encoding='utf8')
if __name__=="__main__":render(Path(sys.argv[1]))

