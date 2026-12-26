"""Check all tooltip text and trace-derived denominators in the offline HTML."""
from html.parser import HTMLParser
from pathlib import Path
from collections import Counter
import csv,sys,gzip,math
class Grid(HTMLParser):
    def __init__(self):
        super().__init__();self.cells={};self.active=None
    def handle_starttag(self,tag,attrs):
        d=dict(attrs)
        if tag=='td'and 'data-id'in d:
            self.active=d['data-id'];assert self.active not in self.cells
            self.cells[self.active]=(d,[])
    def handle_data(self,x):
        if self.active:self.cells[self.active][1].append(x)
    def handle_endtag(self,tag):
        if tag=='td':self.active=None
def read(p):
    with (gzip.open if p.suffix=='.gz'else open)(p,'rt',encoding='utf-8-sig')as s:yield from csv.DictReader(s)
def verify(root):
    page=Grid();page.feed((root/'EnzyMind_Table3_D.html').read_text(encoding='utf8'))
    assert len(page.cells)==320
    issues={(r['method'],r['dataset']):r for r in read(root/'issues.csv')}
    delta={(r['method'],r['dataset']):r for r in read(root/'delta.csv')}
    assert (root/'EnzyMind_Table3_D.csv').read_bytes()[:3]==b'\xef\xbb\xbf'
    active=Counter()
    for r in read(root/'cells.csv'):
        k=(r['method'],r['dataset']);attrs,caption=page.cells['-'.join(k)]
        assert ('fresh'in attrs['class'])==(delta[k]['added']=='True')
        assert ('weak'in attrs['class'])==(bool(r['value'])and float(r['coverage'])<0.1)
        for num,den in [('n','N'),('q','Q')]:
            assert f'{int(r[num]):,}/{int(r[den]):,}'in attrs['title']
        assert f"比较对 {int(r['pairs']):,}。"in attrs['title']
        if r['value']:
            assert caption[0]==f"{float(r['value']):.5f}"
            active['numeric']+=1
        else:
            assert caption[0]==r['status']
            for item in ['reason','attempt','action']:assert issues[k][item]in attrs['title']
            active['missing']+=1
        for x in ['fresh','weak']:active[x]+=int(x in attrs['class'])
    b=list(read(root/'B04_trace.csv.gz'))
    assert sum(int(r['n_models'])!=r['model_mask'].count('1')for r in b)==0
    multi=sum(int(r['n_models'])>=2 for r in b)
    print('Grid',dict(active),'B04',len(b),multi,len(b)-multi,'none',5754-len(b))
if __name__=='__main__':verify(Path(sys.argv[1]))
