"""Recompute the gap plot, grid plot and selected numerical rows.
Usage: python -B check_figures.py Pleccative_Research
"""
from sys import argv
from pathlib import Path
import csv,math,re,json
from fractions import Fraction as F
from collections import Counter
from statistics import median
if not __debug__:raise RuntimeError("Enable assertions.")
base=Path(argv[1])
s=next((base/'manuscript').glob('*Integrated.tex')).read_text(encoding='utf-8')
tables=['']+re.findall(r'\\begin\{table\}(.*?)\\end\{table\}',s,re.S)
def data(name):
    with (base/'roots'/name).open(encoding='utf-8-sig',newline="") as f:return list(csv.DictReader(f))
obs=data('census/grid_counts.csv')
for label in ['left','right']:
    pts='--'.join('(%d,%s)'%(i,row[label+'_changes']) for i,row in enumerate(obs))
    assert pts in s
g=re.findall(r'\\draw\[(brick|pine),thick\] \((\d+),0\)--\(\2,(-?[\d.]+)\) node\[circle',s)
assert len(g)==33
roots=data("extremal/roots87.csv")
assert len(roots)==87
l=[F(r['lower_exact']) for r in roots];h=[F(r['upper_exact']) for r in roots]
assert all(a<=b and float(a)==float(b) for a,b in zip(l,h))
for ink,n,y in g:
    k=int(n)-1
    unit=math.ulp(float(l[k]))
    assert ('brick' if float(l[k])==float(l[k+1]) else 'pine')==ink
    for gap in [l[k+1]-h[k],h[k+1]-l[k]]:
        assert f'{math.log10(float(gap)/unit):.4f}'==y,(n,y,gap)
for row in (True,False):
    vals=[]
    for cell in range(8):
        q=[l[j] for j,r in enumerate(roots) if int(r['cell'])==cell]
        vals.append(len(q) if row else len(set(map(float,q))))
    assert '&'.join(map(str,vals+[sum(vals)])) in tables[55]
print('Figures 16 and 17, both grid traces, all 33 gap markers and Table 55 agree.')
z=data("extremal/firstzero.csv")
assert len(z)==39
for letter in 'fghi':
    a=[r for r in z if r['constant']==letter]
    modes={(r['mode_plus'],r['mode_minus'],r['extra_negative_tail'],r['loss']) for r in a}
    assert len(modes)==1
    plus,minus,tail,saving=modes.pop()
    n=[sum(r['before']==k for r in a) for k in ('121','122')]
    text='&%s&%s&$%s,%s$&'%(n[0],n[1],plus,minus)
    text+=('$('+tail+')$' if tail else 'none')+'&'+saving
    assert text in tables[27].replace('{','').replace('}','')
for old in ('121','122'):
    q=[r for r in z if r['before']==old]
    hist=Counter(int(r['upper']) for r in q)
    assert all(int(r['upper'])==min(int(old),int(r['joint'])-int(r['loss'])) for r in q)
    assert '&'.join(map(str,[old,hist[118],hist[119],hist[120],len(q)])) in tables[28]
a=data("extremal/finish119.csv")
assert len(a)==len({tuple(r[x] for x in 'abcdefghi') for r in a})==1223
assert max(int(r['upper']) for r in a)==119
for r in a:
    if not r['V1']:continue
    key=','.join(r[k] for k in 'abcdefghi')
    assert '$('+key+')$&'+'&'.join(r[k] for k in ['split_endpoint','V1','V2','V3']) in tables[30]
assert sum(bool(r['V1']) for r in a)==8
print('Tables 27-28 and 30, 39 prior deductions and all 1223 cyclic upper estimates agree.')
print('Counts by method',dict(Counter(r['method'] for r in a)))
log=base/'arithmetic/logs'
start=[v.split()[-1] for v in (log/'pool_startup.log').read_text(encoding='utf-8').splitlines() if ',' in v]
assert len(start)==6 and all(k in s for k in start)
assert (F(start[1])-F(start[2]),F(start[4])-F(start[5]))==(F('11.7'),F('144.1'))
n=json.loads((log/'native_bench.json').read_text(encoding='utf-8'))
calls=0
for r in n['sequential']:
    if r['backend'] in ('python','native') and r['strategy'] in ('left','tree'):
        assert len(r['samples_ms'])==7
        assert ('%.3f'%median(r['samples_ms'])) in s
        calls+=1
assert calls==4
print('The six startup figures, two differences and four seven-call medians match the records.')
