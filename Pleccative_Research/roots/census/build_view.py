"""Turn exact certificates into an offline explorer. Requires no web server."""
from fractions import Fraction as Q
from pathlib import Path
from collections import Counter
import json
from solver import *

here=Path(__file__).resolve().parent
data=json.loads((here/'octic.json').read_text())
bins=[50,100,500,1000,2000,10000,100000,1000000,10000000]
flat=[x for x in data['events'] if x['kind']=='zero']
assert all(p.is_irreducible for p in signed_forms(W))

def enrich(t,rows):
    seg=[]
    changes=[0 for n in bins]
    last=[None]*len(bins)
    l=Q(0)
    for r in rows+[None]:
        h=Q(r['L']) if r else Q(6)
        assert l<h
        v=(h+l)/2
        pts=terms(W,v,v)[0]
        if t is None:
            p=[sum(pts[j::3]) for j in range(3)]
            assert p.count(max(p))==1
            color=p.index(max(p))
        else:
            color,y=evaltree(t,tuple(zip(C,pts)))
            assert y>0
        if seg: assert color!=seg[-1]
        seg.append(color)
        for j,n in enumerate(bins):
            first=l*n//6+1 if l else 0
            final=h*n//6
            if r:
                assert h*n//6==Q(r["H"])*n//6 and h*n%6
            if first<=final:
                if last[j] is not None and color!=last[j]: changes[j]+=1
                last[j]=color
        if r:l=Q(r['H'])
    return [seg,changes]
data['bins']=bins
data['flat_curve']=enrich(None,flat)
data['curves']=[enrich(t,[data['candidates'][j] for j in ids]) for t,ids in zip(data['trees'],data['tree_hits'])]
print("Flat, right and left counts",data['flat_curve'][1],data['curves'][0][1],data['curves'][-1][1])
for j in range(len(bins)):
    print(bins[j],sum(s[1][j]==len(t) for s,t in zip(data['curves'],data['tree_hits'])),sum(s[1][j] for s in data['curves']))
for name in ['max_example','min_example']:
    d=data[name]
    d['curve']=enrich(d['tree'],[data['candidates'][j] for j in d['ids']])
text=(here/'template.html').read_text(encoding='utf-8').replace('___DATA___',json.dumps(data,separators=(',',':')))
(here/'Pleccative_Root_Explorer.html').write_text(text,encoding='utf-8')
