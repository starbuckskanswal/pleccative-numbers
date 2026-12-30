"""Repeat the exhaustive screen at cutoff 119. Run with Python assertions."""
import json
from collections import Counter
from functools import lru_cache
from pathlib import Path
import upper,grouped
from crossing import (RANGE,CODES,comb_code,prepare,adjusted,
                      upper_matrix,exceptional)
from extra119 import small
LIMIT=119

def analyze(t,rows,extra):
    choices=sorted(grouped.local_choices(t),key=len,reverse=True)
    code=comb_code(t)
    tables=[]
    for ch in choices:
        eq=[(w,J,{0:0,2:4,3:7}[len(J)]) for J,W in grouped.plan(rows,ch).items() for w in W]
        tables.append(prepare(eq))
    E=upper_matrix(rows)
    result=Counter()
    @lru_cache(None)
    def best(i,mask):
        if not mask:return 0
        return max(E[i][j]+best(j,mask^(1<<j)) for j in RANGE if mask>>j&1)
    raw=max(best(i,511^(1<<i)) for i in RANGE)
    def walk(p,mask,v):
        i=p[-1]
        if v+best(i,mask)<=LIMIT:return
        if mask==0:
            if p[0]>p[-1]:return
            result['orders']+=1
            s=adjusted(p,tables[0])
            if s<=LIMIT:result['first']+=1
            elif any(adjusted(p,q)<=LIMIT for q in tables[1:]):
                result['other']+=1
            else:
                if code is None or code!=CODES.get(len(rows)):
                    v=small(t,rows,p)
                    assert v<=LIMIT,(t,p,v)
                    extra.append([len(rows),t,p,v])
                    result['extra']+=1
                    return
                result['joint']+=1
            return
        bits=mask
        while bits:
            step=bits&-bits
            j=step.bit_length()-1
            walk(p+[j],mask^step,v+E[i][j])
            bits^=step
    if raw>LIMIT:
        if not tables:tables=[prepare(exceptional(t,rows))]
        for i in RANGE:walk([i],511^(1<<i),0)
    best.cache_clear()
    return raw,result

def compute():
    extra=[]
    stats={}
    count=0
    for tree in grouped.shapes():
        count+=1
        words=[s for s,_,ok in upper.expand(tree) if ok]
        n=len(words)
        if n<19:continue
        rec=stats.setdefault(n,dict(trees=0,raw=0,selected=0,orders=0,first=0,other=0,joint=0,extra=0))
        rec['trees']+=1
        raw,counts=analyze(tree,words,extra)
        rec['raw']=max(rec['raw'],raw)
        rec['selected']+=int(raw>LIMIT)
        for k,v in counts.items():rec[k]+=v
    assert count==232947
    hist=json.loads(Path(__file__).with_name('upper.json').read_text())[-1]['frequencies']
    assert {int(k):v for k,v in hist.items() if int(k)>=19}=={k:v['trees'] for k,v in stats.items()}
    assert all(x['orders']==x['first']+x['other']+x['joint']+x['extra'] for x in stats.values())
    assert len(extra)==204
    return dict(cutoff=LIMIT,summary=dict(sorted(stats.items())),extra=extra)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    print(json.dumps(compute(),indent=2))
