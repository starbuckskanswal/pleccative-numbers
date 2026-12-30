"""Check the signed formula, the turn criterion and the optimal block count."""
from itertools import product
from plec_index import ZERO, BlockIndex
from check import slow
from collections import Counter

def verify(w):
    n=len(w)
    # Observe failure of the literal signed formula on each [l,r).
    ok=[[True]*(n+1) for _ in range(n+1)]
    for l in range(n):
        prev=ray=None
        z=0
        real=ZERO
        for t in range(l,n):
            r,x=w[t]
            if ray!=r:
                prev,ray=ray,r
                z=-z
            z+=x
            candidate=(r,z) if z>0 else ((prev,-z) if z<0 else ZERO)
            real=slow(real,(r,x))
            ok[l][t+1]=candidate==real
    # Valid iff the formula succeeds on EVERY contained interval.
    for d in range(2,n+1):
        for l in range(n+1-d):
            r=l+d
            ok[l][r]=ok[l][r] and ok[l+1][r] and ok[l][r-1]
    opt=[0]
    for b in range(1,n+1):
        opt.append(1+min(opt[a] for a in range(b) if ok[a][b]))
    table=BlockIndex(w)
    assert len(table.blocks)==opt[-1],(w,table.breaks,opt)
    for a,b,_ in table.blocks:
        assert ok[a][b] and (b==n or not ok[a][b+1]),(w,a,b)
    totals=[]
    for i,(s,x) in enumerate(w):
        if not i or w[i-1][0]!=s:totals.append(0)
        totals[-1]+=x
    return Counter(words=1,valid=int(ok[0][n]),
                   valid_with_drop=int(ok[0][n] and totals!=sorted(totals)))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    counts=verify([])
    for n in range(1,7):
        for a in (1,2):
            for tail in product(list(product('ABC',(1,2))),repeat=n-1):
                counts.update(verify([('A',a),*tail]))
    print('Turn criterion versus direct intervals and optimal partitions',dict(counts))
