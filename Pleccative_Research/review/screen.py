"""Flat truth tables for signed orientations, followed by all 9!/2 path tests.
No local score pruning. Only the first, raw part of the 119 screen is tested here.
"""
from collections import Counter,defaultdict
from functools import cache
from itertools import permutations
import numpy as np
R=range(9)
U=(1<<512)-1
columns=[sum(1<<j for j in range(512) if (j>>i)&1) for i in R]
opposite=[tuple(j for j in range(6) if j//3!=i//3 and i%3!=j%3) for i in range(6)]
def glue(a,b):
    # Six masks, one per allowed signed ray, signs first + then -.
    c=[]
    cancel=0
    for k,(i,j) in enumerate(opposite):
        x=(a[k]&(b[i]|b[j])) | (b[k]&(a[i]|a[j]))
        cancel |= x
        c.append(x|(a[k]&b[k]))
    return tuple(c),cancel

def nodes(size,start):
    if size==1:
        for i in range(3):
            v=[0]*6
            v[i]=columns[start]
            v[i+3]=columns[start]^U
            yield tuple(v),0
        return
    for m in range(1,size//2+1):
        L,R=small(m,start),small(size-m,start+m)
        # Equal sizes use the same tree order independently of bit coordinates.
        for i,a in enumerate(L):
            for j in range(i if size==2*m else 0,len(R)):
                yield glue(a,R[j])
@cache
def small(m,i):
    return [v for v,_ in nodes(m,i)]

def distances(b):
    return tuple(((columns[i]^columns[j])&b).bit_count()//2 for i in R for j in R)

def mst(d):
    seen={0}
    w=0
    while len(seen)<9:
        cost,j=max((d[i*9+j],j) for i in seen for j in R if j not in seen)
        w+=cost
        seen.add(j)
    return w

def raw():
    mats=Counter()
    for n in range(2,10):
        dist=Counter()
        for state,b in nodes(n,0):
            m=b.bit_count()>>(10-n)
            dist[m]+=1
            if n==9 and m>=19:
                mats[m,distances(b)]+=1
        print("n, trees, maximum signed words",n,sum(dist.values()),max(dist))
        assert sum(dist.values())==[6,18,75,333,1620,8208,43188,232947][n-2]
        assert max(dist)==[1,2,3,5,8,13,21,34][n-2]
    small.cache_clear()
    paths=np.array([p for p in permutations(R) if p[0]<p[-1]],dtype=np.uint8)
    assert len(paths)==181440
    edges=(paths[:,:-1]*9+paths[:,1:]).T.copy()
    # Sum in 16 bits. Reuse a calculation only for identical distance matrices.
    rows=defaultdict(Counter)
    for (m,d),mult in mats.items():
        weights=np.asarray(d,dtype=np.uint16)
        w=sum(weights[e] for e in edges)
        r=rows[m]
        r["trees"]+=mult
        r["raw"]=max(r["raw"],int(w.max()))
        r["mst"]=max(r["mst"],mst(d))
        for t in (119,120,124,131):
            k=int((w>t).sum())
            r[t]+=mult*k
            r[-t]+=mult*(k>0)
    print("N, trees, max path, max spanning tree, selected at 119, orders >119, >120, >124, >131")
    for m,r in sorted(rows.items()):
        print(m,*[r[i] for i in ("trees","raw","mst",-119,119,120,124,131)])
    print("Total trees, selected, above thresholds (119,120,124,131)")
    totals=[sum(r[i] for r in rows.values()) for i in ("trees",-119,119,120,124,131)]
    print(*totals)
    assert totals[:4]==[1452,990,19896828,18280515] and totals[-1]==6920673
    assert totals[4]==12995817
    assert [rows[27][k] for k in ("trees","raw","mst")]==[36,163,165]
    return rows

def last_rows():
    powers=[(1,4,8,2,3,0,5,6,7),(1,4,8,2,3,0,6,5,7),
            (1,4,8,3,2,0,5,6,7),(1,6,8,5,2,0,3,4,7),
            (1,7,8,3,4,0,5,6,2),(1,7,8,4,3,0,6,5,2),
            (2,5,8,4,3,0,6,1,7),(3,6,8,5,4,0,1,2,7)]
    expected=[[3,3,3],[5,3,3],[5,5,5],[5,3,5],[3,5,1],[3,3,3],[5,3,7],[7,5,7]]
    for row,order in enumerate(powers):
        polys=[]
        counts=[]
        for h,i in ((-1,-1),(-1,1),(1,-1)):
            v=[-1,1,1,-1,1,-1,1,h,i]
            p=[v[order.index(j)] for j in R]
            polys.append(p)
            counts.append(sum(u!=v for u,v in zip(p,p[1:])))
        assert counts==expected[row]
        if min(counts)>3:
            q=polys[2 if row==2 else 1]
            for op in ((2,) if row==2 else (4,1,0)):
                q=[v*(i-op) for i,v in enumerate(q)]
            print("Row",row+1,"scaled coefficients by increasing power",q)
            assert q==([2,1,0,-1,2,3,4,-5,6] if row==2 else [0,0,4,6,0,-20,60,126,224])
    print("24 variations checked.")
if __name__=="__main__":
    assert __debug__
    raw()
    last_rows()
