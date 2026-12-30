"""Independent 512-bit signed truth tables. Check the raw tree and path totals."""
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

def raw():
    mats=Counter()
    for n in range(2,10):
        dist=Counter()
        for state,b in nodes(n,0):
            m=b.bit_count()>>(10-n)
            dist[m]+=1
            if n==9 and m>=18:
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
        r["high"]+=mult*int((w>115).sum())
    return rows
