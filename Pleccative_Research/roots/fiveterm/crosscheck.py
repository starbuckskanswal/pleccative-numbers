"""A separate check of the symbolic recursion and all chamber counts.

Uses positive output lengths, and strict Fourier--Motzkin elimination in
place of intersecting triples of bounding planes. Standard library only.
Run after the other scripts, or use the supplied CSV tables.
"""
from pathlib import Path
from itertools import product
from math import comb, gcd
from collections import defaultdict
from functools import lru_cache
import sys, csv
import quartic

def neg(row):
    return tuple(-x for x in row)

@lru_cache(None)
def outputs(tree):
    if isinstance(tree,int):
        return {(tree,(1,))}
    ans=set()
    for (j,w),(k,v) in product(outputs(tree[0]),outputs(tree[1])):
        if j==k:
            ans.add((j,w+v))
        else:
            ans.update(((j,w+neg(v)),(k,neg(w)+v)))
    return ans

def review_trees():
    checked=0
    for n in range(2,6):
        for t in quartic.trees(n):
            W=defaultdict(set)
            for (j,w),(k,v) in product(outputs(t[0]),outputs(t[1])):
                if j!=k:
                    row=w+neg(v)
                    W[row if row[0]>0 else neg(row)].add(({1,2,3}-{j,k}).pop())
            assert quartic.retained(t)==W
            checked+=1
    print('Independent signed-equation comparison:',checked,'labelled trees',flush=True)

def simplify(raw):
    d=gcd(*raw)
    return tuple(a//d for a in raw) if d>1 else raw

@lru_cache(maxsize=30000)
def feasible(rows,d):
    # Every unknown must be strictly positive. All stored rows are mixed.
    if not rows:
        return True
    if d==2:
        lo,lod,hi,hid=0,1,1,0
        for a,b in rows:
            if a>0 and -b*lod>lo*a:
                lo,lod=-b,a
            if a<0 and (not hid or b*hid<hi*(-a)):
                hi,hid=b,-a
        return not hid or lo*hid<hi*lod
    price=[]
    for k in range(d):
        P=sum(x[k]>0 for x in rows)
        N=sum(x[k]<0 for x in rows)
        price.append((P+1)*N)
    k=price.index(min(price))
    low,high=[],[]
    clean=set()
    for x in rows:
        a=x[k]
        y=x[:k]+x[k+1:]
        if a==0:
            clean.add(y)
        elif a>0:
            low.append((a,y))
        else:
            # Its upper bound must be positive.
            if max(y)<=0:
                return False
            if min(y)<0:
                clean.add(simplify(y))
            high.append((-a,y))
    for a,u in low:
        for b,v in high:
            tmp=tuple(b*x+a*y for x,y in zip(u,v))
            if max(tmp)<=0:
                return False
            if min(tmp)<0:
                clean.add(simplify(tmp))
    return feasible(tuple(sorted(clean)),d-1)

def rederive(record,split):
    E=list(map(int,record['exponents']))
    p,q=int(record['p_index']),int(record['q_index'])
    slots=[0 if i in [p,q] else 1+sum(h not in [p,q] for h in range(i)) for i in range(5)]
    groups=[]
    D=E[-1]
    for source in record['oriented_words'].split():
        coeff=[(1 if c=='+' else -1) for c in source]
        if split and coeff[p]<0:
            for b in [0,1]:
                # Expand one power at a time by convolution.
                rows=[[0]*4 for _ in range(D+1)]
                for j,s,idx in zip(E,coeff,slots):
                    vals=[s]
                    for k in range(D):
                        a0,a1=(b,b+1) if k<j else (2,2)
                        vals=[a0*u+a1*v for u,v in zip(vals+[0],[0]+vals)]
                    for r,val in enumerate(vals):
                        rows[r][idx]+=val
                groups.append([tuple(r)for r in rows if any(r)])
        else:
            rows=[]
            exps=E if coeff[p]>0 else [D-x for x in E]
            for power in sorted(exps):
                row=[0]*4
                for j,idx in enumerate(slots):
                    row[idx]+=coeff[j]
                    coeff[j]*=exps[j]-power
                if any(row):
                    rows.append(tuple(row))
            groups.append(rows)
    return groups

def by_elimination(groups):
    planes=set()
    links=[]
    for group in groups:
        seq=[]
        for row in group:
            if min(row)>=0 or max(row)<=0:
                seq.append((None,1 if min(row)>=0 else -1))
            else:
                v=simplify(row)
                h=max(v,neg(v))
                planes.add(h)
                seq.append((h,1 if h==v else -1))
        links+=list(zip(seq,seq[1:]))
    seq=sorted(planes,key=lambda v:sum(a!=0 for a in v))
    state={None:1}
    best=-1
    count=0
    def walk(rows):
        nonlocal count,best
        if len(rows)==len(seq):
            count+=1
            cost=sum(state[a]*s!=state[b]*t for (a,s),(b,t)in links)
            best=max(best,cost)
            return
        v=seq[len(rows)]
        for sign,side in [(1,v),(-1,neg(v))]:
            ext=rows+(side,)
            if feasible(tuple(sorted(ext)),4):
                state[v]=sign
                walk(ext)
    walk(())
    return best,count

def review_record(record):
    a,b=by_elimination(rederive(record,False))
    assert a==int(record['initial_bound']) and b==int(record['open_cells']),(a,b,record)
    d=0
    if record['refinement']=='half':
        c,d=by_elimination(rederive(record,True))
        assert c==int(record['final_bound']) and d==int(record['extra_cut_cells']),(c,d,record)
    return b,d

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use normal Python with assertions enabled')
    review_trees()
    with Path(__file__).with_name('five_terms.csv').open(newline='') as f:
        records=list(csv.DictReader(f))
    assert len(records)==4200
    if '--serial' in sys.argv:
        results=list(map(review_record,records))
    else:
        from multiprocessing import Pool
        with Pool(4)as pool:
            results=pool.map(review_record,records,chunksize=35)
    counts=tuple(map(sum,zip(*results)))
    assert counts==(356338,24747)
    print('All 4,200 rows cross-checked. Open cells by pass',counts)
