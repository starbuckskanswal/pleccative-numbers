"""Exact eight-term test. Only the relative order of the powers matters.
Orientation and group selection follow the extremal section of the manuscript.
This module is self-contained. Standard Python 3.10 or later.
"""
from functools import lru_cache
from itertools import combinations_with_replacement, product, permutations
from collections import Counter,defaultdict

def trees():
    levels=[[],[1,2,3]]
    for n in range(2,9):
        level=[]
        for i in range(1,n//2+1):
            if i*2==n:level.extend(combinations_with_replacement(levels[i],2))
            else:level.extend(product(levels[i],levels[n-i]))
        levels.append(level)
    return levels

@lru_cache(None)
def merge(A,B):
    allowed=set(A).intersection(B)
    ok=False
    for a in A:
        for b in B:
            if a*b<0 and a!=-b:
                allowed.update((a,b))
                ok=True
    return tuple(sorted(allowed)),ok

def signed(t):
    if isinstance(t,int):
        return [((1,),(t,),False)]
    L,R=map(signed,t)
    rows=[]
    for w,A,_ in L:
        for v,B,_ in R:
            for h in (-1,1):
                C,ok=merge(A,tuple(h*u for u in B))
                if C:rows.append((w+tuple(h*u for u in v),C,ok))
    return rows

def choices(t):
    leaves=[]
    out=[]
    def visit(x,parent=None):
        if isinstance(x,int):
            leaves.append(x)
            return
        c=len(leaves)
        visit(x[0])
        visit(x[1],c if isinstance(x[0],int) else None)
        if len(leaves)-c!=3 or len(set(leaves[c:]))<3:return
        a,b=c+1,c+2
        if parent is not None and leaves[parent] in (leaves[a],leaves[b]):
            if leaves[parent]==leaves[b]:a,b=b,a
            out.append((a,b,c,parent))
        else:
            out.append((a,b,c))
    visit(t)
    return out

def blocks(rows,a,b,c,d=None):
    G=defaultdict(list)
    for s in rows:
        w=tuple(e*s[c] for e in s)
        assert w[c]==1 and w[a]==-w[b]
        assert d is None or w[d]==-1 or w[a]==1
        G[tuple(e for j,e in enumerate(w) if j not in (a,b,d))].append(w)
    H=defaultdict(list)
    for L in G.values():
        if d is not None and len(L)==3:
            assert {(w[a],w[b],w[d])for w in L}=={(1,-1,1),(1,-1,-1),(-1,1,-1)}
            H[a,b,d].append(L[0])
        else:
            K=defaultdict(list)
            for w in L:K[None if d is None else w[d]].append(w)
            for U in K.values():
                assert len(U) in (1,2)
                H[(a,b) if len(U)==2 else ()].append(U[0])
    assert sum(max(1,len(J))*len(W) for J,W in H.items())==len(rows)
    return H

def compile_groups(H):
    fee=0
    edges=[]
    for J,W in H.items():
        fee+={0:0,2:4,3:7}[len(J)]*len(W)
        E=[[sum(w[i]!=w[j] for w in W) for i in range(8)]for j in range(8)]
        edges.append((J,E,len(W)))
    return fee,edges

def fast_bound(model):
    total,columns=model
    for J,E,n in columns:
        unused=set(range(8))-set(J)
        used={unused.pop()}
        while unused:
            best,x=max(((max(v,n-v) if J else v),i)for i in unused for j in used for v in (E[i][j],))
            used.add(x)
            unused.remove(x)
            total+=best
    return total

def score(model,o):
    total,columns=model
    for J,E,n in columns:
        prev=None
        odd=False
        for x in o:
            if x in J:
                odd=not odd
                continue
            if prev is not None:
                total+=n-E[prev][x] if odd else E[prev][x]
            prev=x
            odd=False
    return total

def main():
    if not __debug__:raise RuntimeError("Assertions are required")
    levels=trees()
    size=[len(T) for T in levels[2:]]
    assert size==[6,18,75,333,1620,8208,43188]
    peaks,final,checked=Counter(),Counter(),Counter()
    for n in range(2,9):
        for t in levels[n]:
            rows=[w for w,S,ok in signed(t) if ok]
            r=len(rows)
            peaks[n]=max(peaks[n],r)
            if n<8:continue
            if r<=11:
                # At most one fully alternating word, modulo negation.
                assert r==0 or 7+6*(r-1)<=67
                continue
            models=[compile_groups({():rows})]+[compile_groups(blocks(rows,*q))for q in choices(t)]
            b=min(map(fast_bound,models))
            if b<=76:continue
            v=max(min(score(M,o)for M in models)for o in permutations(range(8)) if o[0]<o[-1])
            checked[r]+=1
            final[r]=max(final[r],v)
    assert list(peaks.values())==[1,2,3,5,8,13,21]
    assert checked=={18:6,19:6,21:6} and final=={18:71,19:73,21:77}
    print("Trees for 2 through 8 terms:",size)
    print("Maximum retained words:",list(peaks.values()))
    print("Eight terms, trees requiring the order test:",sorted(checked.items()))
    print("Maximum estimates on these trees:",sorted(final.items()))
    print("At most 77 distinct positive roots with at most eight terms.")

if __name__=='__main__':main()
