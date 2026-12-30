"""An upper certificate for binary polynomials on one input ray.
Each leaf has one of the three ray codes 1, 2, 3. Signed rays use +/- codes.
No third-party dependencies. Run with Python 3.10+, assertions enabled.
"""
import itertools
import json
from functools import lru_cache
from collections import Counter

def canon(s):
    return min(tuple(sorted(s)),tuple(sorted(-a for a in s)))

@lru_cache(None)
def join(A,B):
    """Return the orientation set, and whether a cancellation is possible."""
    out=set()
    cancel=False
    for a in A:
        for b in B:
            if a==b:
                out.add(a)
            elif a*b<0 and a!=-b:
                out.update((a,b))
                cancel=True
    return tuple(sorted(out)),cancel

@lru_cache(None)
def options(A,B):
    return [join(A,tuple(h*b for b in B)) for h in (1,-1)]

def merge_summary(X,Y):
    hist=Counter()
    roots=0
    for a,x in X:
        for b,y in Y:
            for out,ok in options(a,b):
                if out:
                    hist[canon(out)]+=x*y
                if ok:
                    roots+=x*y
    return tuple(sorted(hist.items())),roots

def expand(t):
    """Enumerate sign words with first sign positive, retaining actual orientation."""
    if type(t)==int:
        return [((1,),(t,),False)]
    x,y=map(expand,t)
    result=[]
    for s,a,_ in x:
        for v,b,_ in y:
            for h in (1,-1):
                out,ok=join(a,tuple(h*i for i in b))
                if out:
                    result.append((s+tuple(h*i for i in v),out,ok))
    return result

def scores(rows,n):
    # A Hamiltonian path chooses an exponent order. Bound its weight
    # independently via a maximum spanning tree, then optimize paths exactly.
    edges=[[sum(x[i]!=x[j] for x in rows) for j in range(n)] for i in range(n)]
    chosen={0}
    mst=0
    while len(chosen)<n:
        val,k=max((edges[i][j],j) for i in chosen for j in range(n) if j not in chosen)
        chosen.add(k)
        mst+=val
    @lru_cache(None)
    def best(mask,k):
        sub=mask^(1<<k)
        if not sub:
            return 0
        return max(best(sub,j)+edges[j][k] for j in range(n) if sub>>j&1)
    path=max(best((1<<n)-1,j) for j in range(n))
    best.cache_clear()
    assert path<=mst
    return path,mst

def compute():
    # Group subtrees by their summaries. Keep all trees through size eight.
    levels=[{}, {(((-i,),1),):[i] for i in (1,2,3)}]
    report=[]
    for n in range(2,10):
        groups={}
        hist=Counter()
        large=Counter()
        for k in range(1,n//2+1):
            for X,left in levels[k].items():
                for Y,right in levels[n-k].items():
                    same_size=(2*k==n)
                    if same_size and X>Y:
                        continue
                    state,N=merge_summary(X,Y)
                    same=same_size and X==Y
                    mult=(len(left)*(len(left)+1)//2 if same else len(left)*len(right))
                    hist[N]+=mult
                    if n==9 and 8*N<=200:
                        continue
                    pairs=(itertools.combinations_with_replacement(left,2) if same
                           else itertools.product(left,right))
                    if n<9:
                        groups.setdefault(state,[]).extend(pairs)
                    else:
                        for t in pairs:
                            S=[s for s,_,ok in expand(t) if ok]
                            assert len(S)==len(set(S))==N
                            path,mst=scores(S,n)
                            large[(N,path,mst)]+=1
        levels.append(groups)
        row={'leaves':n,'trees':sum(hist.values()),'max_forms':max(hist),
             'frequencies':dict(sorted(hist.items()))}
        if n==9:
            row['refined']=[[*x,v] for x,v in sorted(large.items())]
            assert sum(large.values())==sum(v for z,v in hist.items() if z>=26)
            row['refined_count']=sum(large.values())
            row['max_path']=max(x[1] for x in large)
            row['max_tree_weight']=max(x[2] for x in large)
        report.append(row)
    return report

if __name__=='__main__':
    print(json.dumps(compute(),indent=2))
