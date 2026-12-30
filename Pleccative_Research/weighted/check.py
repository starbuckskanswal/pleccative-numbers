"""Exhaustive and seeded tests. Run from the extracted directory, Python 3.10+."""
import random
import itertools
from fractions import Fraction as Q
from collections import Counter
from plec_index import FoldIndex, RunIndex, BlockIndex, CellLimit, grid_bound, RAYS, ZERO

def slow(a,b):
    # Independent scalar oracle. Do not use the index's add routine.
    r,x=a
    s,y=b
    if r==s:
        return (s,x+y) if x+y else ZERO
    z=x-y
    return (r,z) if z>0 else ((s,-z) if z<0 else ZERO)

def fib(k):
    a,b=0,1
    for _ in range(k):
        a,b=b,a+b
    return a

def extremal(w):
    a=[x for r,x in w]+[0,0]
    return (all(len(set(r for r,x in w[i:i+3]))==len(w[i:i+3]) for i in range(len(w)))
            and all(a[i]>a[i+1]+a[i+2] for i in range(len(w))))

def compare_all(w,states,direct_grid=False):
    index=FoldIndex(w,fallback=False)
    blocks=BlockIndex(w)
    assert index.cells<=grid_bound(w)
    n=len(w)
    run=None
    try:run=RunIndex(w)
    except ValueError:pass
    c=Counter()
    for i in range(n+1):
        for seed in states:
            p=seed
            for j in range(i,n+1):
                if j>i:p=slow(p,w[j-1])
                q=index.query(i,j,seed)
                assert p==q,(w,i,j,seed,q,p)
                assert blocks.query(i,j,seed)==p,(w,i,j,seed,p)
                c['query']+=1
                if run and seed==ZERO:
                    assert run.query(i,j)==p,(w,i,j,p)
                    c['run']+=1
    if direct_grid and n:
        assert (index.cells==fib(n+4)-3-n)==extremal(w)
        # Each cut must be integral here. Test every interior integer directly.
        f=index._forest
        for i,(r,x) in enumerate(w,1):
            found=[]
            for v in range(1,x):
                p=(r,v)
                for letter in w[i:]:
                    p=slow(p,letter)
                    if not p[1]:
                        found.append(v)
                        break
            assert f.end[f.start[i]:f.stop[i]]==found+[x]
            c['departure']+=1
    c['words']+=1
    return c

def main():
    if not __debug__:raise RuntimeError('Enable Python assertions')
    cases=Counter()
    states=[ZERO]+[(r,x)for r in RAYS for x in (1,3,Q(3,2))]
    # Normalize the first ray to A by permutation.
    items=list(itertools.product('ABC',range(1,4)))
    cases.update(compare_all([],states))
    for n in range(1,5):
        for head in range(1,4):
            for tail in itertools.product(items,repeat=n-1):
                cases.update(compare_all([('A',head),*tail],states,True))
    print('All intervals and states on the normalized small corpus',dict(cases),flush=True)
    rng=random.Random(290012)
    random_cases=Counter()
    for _ in range(240):
        w=[(rng.choice(RAYS),Q(rng.randrange(36),rng.choice((1,2,3,5,19))))for _ in range(rng.randrange(15))]
        random_cases.update(compare_all(w,[ZERO,('C',Q(7,11)),('B',Q(31,29)),('A',2**180)]))
    print('Seeded rational corpus',dict(random_cases),flush=True)
    c=Counter()
    for n in range(2,6):
        for x in itertools.combinations(range(1,14),n):
            w=list(zip('ABCAB',x[::-1]))
            index=FoldIndex(w)
            assert (index.cells==fib(n+4)-3-n)==extremal(w)
            c['words']+=1
            c['maximizers']+=int(extremal(w))
    for n in range(1,21):
        F=[fib(n-i+2)-1 for i in range(n)]
        for weights in (F,[2**(n-i-1)for i in range(n)]):
            w=[(RAYS[j%3],x)for j,x in enumerate(weights)]
            idx=FoldIndex(w)
            blocks=BlockIndex(w)
            assert min(blocks.loss)>n
            assert idx.cells==fib(n+4)-3-n
            if weights==F:assert idx.cells==sum(weights)
            for _ in range(100):
                l,r=sorted(rng.choices(range(n+1),k=2))
                p=init=(rng.choice(RAYS),Q(rng.randrange(1,2*weights[0]+1),2))
                for v in w[l:r]:p=slow(p,v)
                assert idx.query(l,r,init)==p
                assert blocks.query(l,r,init)==p
    print('Decreasing cyclic lengths',dict(c),'and two sharp families through n=20',flush=True)
    # Equal run totals, repeated adjacent labels and partial end runs.
    c=Counter()
    for _ in range(130):
        w=[]
        h=0
        for j in range(rng.randint(2,10)):
            h+=rng.randrange(4)
            x=1+h
            u=rng.randint(0,x)
            w.extend([(RAYS[j%3],u),('B',0),(RAYS[j%3],x-u)])
        c.update(compare_all(w,[ZERO,('B',Q(3,2)),('C',5),('A',203)]))
    print('Partial runs',dict(c),flush=True)
    w=[('A',7),('B',4),('C',8),('A',3),('B',5)]
    assert FoldIndex(w,max_cells=7).cells==7
    blocked=FoldIndex(w,max_cells=6)
    assert blocked.mode=='replay'
    assert blocked.query(1,5,('C',Q(3,2)))==('B',Q(5,2))
    try:FoldIndex(w,max_cells=6,fallback=False)
    except CellLimit:pass
    else:raise AssertionError('budget not enforced')
    # Two adjacent changes, nondecreasing magnitudes and no common unit savings.
    w=[(RAYS[i%3],2**900+i)for i in range(8192)]
    idx=FoldIndex(w)
    assert idx.cells==len(w)
    assert idx.query(0,8192)==RunIndex(w).query(0,8192)==('B',4096)
    assert BlockIndex(w).query(0,8192)==('B',4096)
    print('Cell budget, replay, and 8192 consecutive 901-bit magnitudes passed.')
    w=[(RAYS[i%3],1<<(255-i)) for i in range(256)]
    idx=BlockIndex(w)
    assert min(idx.loss)>256
    for l in range(256):
        p=ZERO
        for r in range(l+1,257):
            p=slow(p,w[r-1])
            assert idx.query(l,r)==p
    print('All 32896 nonempty zero-start intervals on the 256-step sharp word passed.')
if __name__=='__main__':main()
