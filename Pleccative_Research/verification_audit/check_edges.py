"""Additional exact tests. Usage: python -B check_edges.py Pleccative_Research
No benchmark input or stored output is changed. Python 3.10+ standard library.
"""
import csv, sys
from pathlib import Path
from fractions import Fraction as Q
from itertools import product
import random
from collections import Counter

BASE=Path(sys.argv[1]).resolve()
if not __debug__:raise RuntimeError("Use normal Python.")
zero=(None,0)

def replay(w,p=zero):
    for s,r in w:
        a,x=p
        if r==0:continue
        if x==0 or s==a:p=(s,x+r)
        else:p=((a,x-r) if x>r else (s,r-x) if x<r else zero)
    return p

def value(weights,t):
    return replay([('ABC'[j%3],a*t**j) for j,a in enumerate(weights)])
def disjoint():
    tab=BASE/'roots/bound115/roots.csv'
    weights=[4000,4000,800,41]+[Q(2)**(-8*(j-2)*(j-3)) for j in range(4,9)]
    last={};n=Counter()
    for rec in csv.DictReader(tab.read_text().splitlines()):
        d=int(rec['degree']);s=Q(2)**int(rec['shift'])
        a=int(rec['m'])*s;b=a+s
        assert 0<a<b and a>=last.get(d,0)
        rays=(value(weights[:d+1],a)[0],value(weights[:d+1],b)[0])
        assert rays==(rec['left'],rec['right']) and None not in rays and rays[0]!=rays[1]
        n[d]+=1;last[d]=b
    # By continuity, opposite nonzero endpoint rays force a zero in the open cell.
    assert list(sorted(n.items()))==list(enumerate((6,11,19,32,53,87),3))
    print('Disjoint forced zeros, family T, degrees 3 through 8',dict(n))
    # Directly check a second octic on independently stored rational endpoints.
    tab=BASE/'roots/extremal/roots87.csv'
    first=0; pairs=Counter(); rounded=Counter()
    weights=[1,300,18000,216000,486000,216000,18000,300,1]
    for rec in csv.DictReader(tab.read_text().splitlines()):
        a,b=map(Q,(rec['lower_exact'],rec['upper_exact']))
        assert first<a<b
        first=b
        x,y=value(weights,a),value(weights,b)
        assert x[1]*y[1]>0 and x[0]!=y[0]
        pairs[rec['cell']]+=1
        assert float(a)==float(b)
        rounded[float(a)]+=1
    assert sum(pairs.values())==87 and len(rounded)==74
    print('Family S disjoint brackets',sum(pairs.values()),'binary64 multiplicities',dict(Counter(rounded.values())))

# Compute the initial signed prediction separately from all the index implementations.
def valid(w):
    ray=None; prior=None; u=0; v=zero
    for s,r in w:
        if not r: continue
        if s==ray:u+=r
        else:prior,ray,u=ray,s,r-u
        v=replay([(s,r)],v)
        test=(ray,u) if u>0 else (prior,-u) if u<0 else zero
        if test!=v:return False
    return True
def exact_blocks(w):
    w=[v for v in w if v[1]];n=len(w)
    best=[0]+[n+1]*n
    for i in range(n):
        for j in range(i+1,n+1):
            if all(valid(w[k:j]) for k in range(i,j)):
                best[j]=min(best[j],best[i]+1)
            else:break
    return best[n]

def indexstress():
    sys.path.insert(0,str(BASE/'weighted'))
    from plec_index import FoldIndex, BlockIndex
    r=random.Random(11911587)
    m=q=0
    fractions=[Q(1,7),Q(1,3),Q(2,3),Q(3,2),Q(5,3),Q(2,7),1,2,3,0]
    seeds=[zero]+[(c,h) for c in 'ABC' for h in [Q(1,7),Q(1,3),1,2,2**70+1]]
    cases=[[],[zero]*4,[('A',7),('B',4),('C',8),('A',3),('B',5)]]
    for j in range(1,11):
        cases.append([('ABC'[i%3],2**(j-1-i)) for i in range(j)])
    for n in range(1,10):
        cases.extend([[(r.choice('ABC'),r.choice(fractions)) for _ in range(n)] for _ in range(20)])
    for w in cases:
        f=FoldIndex(w,fallback=False);b=BlockIndex(w);fallback=FoldIndex(w,max_cells=0)
        assert exact_blocks(w)==len(b.blocks)
        for i in range(len(w)+1):
            for j in range(i,len(w)+1):
                for p in seeds:
                    ref=replay(w[i:j],p)
                    results=(f.query(i,j,p),b.query(i,j,p),fallback.query(i,j,p))
                    assert results==(ref,ref,ref),(w,i,j,p,ref,results)
                    q+=1
        m+=1
    print('Rational, zero and large-state cases',m,'interval queries',q,'answers compared',3*q)
    print('All minimum block counts matched direct dynamic programming.')

# Enumeration of the two-cut changes of the two three-sign lists.
def crossings():
    def v(s):return sum(x!=y for x,y in zip(s,s[1:]))
    hist=Counter()
    for signs in product((-1,1),repeat=8):
        a,b,c,d,e,f,g,h=signs
        # F_1 jumps in the same sense in both chains. The common terminal
        # signs at F_2 are g,h. Allow both sign values and exact zero at F_0.
        if (c-a)*(d-b)<0:continue
        for z,w in product((0,1),repeat=2):
            # A zero on the left has sign opposite the next entry.
            # Pair zero on one branch with zero on the other branch.
            l1=-a if z else e; r2=d if z else -e
            l2=-b if w else f; r1=c if w else -f
            cost=v([r1,c,g])+v([r2,d,h])-v([l1,a,g])-v([l2,b,h])+max(z,w)
            hist[cost]+=1
    assert max(hist)==2
    print('Simultaneous-cut assignments with repetitions',sum(hist.values()),'largest charge',max(hist))

if __name__=='__main__':
    disjoint()
    crossings()
    indexstress()
