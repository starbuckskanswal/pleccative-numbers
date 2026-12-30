"""Rational certificates for the first interval in a matched block.

The verifier uses only the standard library. Discovery, with --generate, also
uses SciPy to suggest nonnegative combinations. The proof is checked from
integer identities independently of how any candidate combination was found.
"""
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
from math import prod, lcm
import json

tails=((1,-1,1,1),(1,-1,1,-1),(1,-1,-1,1))
filename=Path(__file__).with_name('certificates.json')
def reduce_at_r(v):
    return (v[0]+v[1],*v[2:])

def cone(p,active):
    # Coordinates at r are (a=b, c, d, e, f, g, h, i). Each row is >= 0.
    rows=[tuple(int(i==j) for i in range(8))for j in range(8)]
    rows.append((0,1,-1,0,0,0,0,0)) # D(r)>0
    for k in active:
        for u in (1,-1):
            def entry(side,E,orient=1):
                w=(-side,side,1,-1,-u)+tuple(u*x for x in tails[k])
                z=tuple(orient*w[i]*prod(p[i]-p[j] for j in E)for i in range(9))
                rows.append(reduce_at_r(z))
            entry(1,())
            entry(1,(4,));entry(-1,(4,),-1)
            entry(1,(4,3));entry(-1,(4,3))
            for b in (0,1):
                entry(1,(4,3,b));entry(-1,(4,3,b),-1)
    return rows

def targets(p,j,E):
    # Return the only potentially nontrivial prefix-sum inequalities.
    w=(-1,1,1,-1,1)+tuple((-1 if j<3 else 1)*x for x in tails[j%3])
    v=[w[i]*prod(p[i]-p[l]for l in E)for i in range(9)]
    order=sorted(range(9),key=p.__getitem__)
    sign=next(1 if v[k]>0 else -1 for k in order if v[k])
    prefix=[0]*9
    for k in order:
        prefix[k]=sign*v[k]
        if prefix[k]<0:
            target=reduce_at_r(prefix)
            if min(target)<0:yield target

def identity(rows,target,proof):
    den,terms=proof
    return bool(type(den)==int and den>0 and
                all(type(i)==type(v)==int and 0<=i<len(rows) and v>0 for i,v in terms) and
                all(den*t==sum(rows[i][k]*v for i,v in terms)for k,t in enumerate(target)))

def check_one(p,active,record):
    rows=cone(p,active)
    assert len(record)==6
    saved=0
    used=0
    for j,item in enumerate(record):
        if j%3 not in active:assert item is None
        if item is None:continue
        E,proofs=item
        if j>=3:assert 4 in E
        assert 1<=len(E)<=3 and len(set(E))==len(E) and all(0<=i<9 for i in E)
        goals=list(targets(p,j,E))
        assert len(goals)==len(proofs)
        for goal,proof in zip(goals,proofs):
            assert identity(rows,goal,proof)
            used+=1
        saved+=4-len(E)
    return saved,used

def tasks(hard):
    # Each absent block saves 2 independently at r. A certificate is
    # needed only when the proposed bound still exceeds the target.
    for key,(J,base) in sorted(hard.items()):
        p=tuple(map(int,key))
        for m in range(4):
            rem=J-base-2*(3-m)-116
            if rem<=0:continue
            for A in combinations(range(3),m):
                yield (key+'_'+''.join(map(str,A)),p,A,rem)

def generate_one(p,active,needed):
    from scipy.optimize import linprog
    import numpy as np
    rows=cone(p,active)
    cache={}
    def combination(target):
        if target in cache:return cache[target]
        sol=linprog(np.ones(len(rows)),A_eq=np.array(rows).T,b_eq=target,bounds=(0,None),method='highs')
        proof=None
        if sol.success:
            vals=[Q(float(v)).limit_denominator(10**6)for v in sol.x]
            den=lcm(*(v.denominator for v in vals))
            candidate=[den,[[k,int(den*v)] for k,v in enumerate(vals) if v]]
            if identity(rows,target,candidate):proof=candidate
        cache[target]=proof
        return proof
    result=[None]*6
    for j in tuple(active)+tuple(i+3 for i in active):
        if needed<=0:break
        for k in range(1,4):
            for E in sorted(combinations(range(9),k),key=lambda u:len(list(targets(p,j,u)))):
                if j>=3 and 4 not in E:continue
                proofs=[]
                for goal in targets(p,j,E):
                    pf=combination(goal)
                    if pf is None:break
                    proofs.append(pf)
                else:
                    result[j]=[list(E),proofs]
                    needed-=4-k
                    break
            if result[j] is not None:break
    assert needed<=0,(p,active,needed)
    return result

def audit(hard,generate=False):
    if generate:
        out={key:generate_one(p,A,d) for key,p,A,d in tasks(hard)}
        filename.write_text(json.dumps(out,indent=1)+'\n')
    data=json.loads(filename.read_text())
    count=dual=0
    for key,p,A,d in tasks(hard):
        saved,n=check_one(p,A,data.pop(key))
        assert saved>=d,(p,A,d,saved)
        count+=1
        dual+=n
    assert not data and count==195 and len(hard)==105
    print(f'Certified {len(hard)} orders, {count} block subsets, {dual} exact cone identities.')
