"""Optional certificate discovery. Exact verification needs neither these
heuristics nor SciPy. To regenerate, run python check.py --regenerate in a copy.
"""
from scalar import cone,T,halves,sheets,whole,certify,targets
from fractions import Fraction
from itertools import combinations
from math import lcm,gcd
import numpy as np
from scipy.optimize import linprog

def dot(a,b):return sum(x*y for x,y in zip(a,b))
def clip(rays,w,bit):
    result=[]
    P=[]
    M=[]
    for m,u in rays:
        z=dot(u,w)
        if z>0:
            P.append((m,u,z))
            result.append((m,u))
        elif z<0:M.append((m,u,-z))
        else:result.append((m|bit,u))
    for m,x,k in P:
        for n,y,t in M:
            common=m&n
            if common.bit_count()<6:continue
            if any(j!=m and j!=n and j&common==common for j,_ in rays):continue
            u=tuple(a*t+b*k for a,b in zip(x,y))
            g=gcd(*u)
            result.append((common|bit,tuple(a//g for a in u)))
    return result
def find(p,A,peak):
    rows=cone(p,A)
    def make(b):
        sol=linprog(np.ones(len(rows)),A_eq=np.array(rows).T,b_eq=b,
                    bounds=(0,None),method='highs')
        assert sol.success,(p,A,b)
        x=[Fraction(float(v)).limit_denominator(10**7) for v in sol.x]
        D=lcm(*(v.denominator for v in x))
        proof=[D,[[i,int(v*D)] for i,v in enumerate(x) if v]]
        certify(rows,b,proof)
        return proof
    rays=[(255^(1<<j),v)for j,v in enumerate(rows[:8])]
    for j,w in enumerate(rows[8:]):rays=clip(rays,w,256<<j)
    def implies(b):return all(dot(b,x)>=0 for _,x in rays)
    for i,r in enumerate(rows[:9]):
        b=tuple(-v for v in r)
        if implies(b):return {'empty':[i,make(b)]}
    out={}
    for i in A:
        for ep in (-1,1):
            if peak<=115:return out
            L,R=halves(p,T[i],ep,True)
            w=sheets(p,T[i],ep)[0]
            for k in range(1,min(5,L)):
                chosen=None
                for E in combinations(range(9),k):
                    if ep==1:
                        if 4 not in E:continue
                        E=(4,)+tuple(m for m in E if m!=4)
                    goals=list(targets(p,w,E))
                    if all(implies(b) for b in goals):
                        chosen=E,goals
                        break
                if chosen:
                    E,goals=chosen
                    if k+R<whole(p,T[i],ep):
                        L=k
                        out[str(i)+('+' if ep==1 else '-')]=[list(E),[make(b) for b in goals]]
                    break
            peak-=max(0,whole(p,T[i],ep)-L-R)
    assert peak<=115,(p,A,peak)
    return out
