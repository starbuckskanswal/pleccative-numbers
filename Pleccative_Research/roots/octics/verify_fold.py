"""Exact verification of every positive root of a prescribed cyclic fold.
Python >=3.10, standard library only. No polynomial solver, no floating point.
The convention is 0=A, 1=B, 2=C. Run with --write to regenerate brackets.
"""
import csv, sys
from pathlib import Path
from collections import Counter
from fractions import Fraction

def check_cell(weights, m, shift):
    # [m*2^shift,(m+1)*2^shift], clear the same denominator throughout.
    d=len(weights)-1
    unit=min(shift*d,0)
    lo=[w*m**i << (i*shift-unit) for i,w in enumerate(weights)]
    hi=[w*(m+1)**i << (i*shift-unit) for i,w in enumerate(weights)]
    # The total change in the tree output from the left endpoint cannot
    # exceed the sum of the changes of the leaf masses.
    ray, mass=0,lo[0]
    for j,b in enumerate(lo[1:],1):
        if j%3==ray:mass+=b
        elif b>mass:ray,mass=j%3,b-mass
        else:mass-=b
    if mass>sum(hi)-sum(lo):return ()
    # Replay up to the last comparison, with rigorous interval arithmetic.
    r,L,U=0,lo[0],hi[0]
    signs=[1]
    for j in range(1,d):
        a,b=lo[j],hi[j]
        if j%3==r:L+=a;U+=b;signs.append(1)
        elif L>b:L,U=L-b,U-a;signs.append(-1)
        elif a>U:
            L,U,r=a-U,b-L,j%3
            signs=[-x for x in signs]+[1]
        else:return None
    if r==d%3:return ()
    if L>hi[d] or U<lo[d]:return ()
    signs.append(-1)
    # x*P'(x) uses the same scaled masses. Require strict monotonicity.
    lower=sum(j*s*(lo[j] if s>0 else hi[j]) for j,s in enumerate(signs))
    upper=sum(j*s*(hi[j] if s>0 else lo[j]) for j,s in enumerate(signs))
    if lower<=0<=upper:return None
    a=sum(s*x for s,x in zip(signs,lo))
    b=sum(s*x for s,x in zip(signs,hi))
    if not a or not b:raise ValueError("Zero on a subdivision endpoint")
    if a*b>0:return ()
    return (r,d%3) if a>0 else (d%3,r)

def exact(weights):
    d=len(weights)-1
    assert all(w>0 for w in weights)
    # Extreme monomials strictly dominate on both omitted tails.
    a=b=0
    while (weights[0]<<(-a*d))<=sum(w<<(-a*(d-i)) for i,w in enumerate(weights) if i):a-=1
    while (weights[d]<<(b*d))<=sum(w<<(b*i) for i,w in enumerate(weights[:-1])):b+=1
    stack=[(1,k)for k in reversed(range(a,b))]
    count=0
    roots=[]
    while stack:
        m,s=stack.pop()
        count+=1
        if count>500000:raise ArithmeticError("Unresolved cells remain")
        ans=check_cell(weights,m,s)
        if ans is None:stack.extend([(2*m+1,s-1),(2*m,s-1)])
        elif ans:roots.append((m,s,*ans))
    assert all(Fraction(m+1)*Fraction(2)**s<=Fraction(n)*Fraction(2)**t
               for (m,s,*_), (n,t,*_) in zip(roots,roots[1:]))
    return roots,count

def weights(d):
    # A common power of two clears denominators.
    shift=8*(d-2)*(d-3)
    return [w<<shift for w in [4000,4000,800,41]]+[1<<(shift-8*(i-2)*(i-3)) for i in range(4,d+1)]

def main():
    if not __debug__:raise RuntimeError("Enable assertions")
    rows=[["degree","index","m","shift","left","right"]]
    for d,N in enumerate([6,11,19,32,53,87],3):
        w=weights(d)
        assert w[2]**2<4*w[1]*w[3]
        roots,cells=exact(w)
        cnt=Counter(3-x-y for m,s,x,y in roots)
        assert len(roots)==N
        print(f"degree {d}: {len(roots)} simple roots, {cells} cells, missing A/B/C: {[cnt[i] for i in range(3)]}")
        for i,(m,s,x,y) in enumerate(roots,1):
            rows.append([d,i,m,s,"ABC"[x],"ABC"[y]])
    path=Path(__file__).with_name('roots.csv')
    if '--write' in sys.argv:
        with path.open('w',newline='') as f:csv.writer(f,lineterminator='\n').writerows(rows)
    with path.open(newline='') as f:assert list(csv.reader(f))==[list(map(str,row))for row in rows]
    print("All endpoint signs and exact counts agree with roots.csv.")
if __name__=='__main__':main()
