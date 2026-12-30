"""Construct positive integer witnesses from a prescribed winner order.

No external packages for the built-in rational reconstruction. The optional
LP proposal uses SciPy. A proposal becomes a certificate only after exact
checks of every inequality.
"""
import argparse
from fractions import Fraction as Q
from pathlib import Path
import json
from math import lcm
from flat import witnesses

OCTIC = 'ABCABCABC'
TARGET = 'ABACACABABCBC'
ANCHORS = (150,411,540,736,789,854,888,923,990,1000,1012,1830,3500)
BASIS = (2,6,9,10,12,13,18,19,21)


def matrix(colours, target, points):
    if len(points)!=len(target) or len(points)<2:
        raise ValueError('expected one point per winner')
    if not set(target)<=set(colours)<=set('ABC') or not colours:
        raise ValueError('invalid labels')
    if any(a==b for a,b in zip(target,target[1:])):
        raise ValueError('consecutive winners must differ')
    rows=[]
    last=Q(0)
    for win,s in zip(target,points):
        t=Q(s)
        if t<=last:
            raise ValueError('points must increase from a positive value')
        last=t
        a,b=t.as_integer_ratio()
        powers=[a**j*b**(len(colours)-1-j) for j in range(len(colours))]
        for other in 'ABC':
            if other!=win:
                rows.append([v*((win==c)-(other==c)) for v,c in zip(powers,colours)])
    return rows


def solve(rows):
    """Exact linear solution with RHS equal to the row 1-norm."""
    m=[list(map(Q,row))+[Q(sum(map(abs,row)))] for row in rows]
    n=len(m)
    if not n or any(len(r)!=n+1 for r in m):
        raise ValueError("need a square basis")
    for j in range(n):
        k=next((i for i in range(j,n) if m[i][j]),None)
        if k is None:
            raise ValueError('singular basis')
        m[j],m[k]=m[k],m[j]
        m[j]=[u/m[j][j] for u in m[j]]
        for i in range(n):
            if i!=j and m[i][j]:
                m[i]=[a-m[i][j]*b for a,b in zip(m[i],m[j])]
    return [r[-1] for r in m]


def accept(rows, weights):
    return (len(weights)==len(rows[0]) and min(weights)>0 and
            all(sum(a*b for a,b in zip(row,weights))>0 for row in rows))


def integer_search(rows, vector, limit):
    """Try successively larger leading weights. No tolerance in acceptance."""
    if min(vector)<=0:
        return None
    normalized=[Q(x)/Q(vector[-1]) for x in vector]
    for k in range(1,limit+1):
        candidate=[round(a*k) for a in normalized]
        if accept(rows,candidate):
            return candidate
    return None


def reconstruct(scale=Q('0.87006'),limit=1000):
    points=[Q(i,1000)/scale for i in ANCHORS]
    rows=matrix(OCTIC,TARGET,points)
    vec=solve([rows[i] for i in BASIS])
    answer=integer_search(rows,vec,limit)
    if answer is not None:
        return pack(OCTIC,TARGET,points,answer)
    return None


def pack(colours,target,points,weights):
    cert=witnesses(weights,points,['ABC'.index(a) for a in colours])
    if ''.join(row[1] for row in cert)!=target:
        raise ArithmeticError('winner mismatch')
    return dict(colours=colours,weights=weights,probes=list(map(str,points)),winners=target)


def propose(colours,target,points,limit=50000):
    """Solve a margin LP at fixed probes, then validate exact integer weights."""
    import numpy as np
    from scipy.optimize import linprog
    rows=matrix(colours,target,points)
    normalized=np.array([[x/sum(map(abs,r)) for x in r] for r in rows])
    n=len(colours)
    # Enforce a margin on both the comparisons and the positive weights.
    lhs=np.vstack((normalized,np.eye(n)))
    model=linprog([0]*n+[-1],A_ub=np.column_stack((-lhs,np.ones(len(lhs)))),
                  b_ub=np.zeros(len(lhs)),A_eq=[[1]*n+[0]],b_eq=[1],
                  bounds=(0,None),method='highs',
                  options={'primal_feasibility_tolerance':1.e-10,
                           'dual_feasibility_tolerance':1.e-10})
    if not model.success or model.x[-1]<=0:
        return None
    vec=[Q(str(x)) for x in model.x[:-1]]
    answer=integer_search(rows,vec,limit)
    if answer is None and accept(rows,vec):
        den=lcm(*(x.denominator for x in vec))
        answer=[int(den*x) for x in vec]
    return pack(colours,target,points,answer) if answer else None


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--lp',type=Path,help='JSON with colours, winners and probes')
    ap.add_argument('--scale',type=Q,default=Q('0.87006'),help='rational scale for built-in search')
    ap.add_argument('--limit',type=int,default=1000)
    a=ap.parse_args()
    if a.limit<1 or a.scale<=0:
        ap.error('scale and limit must be positive')
    if a.lp:
        args=json.loads(a.lp.read_text(),parse_float=str)
        result=propose(args['colours'],args['winners'],args['probes'],a.limit)
    else:
        result=reconstruct(a.scale,a.limit)
    if result:
        print(json.dumps(result,indent=2))
    else:
        print('No verified witness in this run. This gives no upper bound.')
