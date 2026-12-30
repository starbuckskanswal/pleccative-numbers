"""Exhaust a finite grid for a 14-root nonic using integer arithmetic.

For the representative crossing order, specify all five BC ties (the
last scaled to z=100) and the last four AC ties. The nine weights ratios
are then determined. See README for the scope and the grid.
"""
from itertools import combinations
from math import comb, prod, gcd
from pathlib import Path
from collections import Counter
import argparse
import json

LEFT=(20,30,40,45,50,55,58,60,62,64,66,70,75,80,90,97)
RIGHT=(101,102,103,105,108,111,115,120,125,135,150,165,180,200,250,300)
CENTER=100
WORD="ABABCBCBABACACA"
BASE=Path(__file__).resolve().parent/'data'


def multiply_linear(p,a,b):
    out=[0]*(len(p)+1)
    for j,v in enumerate(p):
        out[j]+=a*v
        out[j+1]+=b*v
    return out


def bc_weights(roots):
    """B-C = z * product(z-r) * (u + v*z + w*z^2).

    Coefficients 2 and 5 must vanish after removing z. A cross product
    gives the null vector of the two equations. Distinct positive roots
    imply rank two by the five-variation bound for six monomials.
    """
    p=[1]
    for r in roots:
        p=multiply_linear(p,-r,1)
    a,b,c=p[2],p[1],p[0]
    d,e,f=p[5],p[4],p[3]
    u,v,w=b*f-c*e,c*d-a*f,a*e-b*d
    g=gcd(u,v,w)
    if g==0:
        raise ArithmeticError("rank loss")
    g=g if u<0 else -g
    u,v,w=u//g,v//g,w//g
    p=[0,0]+p+[0,0]
    q=[p[i+2]*u+p[i+1]*v+p[i]*w for i in range(8)]
    weights=q[0],-q[1],q[3],-q[4],q[6],-q[7]
    if q[2] or q[5] or min(weights)<=0:
        raise ArithmeticError('unexpected BC coefficients')
    return weights


def interpolation(points):
    """Precompute map from C's 3 coefficients to A's 4, clearing denominators."""
    y=[t**3 for t in points]
    den=prod(v-u for u,v in combinations(y,2))
    rows=[[0,0,0] for _ in range(4)]
    for i,t in enumerate(points):
        basis=[1]
        divisor=1
        for j,x in enumerate(y):
            if j!=i:
                basis=multiply_linear(basis,-x,1)
                divisor*=y[i]-x
        scale=den//divisor
        for j in range(4):
            for k in range(3):
                rows[j][k]+=scale*basis[j]*t**(2+3*k)
    return rows,den


def variations(p,l,r):
    """Variation after z=(l+r*x)/(1+x), omitting zero coefficients."""
    out=[0]*len(p)
    for j,v in enumerate(p):
        if not v:
            continue
        for k in range(j+1):
            x=v*comb(j,k)*l**(j-k)*r**k
            for i in range(len(p)-j):
                out[k+i]+=x*comb(len(p)-1-j,i)
    seq=[v>0 for v in out if v]
    return sum(a!=b for a,b in zip(seq,seq[1:]))


def inspect_candidate(p):
    """Last resort only. Check a surviving integer polynomial exactly."""
    import flat
    roots=flat.sturm_roots(p)
    if len(roots)<14:
        return None
    pts=[roots[0][0]/2]+[(a[1]+b[0])/2 for a,b in zip(roots,roots[1:])]+[roots[-1][1]*2]
    cert=flat.witnesses(p,pts)
    return dict(weights=p,probes=list(map(str,pts)),winners=''.join(r[1] for r in cert))


def sweep(left=LEFT,right=RIGHT):
    if not(4<=len(left) and 4<=len(right) and
           all(type(t) is int for t in (*left,*right)) and
           0<min(left)<=max(left)<CENTER<min(right) and
           tuple(sorted(set(left)))==tuple(left) and tuple(sorted(set(right)))==tuple(right)):
        raise ValueError("positive, distinct, increasing integer grids on either side of 100 required")
    maps=[interpolation(x) for x in combinations(right,4)]
    stats=Counter()
    solutions=[]
    for L in combinations(left,4):
        b,c,e,f,h,i=bc_weights(L+(CENTER,))
        # A must lose at the first four BC ties, then win at the fifth.
        ref=[(z**3,z**2*(c+z**3*(f+i*z**3))) for z in L+(CENTER,)]
        for M,den in maps:
            a,d,g,j=[u*c+v*f+w*i for u,v,w in M]
            if min(a,d,g,j)<=0:
                stats["nonpositive"]+=1
                continue
            x,y=ref[-1]
            if a+x*(d+x*(g+x*j))<=y*den:
                stats["wrong_final_BC_order"]+=1
                continue
            for x,y in ref[:4]:
                if a+x*(d+x*(g+x*j))>=y*den:
                    break
            else:
                ab=(a,-b*den,0,d,-e*den,0,g,-h*den,0,j)
                if variations(ab,0,L[0])<3:
                    stats["too_few_early_AB"]+=1
                elif variations(ab,L[-1],CENTER)<3:
                    stats["too_few_late_AB"]+=1
                else:
                    p=[a,b*den,c*den,d,e*den,f*den,g,h*den,i*den,j]
                    candidate=inspect_candidate(p)
                    if candidate:
                        solutions.append(candidate)
                        stats["verified"]+=1
                    else:
                        stats["exact_rejection"]+=1
                continue
            stats["wrong_early_BC_order"]+=1
    total=comb(len(left),4)*comb(len(right),4)
    if sum(stats.values())!=total:
        raise ArithmeticError("coverage error")
    return dict(left=list(left),right=list(right),fifth_BC=CENTER,
                tested=total,counts=dict(stats),solutions=solutions)


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--quick',action='store_true',help='use every second grid point')
    cli.add_argument('--save',action='store_true',help='write the full search summary')
    args=cli.parse_args()
    if args.quick and args.save:
        cli.error("use --save only with the full grid")
    result=sweep(LEFT[::2],RIGHT[::2]) if args.quick else sweep()
    report=json.dumps(result,indent=2)+'\n'
    print(report,end='')
    if args.save:
        (BASE/'nonic_grid.json').write_text(report,encoding='utf8')
