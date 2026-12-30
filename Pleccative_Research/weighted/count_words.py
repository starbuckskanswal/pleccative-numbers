"""Exact counts over the (3*A)^n weighted words. Uses only Python integers."""
from collections import defaultdict
from fractions import Fraction
from itertools import product
import csv
import sys

def prefix_counts(A,steps):
    # Keys are signed coordinates. A negative one excludes the third ray.
    state={0:1}
    out=[1]
    for _ in range(steps):
        nxt=defaultdict(int)
        for z,w in state.items():
            v=w if z<0 else w*2
            for a in range(1,A+1):
                nxt[z+a]+=w
                nxt[a-z]+=v
        out.append(sum(nxt.values()))
        state=nxt
    return out

def interval_counts(A,steps):
    # State is the range of suffix coordinates, including the empty suffix.
    state={(0,0):1}
    out=[1]
    for _ in range(steps):
        nxt=defaultdict(int)
        for (m,M),w in state.items():
            v=w if m<0 else w*2
            for a in range(1,A+1):
                nxt[min(0,m+a),M+a]+=w
                nxt[min(0,a-M),a-m]+=v
        out.append(sum(nxt.values()))
        state=nxt
    return out

def expected_blocks(A,valid):
    # A failed extension starts the next block with a fresh ray and fresh length.
    # Let S(k) count words of k steps forming one valid block; S(0)=1.
    # For n>0 the total of greedy block counts is (3A)^n plus a convolution
    # over first failure at k+1. Each failure has the same number of admissible
    # rays for all values of the new length, and the next weights remain iid.
    D=3*A
    H=[0]
    for n in range(1,len(valid)):
        v=D**n
        for k in range(1,n):
            bad=D*valid[k]-valid[k+1]
            assert bad%D==0
            v+=(bad//D)*H[n-k]
        H.append(v)
    return H

def exhaustive(A=2,N=5):
    from plec_index import BlockIndex,ZERO
    from check import slow
    prefix=prefix_counts(A,N)
    whole=interval_counts(A,N)
    totals=expected_blocks(A,whole)
    for n in range(N+1):
        p=g=h=0
        for w in product(list(product('ABC',range(1,A+1))),repeat=n):
            last=ray=None
            value=ZERO
            z=0
            accepted=True
            for r,x in w:
                value=slow(value,(r,x))
                if ray!=r:
                    last,ray=ray,r
                    z=-z
                z+=x
                guess=(ray,z) if z>0 else ((last,-z)if z<0 else ZERO)
                if value!=guess:accepted=False
            p+=accepted
            b=len(BlockIndex(w).blocks)
            g+=int(b<=1)
            h+=b
        assert (p,g,h)==(prefix[n],whole[n],totals[n]),(n,p,g,h)

def density_bounds(A,valid):
    """Certified lower and upper bounds for reciprocal mean block length."""
    prob=[Fraction(v,(3*A)**i) for i,v in enumerate(valid)]
    partial=sum(prob[1:])
    return (1-prob[-1])/partial,1/partial

def generate(target,A=16,P=128,G=48):
    prefixes=prefix_counts(A,P)
    valid=interval_counts(A,G)
    totals=expected_blocks(A,valid)
    lower,upper=density_bounds(A,valid)
    print('Block density bounds, displayed approximately',float(lower),float(upper),file=sys.stderr)
    write=csv.writer(target,lineterminator='\n').writerow
    write(['A','n','words','prefix_valid','all_intervals_valid','sum_optimal_blocks'])
    for n in range(P+1):
        write([A,n,(3*A)**n,prefixes[n],valid[n] if n<=G else '',totals[n] if n<=G else ''])

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    exhaustive()
    generate(sys.stdout)
