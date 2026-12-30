"""Exact signs at the first crossing and both later zeros of c+a-b.
Also test all three zeros of z-d. Standard library only.
Run python bothcuts.py to generate bothcuts.csv after extracting the archive.
These are tests of the bounding chains. No pleccative root count is inferred.
"""
from pathlib import Path
from fractions import Fraction as Q
from math import prod
from collections import Counter
import csv,io
from ratios import TAILS

HERE=Path(__file__).resolve().parent
ORDERS=((4,3,0,1),(4,3,1,0))
TAIL_WEIGHTS=(Q(1,2**40),Q(1,2**160))+(Q(1,2**320),)*4

def isolate(poly,lo,hi,bits=144):
    # A sign-changing zero. Uniqueness is proved from the global root counts.
    neg=poly(lo)<0
    assert poly(lo)*poly(hi)<0 and lo>0
    while (hi-lo)*2**bits>1:
        m=(lo+hi)/2
        v=poly(m)
        if v==0:return m,m
        if (v<0)==neg:lo=m
        else:hi=m
    assert poly(lo)*poly(hi)<0
    return lo,hi

def signed_sum(coeff,ends):
    low=sum(c*(a if c>0 else b) for c,(a,b) in zip(coeff,ends,strict=True))
    high=sum(c*(b if c>0 else a) for c,(a,b) in zip(coeff,ends,strict=True))
    assert low<=high
    if low>0:return 1
    if high<0:return -1
    raise ArithmeticError("Sign not separated")

def variation(v):
    return sum(i!=j for i,j in zip(v,v[1:]))

def check_order(p,k):
    x=Q(k,1024)
    w=(Q(1),Q(1),x)+TAIL_WEIGHTS
    a,b,c,d,e=p[:5]
    assert a<d<b<c and a<e<b and x>w[3]
    g=lambda t:w[2]*t**c+t**a-t**b
    left=lambda t:w[2]*t**c-t**a+t**b-w[3]*t**d
    right=lambda t:g(t)-w[3]*t**d
    # Find a rational point in g<0, then one past the last crossing.
    mid=next(Q(j,1024) for j in range(1025,4097) if g(Q(j,1024))<0)
    end=Q(4)
    while right(end)<=0:end*=2
    assert g(end)>0
    one=Q(1)
    alpha=isolate(g,one,mid)
    beta=isolate(g,mid,end)
    # At both g zeros right=-d. Strict signs of g at the chosen
    # interval endpoints are not needed if the zero is itself rational.
    left0=isolate(left,Q(1,2),one)
    before=isolate(right,one,alpha[0])
    after=isolate(right,beta[1],end)
    intervals=[left0,(one,one),before,alpha,beta,after]
    assert all(i[1]<j[0] for i,j in zip(intervals,intervals[1:]))
    # Each row gives the two incident prefixes at the indicated cut.
    L=(-1,1,1,-1,1)
    R=(1,-1,1,-1,1)
    N=(1,-1,1,1,-1)
    Lm=L[:4]+(-1,)
    Rm=R[:4]+(-1,)
    cuts=[(L,Lm),(Lm,Rm),(Rm,R),(R,N),(N,R),(R,Rm)]
    count=0
    signatures=[]
    for j,(lo,hi) in enumerate(intervals):
        ends=[(lo**i,hi**i) for i in p]
        def chain(word,ops):
            nonlocal count
            # On g=0 cancel c+a-b for the initial value only.
            # On z=d cancel z-d for that same initial value.
            coeff=[s*q for s,q in zip(word,w,strict=True)]
            erase=(3 if j in (3,4) else 0 if j==1 else 4)
            out=[signed_sum([0]*erase+coeff[erase:],ends)]
            for pos in ops:
                coeff=[v*(i-p[pos]) for v,i in zip(coeff,p,strict=True)]
                out.append(signed_sum(coeff,ends))
            count+=len(out)
            return out
        for ops in ORDERS:
            for tail in TAILS:
                jumps=[]
                for sign in (1,-1):
                    pair=[]
                    for pref in cuts[j]:
                        if sign<0 and pref in (Lm,Rm):
                            pref=pref[:4]+(1,)
                        pair.append(chain(pref+tuple(sign*t for t in tail),ops))
                    u,v=pair
                    if j==1:assert u==[1]*5 and v==[1,-1,1,-1,1]
                    if j in (3,4):assert u[2:]==v[2:]
                    if j in (0,2,5):assert u[1:]==v[1:]
                    jumps.append(variation(v)-variation(u))
                assert jumps==([4,4] if j==1 else [1,1] if j in (3,4) else [1,0]),(p,j,jumps)
                signatures.append(sum(jumps))
    assert count==720 and sum(signatures)==90
    return intervals,count

def csv_text():
    buf=io.StringIO()
    out=csv.writer(buf,lineterminator='\n')
    cuts=['left_H','r','right_H_1','alpha','beta','right_H_2']
    out.writerow(list('abcdefghi')+['bound_before','k','signs']+
                 [name+suffix for name in cuts for suffix in ('_lo','_hi')])
    stats=Counter()
    with (HERE/'ratios.csv').open() as f:
        for row in csv.DictReader(f):
            val=int(row['bound'])
            if val<=120:continue
            p=tuple(int(row[i]) for i in 'abcdefghi')
            k=int(row['k_over_1024_numerator'])
            I,n=check_order(p,k)
            stats[val]+=1
            out.writerow(p+(val,k,n)+tuple(t for endpoints in I for t in endpoints))
    assert stats=={121:20,122:19}
    return buf.getvalue()

if __name__=='__main__':
    if not __debug__:raise RuntimeError("Enable Python assertions")
    print(csv_text(),end='')
