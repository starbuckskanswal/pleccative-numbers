"""Certify a level-count bound for any positive final coefficient, using only integers.
Run with Python 3.10+. Coefficients of each real polynomial are in ascending order.
"""
from math import gcd
from functools import lru_cache
from itertools import product
from collections import Counter,defaultdict
from fractions import Fraction as Q
from decimal import Decimal,localcontext,ROUND_FLOOR,ROUND_CEILING
from pathlib import Path
import csv,sys

EXAMPLES={
    'symmetric':(1,300,18000,216000,486000,216000,18000,300,1),
    'sparse_scale':(4000<<240,4000<<240,800<<240,41<<240,1<<224,1<<192,1<<144,1<<80,1),
    'quartic':(1<<160,10<<160,21<<160,10<<160,1<<160,1<<144,1<<112,1<<64,1)
}

def primitive(c):
    g=gcd(*c)
    return tuple(x//g for x in c)

def minus_remainder(a,b):
    r=list(a)
    while len(r)>=len(b):
        k=len(r)-len(b)
        z=r[-1] if b[-1]>0 else -r[-1]
        r=[y*abs(b[-1]) for y in r]
        for j,v in enumerate(b):
            r[j+k]-=z*v
        assert r[-1]==0
        while r and not r[-1]:
            r.pop()
        if r:
            r=list(primitive(r))
    return tuple(-v for v in r)

def changes(seq):
    s=[a>0 for a in seq if a]
    return sum(x!=y for x,y in zip(s,s[1:]))

@lru_cache(None)
def sturm(c):
    seq=[c,tuple(i*c[i]for i in range(1,len(c)))]
    while len(seq[-1])>1:
        r=minus_remainder(seq[-2],seq[-1])
        if not r:
            raise ArithmeticError('A repeated factor needs a separate check')
        seq.append(r)
    return changes(r[0]for r in seq)-changes(r[-1]for r in seq)

def evaluate(c,m,s):
    # Return the polynomial at m/2^s times a positive denominator.
    v=0
    for k,a in enumerate(reversed(c)):
        v=m*v+(a<<(s*k))
    return v

@lru_cache(None)
def brackets(c,bits):
    n=sturm(c)
    if n==0:
        return ()
    for fine in range(5):
        shift=24+fine
        grid=[k<<z for z in range(145) for k in range(1<<fine,2<<fine)]
        values=[evaluate(c,u,shift)for u in grid]
        exact=[m for m,v in zip(grid,values) if v==0]
        spans=[(m,h,a<0) for m,h,a,b in zip(grid,grid[1:],values,values[1:]) if a*b<0]
        if len(exact)+len(spans)==n:
            break
    else:
        raise ArithmeticError(f'Insufficient brackets for {c}')
    assert bits>=shift
    roots=[(m<<(bits-shift),)*2 for m in exact]
    for lo,hi,negative in spans:
        lo<<=bits-shift
        hi<<=bits-shift
        while hi-lo>1:
            mid=(lo+hi)//2
            v=evaluate(c,mid,bits)
            if v==0:
                lo=hi=mid
                break
            if (v<0)==negative:
                lo=mid
            else:
                hi=mid
        roots.append((lo,hi))
    roots.sort()
    assert all(0<a<=b for a,b in roots)
    assert all(b<u for (_,b),(u,_)in zip(roots,roots[1:]))
    return tuple(roots)

def candidates(weights):
    d=len(weights)
    polynomials=set()
    for j in range(1,d):
        for tail in product((-1,1),repeat=j):
            c=tuple(v*s for v,s in zip(weights,(1,)+tail))
            polynomials.add(primitive(c))
            if j==d-1:
                polynomials.add(primitive(tuple((d-i)*a for i,a in enumerate(c))))
    return sorted(polynomials)

def coincident(c,p,ab,bits):
    a,b=ab
    if a==b:
        return evaluate(c,a,bits)==evaluate(p,a,bits)==0
    while p:
        c,p=p,minus_remainder(c,p)
    return len(c)>1 and evaluate(c,a,bits)*evaluate(c,b,bits)<0

def partition(polynomials,bits):
    labels=defaultdict(list)
    for c in polynomials:
        for ab in brackets(c,bits):
            labels[ab].append(c)
    intervals=sorted(labels)
    assert all(b<u for (_,b),(u,_)in zip(intervals,intervals[1:]))
    for ab,items in labels.items():
        for c in items[1:]:
            assert coincident(items[0],c,ab,bits), 'Separation requires more precision'
    return intervals,sum(map(len,labels.values()))

def direction(w,m,bits):
    # Evaluate the actual prefix, and the sign of tL'(t)-dL(t).
    d=len(w)
    den=[(v*m**j)<<((d-1-j)*bits)for j,v in enumerate(w)]
    ray,L,delta=0,den[0],-d*den[0]
    for j,b in enumerate(den[1:],1):
        grad=(j-d)*b
        if ray==j%3:
            L+=b
            delta+=grad
        elif L>b:
            L-=b
            delta-=grad
        else:
            ray,L,delta=j%3,b-L,grad-delta
        assert L>0
    assert delta
    return ray,1 if delta>0 else -1

def peak_bounds(w,ab,bits,factor):
    # Multiplication by the common scale 2^(bits*(d-1)) clears term denominators.
    a,b=ab
    d=len(w)
    left=[(v*a**j)<<((d-1-j)*bits)for j,v in enumerate(w)]
    right=[(v*b**j)<<((d-1-j)*bits)for j,v in enumerate(w)]
    delta=sum(right)-sum(left)
    r=0
    l=left[0]
    for j,x in enumerate(left[1:],1):
        if j%3==r:
            l+=x
        elif x>l:
            l=x-l
            r=j%3
        else:
            l-=x
    assert l>delta
    return (factor*Q((l-delta)<<bits,b**d),factor*Q((l+delta)<<bits,a**d))

def outward(v,digits,rounding):
    with localcontext() as ctx:
        ctx.prec=digits
        ctx.rounding=rounding
        return str(Decimal(v.numerator)/Decimal(v.denominator))

def peak_table(w,peaks,bits,name,factor):
    records=[]
    for r,cut in peaks:
        low,high=peak_bounds(w,cut,bits,factor)
        records.append((low,high,r,cut))
    records.sort()
    assert all(h<p for (_,h,_,_),(p,_,_,_)in zip(records,records[1:]))
    for digits in (16,32,64,128,200):
        result=[]
        for i,(lo,hi,r,(a,b)) in enumerate(records,1):
            s=outward(lo,digits,ROUND_FLOOR)
            t=outward(hi,digits,ROUND_CEILING)
            assert Q(s)<=lo<=hi<=Q(t)
            result.append([name,len(w),i,'ABC'[r],s,t,a,b,bits])
        if all(Q(x[5])<Q(y[4]) for x,y in zip(result,result[1:])):
            return result
    raise ArithmeticError('Overlapping peak enclosures')

def run(w,bits):
    polynomials=candidates(w)
    intervals,occ=partition(polynomials,bits)
    limits=[0]+[b for a,b in intervals]
    rights=[a for a,b in intervals]+[intervals[-1][1]+2]
    runs=[]
    peaks=[]
    for i,(a,b) in enumerate(zip(limits,rights)):
        assert a<b
        current=direction(w,a+b,bits+1)
        if not runs or runs[-1]!=current:
            if runs and current[0]==runs[-1][0]:
                assert runs[-1][1]==1 and current[1]==-1
                peaks.append((current[0],intervals[i-1]))
            runs.append(current)
    totals=[sum(x!=r for x,s in runs) for r in range(3)]
    # Extreme powers govern the endpoint at 0 and the endpoint at infinity.
    assert runs[0]==(0,-1) and runs[-1]==((len(w)-1)%3,-1)
    for (r,u),(s,v) in zip(runs,runs[1:]):
        if r!=s:
            assert u==-1 and v==1
    assert totals==[int(r!=0)+2*sum(j!=r for j,_ in peaks)for r in range(3)]
    return len(polynomials),occ,len(intervals),runs,totals,peaks

def main():
    if not __debug__:
        raise RuntimeError("Use normal Python with assertions enabled")
    table=[['family','added_power','bits','polynomials','root_occurrences','distinct_cuts',
            'monotone_pieces','bound_A','bound_B','bound_C','runs_in_increasing_radius']]
    events=[['family','added_power','rank','peak_ray','lambda_lower','lambda_upper',
             'radius_lower_numerator','radius_upper_numerator','dyadic_denominator_power']]
    expected={5:[16,11,19],6:[32,27,19],7:[32,53,45],8:[74,53,87]}
    for name,W in EXAMPLES.items():
        bits=96 if name=='symmetric' else 560
        for d in range(5,9):
            w=primitive(W[:d])
            factor=Q(4000 if name=='sparse_scale' else 1,w[0])
            pol,occ,unique,runs,totals,peaks=run(w,bits)
            assert totals==expected[d]
            entries=peak_table(w,peaks,bits,name,factor)
            events.extend(entries)
            code=' '.join('ABC'[r]+('+'if s>0 else '-')for r,s in runs)
            table.append([name,d,bits,pol,occ,unique,len(runs),*totals,code])
            print(name,d,pol,occ,unique,len(runs),totals,flush=True)
    assert len(events)==346
    for filename,rows in [('levels.csv',table),('critical_values.csv',events)]:
        path=Path(__file__).with_name(filename)
        if '--write' in sys.argv:
            with path.open('w',newline='')as f:
                csv.writer(f,lineterminator='\n').writerows(rows)
        with path.open(newline='')as f:
            assert list(csv.reader(f))==[list(map(str,r))for r in rows]
if __name__=='__main__':
    main()
