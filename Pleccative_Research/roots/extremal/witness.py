"""Exact ray-change and isolation certificates. Standard library, Python 3.10+.
All terms use the ray indexed by the power modulo three. Every fold is left to
right, starting at degree zero. Decimal approximations are for display only.
"""
from fractions import Fraction as Q
from itertools import product
from collections import Counter
from decimal import Decimal, localcontext
from pathlib import Path
import csv,sys

SIMPLE=(1,2,1,1,1,1,1,1,1)
STRONG=(1,300,18000,216000,486000,216000,18000,300,1)
SAMPLES=(400,426,427,430,434,435,436,438,445,453,455,457,460,
         500,535,540,547,555,570,590,597,600,640,680,800,1100)
KNOTS=(1,8,40,200,1000,5000,25000,125000,1000000) # thousandths
RAYS="+|-"
BITS=190

def terms(weights,p,q):
    """Radii at p/q scaled by q^8."""
    return tuple(w*p**j*q**(8-j) for j,w in enumerate(weights))

def fold(a):
    ray,r=0,a[0]
    for j,v in enumerate(a[1:],start=1):
        k=j%3
        if k==ray:
            r+=v
        elif r>v:
            r-=v
        else:
            ray,r=k,v-r
    return RAYS[ray] if r else "0",r

def simple():
    rows=[]
    for p in SAMPLES:
        ray,r=fold(terms(SIMPLE,p,1000))
        assert r>0 and (not rows or rows[-1][1]!=ray)
        rows.append((p,ray,r))
    assert len(rows)==26
    return rows

def evaluate(coeff,p,q):
    # Homogeneous Horner evaluation of q^8 P(p/q).
    v=coeff[-1]
    factor=q
    for a in coeff[-2::-1]:
        v=v*p+a*factor
        factor*=q
    return v

def decimal(z):
    with localcontext() as ctx:
        ctx.prec=32
        return str(Decimal(z.numerator)/Decimal(z.denominator))

def strong():
    for j,k in enumerate(KNOTS):
        a=terms(STRONG,k,1000)
        assert 2*a[j]>sum(a)
    hits=[]
    all_boxes=[]
    for j,(start,end) in enumerate(zip(KNOTS,KNOTS[1:])):
        for eps in product((-1,1),repeat=8):
            s=(1,)+eps
            if s[j]==s[j+1]:continue
            poly=tuple(w*sign for w,sign in zip(STRONG,s))
            # One simple signed-polynomial root in this open cell by Descartes.
            q=1000<<BITS
            L,H=start<<BITS,end<<BITS
            for _ in range(BITS):
                m=(L+H)//2
                y=s[j]*evaluate(poly,m,q)
                if y>0:L=m
                elif y<0:H=m
                else:
                    L,H=m-1,m+1
                    break
            assert s[j]*evaluate(poly,L,q)>0>s[j]*evaluate(poly,H,q)
            left,right=terms(STRONG,L,q),terms(STRONG,H,q)
            x,u=fold(left)
            y,v=fold(right)
            assert u and v
            lo,hi=Q(L,q),Q(H,q)
            assert hi-lo<Q(1,10**50)
            all_boxes.append((lo,hi))
            # The true magnitude can move by at most the sum of input errors.
            # Thus a ray switch proves a root, and u > error proves none.
            err=sum(right)-sum(left)
            if x!=y:
                assert u<=err and v<=err
                hits.append((lo,hi,j,x,y,''.join('+' if i>0 else '-' for i in s)))
            else:
                assert u>err
    assert len(all_boxes)==1024
    assert len(hits)==87
    hits.sort()
    assert all(a[1]<b[0] for a,b in zip(hits,hits[1:]))
    assert [Counter(z[2] for z in hits)[j] for j in range(8)]==[34,21,13,8,5,3,2,1]
    return hits

def main():
    out=Path(sys.argv[1] if len(sys.argv)>1 else '.')
    out.mkdir(parents=True,exist_ok=True)
    data=simple()
    print('Simple witness:',len(data)-1,'disjoint signalled intervals')
    with (out/'probes25.csv').open('w',newline='') as f:
        wr=csv.writer(f)
        wr.writerow(['p_for_t=p/1000','ray','radius_times_1000_to_power_8'])
        wr.writerows(data)
    hits=strong()
    print('Dominant witness:',len(hits),'roots after checking 1024 signed candidates')
    print('Counts by cell:',[sum(row[2]==j for row in hits) for j in range(8)])
    print('Smallest gap lower bound:',decimal(min(b[0]-a[1] for a,b in zip(hits,hits[1:]))))
    with (out/'roots87.csv').open('w',newline='') as f:
        wr=csv.writer(f)
        wr.writerow(['root','cell','lower_exact','upper_exact','left_ray','right_ray','signs_low_to_high','approximation'])
        for k,(a,b,j,x,y,s) in enumerate(hits,1):
            wr.writerow([k,j,str(a),str(b),x,y,s,decimal((a+b)/2)])

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use regular Python with assertions enabled')
    main()
