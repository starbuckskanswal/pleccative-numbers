"""Generate and check integer-only ray-change witnesses for 16 fold orders.
Run with --write to regenerate certificates. The default verifies the CSV
directly without relying on the signed polynomial construction.
"""
from paths import possible,histories
from fractions import Fraction as Q
from pathlib import Path
from collections import Counter
from itertools import pairwise
import csv,sys

folder=Path(__file__).resolve().parent
R=tuple(k%3 for k in range(9))
fields='order k left_n left_shift right_n right_shift ray_L ray_R'.split()
expected=[34,21,13,8,5,3,2,1]

def design(P):
    p=[P.index(i)for i in range(9)]
    w=[0]
    X=[]
    for k,j in enumerate(p[1:],1):
        side=1 if j>p[0] else -1
        b=P[j-side]
        assert b<k
        z=0 if not X else (max(X)+1 if side>0 else min(X)-1)
        x=0 if not X else z+side*(2+w[b]-w[-1]+z*(p[b]-p[k-1]))
        assert not X or side*(x-z)>=2
        w.append(w[b]-side*x)
        X.append(x)
    return p,[v-min(w) for v in w],X

def ray(p,w,n,d):
    # At t=n*2^d remove a common power of 2.
    shift=[2*v+d*j for j,v in zip(p,w)]
    base=min(shift)
    masses=[n**j<<(h-base)for j,h in zip(p,shift)]
    c,m=0,0
    for a,v in zip(R,masses):
        if a==c:m+=v
        elif m>v:m-=v
        else:c,m=a,v-m
    assert m>0
    return c

def locate(p,w,x,S):
    # Find a short dyadic interval for a signed zero at scale 4^x.
    coeff=[0]*9
    for k,j in enumerate(p):coeff[j]=S[k]<<(2*w[k])
    def value(n,d):
        # Sign of the polynomial evaluated exactly at n*2^d.
        z=coeff[8]
        for j in range(7,-1,-1):
            if d<0:z=z*n+(coeff[j]<<(-d*(8-j)))
            else:z=(z*n<<d)+coeff[j]
        return z
    l,h,d=1,16,2*x-2
    assert value(l,d)>0>value(h,d)
    for j in range(4500):
        if j%24==0:
            a=ray(p,w,l,d)
            b=ray(p,w,h,d)
            if a!=b and j>16 and min(
                [abs(value(l,d)),abs(value(h,d))])>0:
                yield l,h,d,a,b
        mid=l+h
        l*=2
        h*=2
        d-=1
        z=value(mid,d)
        if z>0:l=mid
        elif z<0:h=mid
        else:l,h=2*mid-1,2*mid+1;d-=1
    raise ValueError((p,w,x,S,l.bit_length(),a,b))

def generate(P):
    p,w,X=design(P)
    for j,(a,b) in enumerate(pairwise(P)):
        k=max(a,b)
        H=histories(a,b,R)
        streams=[]
        for S in H:
            # Replay the prefix in fold order. At each comparison the
            # exponent nearest the new extreme wins in the whole window.
            win=0
            prefix=[1]
            for t in range(1,k):
                nearer=abs(p[t]-p[k])<abs(p[win]-p[k])
                if R[t]==R[win]:
                    prefix.append(1)
                elif nearer:
                    prefix=[-x for x in prefix]+[1]
                else:
                    prefix.append(-1)
                if nearer:win=t
            assert win==min(a,b)
            S[:k]=[S[win]*x for x in prefix]
            assert all(S)
            streams.append(locate(p,w,X[k-1],S))
        bounds=[next(stream)for stream in streams]
        for _ in range(300):
            U=sorted((Q(l)*Q(2)**d,Q(h)*Q(2)**d,i)for i,(l,h,d,*_)in enumerate(bounds))
            bad=set()
            for (_,a,u),(b,_,v) in pairwise(U):
                if a>=b:bad.update((u,v))
            if not bad:break
            for u in bad:bounds[u]=next(streams[u])
        else:raise AssertionError('Tree brackets overlap')
        for _,_,i in U:
            l,h,d,a,b=bounds[i]
            yield [''.join(map(str,P)),k,l,d,h,d,a,b]

def write():
    with (folder/'brackets.csv').open('w',newline='') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(fields)
        for P in possible():out.writerows(generate(P))
    with (folder/'weights.csv').open('w',newline='') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(['order']+['p'+str(k)for k in range(9)]+['b'+str(k)for k in range(9)])
        for P in possible():
            p,w,_=design(P)
            out.writerow([''.join(map(str,P))]+p+w)

def verify():
    if not __debug__:raise RuntimeError('Assertions are required')
    cases={}
    with (folder/'weights.csv').open() as f:
        for q in csv.DictReader(f):
            P=tuple(map(int,q['order']))
            p=[int(q['p'+str(i)])for i in range(9)]
            w=[int(q['b'+str(i)])for i in range(9)]
            assert p==[P.index(i)for i in range(9)]
            by_power=[w[i]for i in P]
            assert all(2*y-x-z>=3 for x,y,z in zip(by_power,by_power[1:],by_power[2:]))
            assert P not in cases
            cases[P]=(p,w,[],Counter())
    assert set(cases)==set(possible()) and len(cases)==16
    with (folder/'brackets.csv').open() as f:
        for q in csv.DictReader(f):
            P=tuple(map(int,q['order']))
            p,w,brackets,counts=cases[P]
            k,l,a,h,b,L,H=[int(q[v])for v in fields[1:]]
            u,v=l*Q(2)**a,h*Q(2)**b
            assert 0<u<v and (not brackets or brackets[-1][1]<u)
            assert ray(p,w,l,a)==L and ray(p,w,h,b)==H and L!=H
            brackets.append((u,v))
            counts[k]+=1
    for p,w,brackets,counts in cases.values():
        assert len(brackets)==87 and [counts[i] for i in range(1,9)]==expected
    print("Verified 16 integer weight lists and 1,392 disjoint ray-change brackets across them.")
    print("Each list gives 87 distinct positive radii. Counts by insertion step:",expected)

if __name__=='__main__':
    if '--write' in sys.argv:write()
    verify()
