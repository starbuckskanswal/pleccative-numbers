"""Dyadic witnesses for every normalized equality case.
No solver is needed to check the distributed brackets. Use --build to rebuild them.
"""
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
import csv,sys
folder=Path(__file__).resolve().parent

def weights(order):
    # A term of index j has length 2^(-b[j])*t^j. Successive outside
    # terms are kept in decreasing order on each previously formed band.
    b={order[0]:0,order[1]:0}
    times=[0]
    for i in range(2,len(order)):
        x,y=order[i],order[i-1]
        sign=1 if x>max(b) else -1
        z=x-sign
        assert z in b
        b[x]=max([b[z]+max(sign*h for h in times)+4]+
                 [b[y]+(x-y)*h+abs(x-y)+1 for h in times[:-1]])
        times.append(sign*(b[x]-b[z]))
    return tuple(b[j] for j in range(len(order)))

def terms(b,m,s):
    # At t=m*2^s use one positive common scaling factor.
    shifts=[i*s-x for i,x in enumerate(b)]
    base=min(shifts)
    return [m**j<<(h-base) for j,h in enumerate(shifts)]

def value(order,labels,amounts):
    r=None
    p=0
    for i,c in zip(order,labels):
        u=amounts[i]
        if r==c:
            p+=u
        elif p>u:
            p-=u
        elif u>p:
            r,p=c,u-p
        else:
            r,p=None,0
    return r

def verify(order,labels,b,rows):
    n=len(b)
    assert sorted(order)==list(range(n)) and len(labels)==n
    theta=[y-x for x,y in zip(b,b[1:])]
    assert all(y-x>=4 for x,y in zip(theta,theta[1:]))
    for j,h in enumerate(theta):
        for s,i in [(h-1,j),(h+1,j+1)]:
            amounts=terms(b,1,s)
            assert 2*amounts[i]>sum(amounts)
    assert len(rows)==87
    last=Q(0)
    counts=Counter()
    for g,a,z,s in rows:
        low,high=Q(a)*Q(2)**s,Q(z)*Q(2)**s
        assert last<=low<high
        assert Q(2)**(theta[g]-1)<=low<high<=Q(2)**(theta[g]+1)
        left=value(order,labels,terms(b,a,s))
        right=value(order,labels,terms(b,z,s))
        assert left and right and left!=right
        counts[g]+=1
        last=high
    return tuple(counts[j]for j in range(n-1))

def equations(order,labels,b,g,h):
    # Build possible target lengths by undoing the later single-leaf additions.
    k=max(order.index(g),order.index(g+1))
    old=order[:k]
    new=order[k]
    A=terms(b,1,h)
    U=[0]*9
    r=None
    for i,c in zip(old,labels):
        u=sum(x*y for x,y in zip(U,A))
        if r==c:
            U[i]=1
        elif u>A[i]:
            U[i]=-1
        else:
            U=[-x for x in U]
            U[i]=1
            r=c
    D=U[:]
    D[new]=-1
    assert r!=labels[k] and r==labels[order.index(2*g+1-new)]
    targets=[(None,[0]*9)]
    for i in range(8,k,-1):
        newtargets=[]
        for pref,word in targets:
            if not pref or pref==labels[i]:
                for c in 'ABC':
                    if c!=labels[i]:
                        v=[-x for x in word]
                        v[order[i]]=1
                        newtargets.append((c,v))
            else:
                v=word[:]
                v[order[i]]=1
                newtargets.append((pref,v))
        targets=newtargets
    for c,word in targets:
        if c in (None,r,labels[k]):
            sign=-1 if c==r else 1
            eq=[x+sign*y for x,y in zip(D,word)]
            assert all(abs(x)==1 for x in eq)
            yield eq

def isolate(b,h,g,eq):
    # Bisect in y=t/2^h on [1/2,2]. A signed test isolates one radius.
    c=[s*a for s,a in zip(eq,terms(b,1,h))]
    depth=max(abs(x).bit_length() for x in c)+22
    def ev(m,s):
        v=0
        for k,x in enumerate(reversed(c)):
            v=v*m+(x<<(k*s))
        return v
    lo,hi=1,4
    sign=1 if ev(lo,1)>0 else -1
    assert sign*ev(lo,1)>0 and sign*ev(hi,1)<0
    for s in range(2,depth+1):
        mid=lo+hi
        z=sign*ev(mid,s)
        if z==0:
            d=depth-s
            return g,(mid<<d)-1,(mid<<d)+1,h-depth
        if z>0:
            lo,hi=mid,hi*2
        else:
            lo,hi=lo*2,mid
    return g,lo,hi,h-depth

def build(order,labels,b):
    out=[]
    for g,h in enumerate(y-x for x,y in zip(b,b[1:])):
        out.extend(sorted(isolate(b,h,g,eq) for eq in equations(order,labels,b,g,h)))
    return out

def main():
    if not __debug__:
        raise RuntimeError('Use normal Python with assertions enabled')
    with (folder/'equality_cases.csv').open(newline='') as f:
        cases=list(csv.DictReader(f))
    assert len(cases)==16
    target=folder/'root_brackets.csv'
    building='--build' in sys.argv
    weights_table=[['case','order','labels','exponents_b_in_power_order']]
    if building:
        archive=[['case','gap','left_integer','right_integer','binary_shift']]
    else:
        with target.open(newline='')as f:
            prior=list(csv.reader(f))[1:]
        assert len(prior)==1392
    for case in cases:
        tag=case['peel_from_root']
        o=tuple(map(int,case['exponents_in_fold_order'].split()))
        labels=case['rays_in_fold_order']
        b=weights(o)
        weights_table.append([tag,' '.join(map(str,o)),labels,' '.join(map(str,b))])
        if building:
            rows=build(o,labels,b)
            archive.extend([[tag,*r]for r in rows])
        else:
            rows=[tuple(map(int,r[1:]))for r in prior if r[0]==tag]
        assert verify(o,labels,b,rows)==tuple(map(int,case['bounds_by_gap'].split()))
    if building:
        with target.open('w',newline='')as f:csv.writer(f,lineterminator='\n').writerows(archive)
        with (folder/'weights.csv').open('w',newline='')as f:csv.writer(f,lineterminator='\n').writerows(weights_table)
    with (folder/'weights.csv').open(newline='')as f:
        assert list(csv.reader(f))==weights_table
    print('Direct endpoint verification: 16 folds, 87 disjoint brackets in each, 1392 roots certified.')
if __name__=='__main__':
    main()
