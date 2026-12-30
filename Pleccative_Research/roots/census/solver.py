"""Exact binary roots on a ray for positive integer weights in ascending degree.
Ray labels are 0 = positive, 1 = pleccative, 2 = negative. Python 3.10+.
"""
import itertools
from fractions import Fraction
from functools import lru_cache
from math import lcm, prod
from collections import defaultdict
import sympy as sp

T = sp.Symbol("t")
W = (401,1632,4477,7534,9490,8255,5374,2186,577)
C = (0,1,2,0,1,2,0,1,2)

def join(a,b):
    i,x=a
    j,y=b
    if i==j: return i,x+y
    if x>y: return i,x-y
    if y>x: return j,y-x
    return 0,0

def evaltree(tree,points):
    if isinstance(tree,int): return points[tree]
    return join(evaltree(tree[0],points),evaltree(tree[1],points))

def ordered(start,end):
    if end==start+1:
        yield start
    for k in range(start+1,end):
        for a in ordered(start,k):
            for b in ordered(k,end):
                yield (a,b)

def label(tree):
    if isinstance(tree,int): return str(tree)
    return '('+label(tree[0])+' '+label(tree[1])+')'

def size(m):
    """Number of unordered trees on the labels in bitmask m."""
    return prod(range(1,2*m.bit_count()-2,2))

@lru_cache(None)
def splits(m):
    # The child containing the highest label is always first.
    a=(m-1)&m
    k=0
    out=[]
    while a>m//2:
        b=m^a
        out.append((a,b,k,size(b)))
        k+=size(a)*size(b)
        a=(a-1)&m
    assert k==size(m)
    return out

def unrank(m,k):
    if not 0<=k<size(m): raise ValueError("Tree index out of range")
    if m.bit_count()==1: return m.bit_length()-1
    for a,b,start,width in reversed(splits(m)):
        if k>=start:
            i,j=divmod(k-start,width)
            return unrank(a,i),unrank(b,j)

def tree_ids(points):
    """Indices of trees having radius <= the supplied error at their root.
    A subtree value stores the splits producing it. Expand matching ranks lazily.
    Construct proper-subset states only. Stream the full-set matches.
    """
    def expand(ways):
        if ways is None:
            yield 0
        else:
            for base,width,left,right in ways:
                for u in expand(left):
                    for v in expand(right):
                        yield base+width*u+v
    values,eps=points
    full=(1<<len(values))-1
    tab=[None]*full
    for m in range(1,full):
        if m.bit_count()==1:
            tab[m]={values[m.bit_length()-1]:None}
            continue
        d=defaultdict(list)
        for a,b,start,width in splits(m):
            for (i,x),left in tab[a].items():
                for (j,y),right in tab[b].items():
                    v=(i,x+y) if i==j else (i,x-y) if x>y else (j,y-x) if y>x else (0,0)
                    d[v].append((start,width,left,right))
        tab[m]=d
    for a,b,start,width in splits(full):
        for (i,x),left in tab[a].items():
            for (j,y),right in tab[b].items():
                if (x+y if i==j else abs(x-y))<=eps:
                    yield from expand([(start,width,left,right)])

def spectrum(values):
    """Independent count-only DP. Stores subtree frequencies without ranks."""
    tab=[None]*(1<<len(values))
    for m in range(1,len(tab)):
        if m.bit_count()==1:
            tab[m]={values[m.bit_length()-1]:1}
            continue
        d=defaultdict(int)
        a=(m-1)&m
        while a:
            if a & (m & -m):
                for left,c in tab[a].items():
                    for right,e in tab[m^a].items():
                        d[join(left,right)]+=c*e
            a=(a-1)&m
        tab[m]=d
    return tab[-1]

def signs(n):
    return [s+(1,) for s in itertools.product((-1,1),repeat=n-1)]

def signed_forms(w):
    return [sp.Poly.from_list([a*b for a,b in zip(w,s)][::-1],T)
            for s in signs(len(w))]

def terms(w,L,H):
    """Integer arrays at rational endpoints with one common denominator."""
    v=lcm(L.denominator,H.denominator)
    d=len(w)-1
    def at(z):
        u=int(z*v)
        return tuple(x*u**j*v**(d-j) for j,x in enumerate(w))
    low,high=at(L),at(H)
    return low,high,sum(high)-sum(low),v**d

def candidates(w,digits=16):
    """Disjoint isolators for all positive signed roots. Tighten until
    all nonvanishing signed forms at the left endpoint exceed 3 errors.
    """
    if len(w)<2 or any(type(x)!=int or x<=0 for x in w):
        raise ValueError("Provide at least two strictly positive integer weights")
    P=signed_forms(w)
    S=signs(len(w))
    while True:
        boxes=sp.intervals(P,inf=0,strict=True,eps=sp.Rational(1,10**digits))
        out=[]
        for (a,b),which in boxes:
            L,H=Fraction(a),Fraction(b)
            low,high,E,den=terms(w,L,H)
            residual=[abs(sum(x*y for x,y in zip(low,s))) for s in S]
            if any(r<=3*E for k,r in enumerate(residual) if k not in which): break
            assert all(residual[k]<=E for k in which)
            out.append((L,H,sorted(which.items()),low,high,E,den))
        else:
            assert all(a[1]<b[0] for a,b in zip(out,out[1:]))
            return out
        digits*=2

def tags(c,ray):
    return tuple((i+j*ray)%3 for j,i in enumerate(c))
