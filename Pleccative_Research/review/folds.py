"""Octic zeros by piecewise propagation and exact rational root isolation.
No project code, project tables or candidate sign list is used.
"""
from functools import cache
from math import nextafter,inf
from sympy import QQ, Poly, Rational as Q, symbols
x = symbols("x")
fixed = [1,10,21,10,1]
def powers(*args): return [Q(1,1<<k) for k in args]
cases = {"S":[1,300,18000,216000,486000,216000,18000,300,1],
         "T":[4000,4000,800,41]+powers(16,48,96,160,240),
         "U":fixed+powers(16,48,96,160),
         "even":fixed+powers(16,32,48,64)}
start = (Q(0),Q(0))
@cache
def isolate(p):
    out=[]
    for (a,b),m in p.intervals(inf=0,eps=Q(1,10**116)):
        if b==0: continue
        assert m==1 and a>0
        out.append((a,b))
    return out

def pieces(p,lo,hi):
    # No cut is silently rounded or identified with an earlier boundary.
    bound = lo
    for a,b in isolate(p):
        if b < lo[0]: continue
        if hi and a>hi[1]: break
        assert bound[1]<a and (hi is None or b<hi[0]), (p,lo,hi,(a,b))
        yield bound,(a,b)
        bound=(a,b)
    yield bound,hi

def sign(p,l,h):
    t=l[1]+1 if h is None else (l[1]+h[0])/2
    v=p.eval(t)
    assert v!=0
    return 1 if v>0 else -1

def step(old,r,q):
    out=[]
    zeros=[]
    for l,h,s,p in old:
        if s==r:
            out.append((l,h,s,p+q))
        else:
            for a,b in pieces(p-q,l,h):
                z=sign(p-q,a,b)
                out.append((a,b,s if z>0 else r,(p-q)*z))
                if b!=h:
                    zeros.append(b)
    # Every interior zero is simple and changes ray. A cancellation
    # at any inherited cut would have failed the boundary test above.
    assert zeros==[u[1] for u,v in zip(out,out[1:]) if u[2]!=v[2]]
    return out,zeros

def height(p,a,d):
    l,h=a
    low=high=0
    for (i,),v in p.terms():
        low += v*(l if v>=0 else h)**i
        high += v*(h if v>=0 else l)**i
    assert low>0
    return low/h**d,high/l**d

def levels(name,parts,d):
    old=None
    peaks=[]
    for l,h,r,p in parts:
        derivative = p.diff()*Poly(x,x,domain=QQ)-d*p
        for a,b in pieces(derivative,l,h):
            s=sign(derivative,a,b)
            if old is None:
                assert (r,s)==(0,-1)
            elif (r,s)!=old:
                if r==old[0]:
                    assert (old[1],s)==(1,-1)
                    peaks.append((height(p,a,d),r))
                else:
                    assert (old[1],s)==(-1,1)
            old=(r,s)
    assert old[1]==-1
    vals = [(r!=0)+2*sum(k!=r for _,k in peaks) for r in range(3)]
    assert vals==[[16,11,19],[32,27,19],[32,53,45],[74,53,87]][d-5]
    print(name, "added power",d,"peaks",len(peaks),"maxima A,B,C",vals)
    if d==5 or (d==8 and name=="S"):
        hs=sorted(v for v,k in peaks if k!=2)
        assert hs[0][1]<hs[1][0]
        print("  two smallest C thresholds (rounded):",*[float(h[0]) for h in hs[:2]])
        if d==8:
            assert Q("1.411335916499348")<hs[0][0]<=hs[0][1]<Q("1.411335916499349")
    return len(peaks)

def check(name,ws):
    perm = [0,2,4,6,8,1,3,5,7] if name=="even" else range(9)
    parts = [(start,None,0,Poly(ws[0],x,domain=QQ))]
    counts=[]
    peakcount=0
    for i in range(1,9):
        if i>=5 and name!="even":
            peakcount+=levels(name,parts,i)
        parts,zeros=step(parts,i%3,Poly(ws[i]*x**perm[i],x,domain=QQ))
        counts.append(len(zeros))
    print(name, "successive root counts",counts)
    assert len(zeros)==(76 if name=="even" else 87)
    assert all(a[1]<b[0] for a,b in zip(zeros,zeros[1:]))
    if name=="S":
        gap=min(b[0]-a[1] for a,b in zip(zeros,zeros[1:]))
        print("Minimum gap lower bound (display rounded)",float(gap))
        def exact(d):return Q(*d.as_integer_ratio())
        rounded=set()
        for l,h in zeros:
            f=float(l)
            below=exact(nextafter(f,-inf))
            above=exact(nextafter(f,inf))
            assert (below+exact(f))/2<l<=h<(exact(f)+above)/2
            rounded.add(f)
        assert len(rounded)==74
        print("Distinct values rounded to double",len(rounded))
        assert gap>Q("2.24784955381738446e-23")
    return peakcount

if __name__=="__main__":
    assert __debug__
    count=sum(check(k,v) for k,v in cases.items())
    print("Total number of peaks",count)
    assert count==345
