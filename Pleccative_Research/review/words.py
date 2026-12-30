"""Independent finite checks for the bracketing ball, order constraint and weighted cells."""
from functools import cache
from itertools import product,combinations_with_replacement as multisets
from math import prod
from collections import Counter
R = range(3)
O = (0,0)
def op(x,y):
    (i,a),(j,b)=sorted((x,y),key=lambda p:p[1])
    if i==j: return (j,b+a)
    return O if a==b else (j,b-a)
@cache
def free(X):
    if not X: return {O}
    if len(X)==1: return {X[0]}
    out=set()
    for i,p in enumerate(X):
        if i and X[i-1]==p: continue
        for j in range(i+1,len(X)):
            if j>i+1 and X[j]==X[j-1]: continue
            v=op(p,X[j])
            rest=X[:i]+X[i+1:j]+X[j+1:]
            out.update(free(tuple(sorted(rest+(v,))) if v!=O else rest))
    return out
@cache
def fixed(X):
    if len(X)==1: return {(X[0],1)}
    return {op(x,y) for j in range(1,len(X)) for x in fixed(X[:j]) for y in fixed(X[j:])}
def ball(word):
    t=[sum(a for r,a in word if r==j) for j in R]
    mass=sum(t)
    return {(i if a else 0,a) for i in R for a in range(mass%2,mass+1,2)
            if all((a if j!=i else -a)<=mass-2*t[j] for j in R)}
def arithmetic():
    unit=0
    for k in range(1,17):
        for xs in multisets([(i,1) for i in R],k):
            assert free(xs)==ball(xs)
            unit+=1
    print("Unit multisets, size 1 to 16:",unit)
    free.cache_clear()
    total=0
    for k in range(1,7):
        for xs in multisets(list(product(R,(1,2,3))),k):
            out=free(xs)
            assert out<=ball(xs)
            m=min(sum(a for r,a in xs if r==i) for i in R)
            assert max(a+b if r!=t else abs(a-b) for r,a in out for t,b in out)==2*m
            total+=1
    print("Weighted multisets, size 1 to 6:",total)
    free.cache_clear()
    total=0
    for k in range(1,11):
        for xs in product(R,repeat=k):
            assert (O in fixed(xs))==(k%2==0 and 2*max(Counter(xs).values())<=k)
            total+=1
    print("Ordered unit words, size 1 to 10:",total)
    fixed.cache_clear()
    total=0
    for k in range(1,7):
        for xs in multisets(range(1,5),k):
            w=sum(xs)
            subset=any(sum(a*b for a,b in zip(xs,mask))*2==w for mask in product(range(2),repeat=k))
            assert subset==(O in free(tuple((0,a) for a in xs)+((1,w),(2,w))))
            total+=1
    print("PARTITION multisets of sizes 1 to 6:",total)
    free.cache_clear()

def fib(k):
    a,b=0,1
    for _ in range(k): a,b=b,a+b
    return a

def preimage(y,step):
    t,b=y
    r,a=step
    if b and t!=r: return [(t,b+a)]
    if b==a: return [O]
    if b>a: return [(r,b-a)]
    return [(j,a-b) for j in R if j!=r]

def cells(word):
    targets=set()
    K=[]
    for s in reversed(word):
        r,a=s
        K.append(1+sum(i==r and 0<b<a for i,b in targets))
        targets={z for y in targets|{O} for z in preimage(y,s)}
    return K[::-1]

def naive(word):
    counts=[]
    for j,(r,a) in enumerate(word):
        m=1
        for b in range(1,a):
            y=(r,b)
            for s in word[j+1:]:
                y=op(y,s)
                if y==O:
                    m+=1
                    break
        counts.append(m)
    return counts

def check_cells():
    total=0
    for n in range(1,6):
        for w in product(list(product(R,range(1,4))),repeat=n):
            K=cells(w)
            assert K==naive(w)
            assert all(v<=fib(n-i+2)-1 for i,v in enumerate(K))
            assert sum(K)<=fib(n+4)-n-3
            r,a=zip(*w)
            sharp=(all(r[i] not in r[max(0,i-2):i] and
                        (i==n-1 or a[i]>sum(a[i+1:i+3])) for i in range(n)))
            assert sharp==(sum(K)==fib(n+4)-n-3)
            total+=1
    print("Inverse fibres versus forward evaluation, n=1 to 5:",total)
    for n in (5,24):
        a=[fib(n-i+2)-1 for i in range(n)] if n==5 else [2**(n-i-1) for i in range(n)]
        K=cells([(i%3,u) for i,u in enumerate(a)])
        print("n, cells",n,sum(K))
        assert sum(K)==fib(n+4)-n-3
        for i in range(n):
            b=a.copy()
            b[i]=sum(a[i+1:i+3])
            if b[i]>0:
                assert sum(cells([(j%3,v) for j,v in enumerate(b)]))<sum(K)
    print("Single-equality boundary checks passed.")
if __name__=="__main__":
    assert __debug__
    arithmetic()
    check_cells()
