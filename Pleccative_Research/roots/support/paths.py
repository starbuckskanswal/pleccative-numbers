"""Enumerate path histories with a fixed or variable sibling at each step.
A letter 0,1,2 specifies a ray. A star permits every ray, including changes
along an interval. A set of states counts as just one history.
"""
from itertools import product,combinations_with_replacement,permutations
from functools import lru_cache
from collections import Counter

F=[0,1]
for _ in range(70):F.append(F[-1]+F[-2])

@lru_cache(None)
def follow(state,x):
    plus=set()
    minus=set()
    for a,b in state:
        for r in (range(3) if x=='*' else [x]):
            if r!=b:plus.add((r,b))
            if r!=a:minus.add((a,r))
    return [tuple(sorted(z)) for z in (plus,minus) if z]

@lru_cache(None)
def number(state,x):
    return sum(number(k,x[1:]) for k in follow(state,x[0])) if x else 1

@lru_cache(None)
def capacity(path):
    choices=[('*',) if mixed else range(3) for mixed in path]
    return max(number(((0,1),),x) for x in product(*choices))

def shapes(n):
    T=[[],[None]]
    for m in range(2,n+1):
        layer=[]
        for a in range(1,m//2+1):
            if 2*a==m:layer.extend(combinations_with_replacement(T[a],2))
            else:layer.extend(product(T[a],T[m-a]))
        T.append(layer)
    return T

def budget(t,path=()):
    if t is None:return 0
    l,r=t
    return capacity(path)+budget(l,(r is not None,)+path)+budget(r,(l is not None,)+path)

def comb(t):
    return t is None or (t[0] is None and comb(t[1]))

def histories(a,b,R):
    if R[a]==R[b]:return []
    w=[0]*len(R)
    w[a]=1
    w[b]=-1
    L=[(R[a],R[b],w)]
    for i in range(max(a,b)+1,len(R)):
        K=[]
        for l,r,w in L:
            c=R[i]
            if c!=l:
                z=w[:];z[i]=-1;K.append((l,c,z))
            if c!=r:
                z=w[:];z[i]=1;K.append((c,r,z))
        L=K
    return [w for _,_,w in L]

def mismatch(P,w,j):
    if j==0 or j==8:return False
    return all(w[P[i]]==-w[P[j]] for i in range(max(0,j-2),min(9,j+3)) if i!=j)

def possible(n=9):
    # Fold positions in increasing order of exponent, with ray of position k = k mod 3.
    for bits in product(range(2),repeat=n-1):
        P=[0]
        for k,right in enumerate(bits,1):
            i=P[-1] if right else P[0]
            if i%3==k%3 or (k<n-1 and i%3==(k+1)%3):break
            P.insert(len(P) if right else 0,k)
        else:yield tuple(P)

def main():
    if not __debug__:raise RuntimeError("Assertions are required")
    for n,layer in enumerate(shapes(9)):
        if n<2:continue
        assert max(map(budget,layer))==F[n+2]-2
        other=max((budget(t) for t in layer if not comb(t)),default=0)
        print(n,'leaves,',len(layer),'shapes, maximum',F[n+2]-2,'non-fold maximum',other)
    assert other==84
    for a in range(2,23):
        for b in range(2,23):
            for k in range(20):
                assert 2*(F[a+b+k+2]-F[k+4])>=F[k+5]*(F[a+2]+F[b+2]-4)
    # Quotient by reversal and exchange of the first two leaves.
    orders=[]
    for P in permutations(range(9)):
        if P.index(0)>P.index(1) or P[0]>P[-1]:continue
        v=sum(F[10-max(a,b)]for a,b in zip(P,P[1:]))
        if v>84:
            assert P.index(1)==P.index(0)+1 and v<=87
            orders.append(P)
    # Distinct first rays may be relabelled to 0,1. All others are free.
    colours=[(0,1)+R for R in product(range(3),repeat=7)
             if len(histories(0,1,(0,1)+R))>84-53]
    assert len(orders)==224 and len(colours)==2
    raw=Counter()
    endpoint=Counter()
    equality=set()
    for P,R in product(orders,colours):
        H=[histories(a,b,R) for a,b in zip(P,P[1:])]
        v=sum(map(len,H))
        if v<=84:continue
        raw[v]+=1
        u=sum(not mismatch(P,w,j) and not mismatch(P,w,j+1)
              for j,L in enumerate(H) for w in L)
        endpoint[u]+=1
        assert u<=84
        if v==87:
            # Name the first two leaves so the ray sequence is cyclic.
            U=tuple(1-i if i<2 else i for i in P) if R[3]==1 else P
            V=tuple(R[1-i if i<2 and R[3]==1 else i]for i in range(9))
            assert all(V[i]==V[i%3]for i in range(9))
            equality.update((U,U[::-1]))
    assert equality==set(possible()) and len(equality)==16
    print('High uncoloured fold orders:',len(orders),'ray lists:',len(colours))
    print('High counts before the ratio test:',dict(sorted(raw.items())))
    print('Corresponding endpoint caps:',dict(sorted(endpoint.items())))
    print('Normalized equality candidates including reversals:',len(equality))

if __name__=='__main__':main()
