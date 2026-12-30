"""Reconstruct every 116 from the noncyclic tree screen with signed subtree constraints.
Bits, with the first leaf at bit zero, mark negative orientations.
"""
from itertools import combinations, product
from functools import cache
from collections import Counter
if not __debug__: raise RuntimeError("Enable Python assertions.")

@cache
def parse(name):
    stack=[]
    count=0
    for x in name:
        if x in "ABC":
            stack.append((count,x))
            count+=1
        elif x==')': stack[-2:]=[(stack[-2],stack[-1])]
        else: assert x=="("
    assert count==9 and len(stack)==1
    return stack[0]

def sign(w,j):
    return 1-2*((w>>j)&1)

def traces(t,w,top=False):
    # Return label, orientation, subtree mask, and all necessary inequalities.
    # An inequality (m,s) requires s times the word restricted to m to be >=0.
    if type(t[0]) is int:
        j,c=t
        yield c,sign(w,j),1<<j,frozenset()
        return
    for a,i,m,X in traces(t[0],w):
        for b,j,n,Y in traces(t[1],w):
            if a==b and i==j and not top:
                yield a,i,m|n,X|Y
            if a!=b and i!=j:
                if top: yield None,None,m|n,X|Y
                else:
                    yield a,i,m|n,X|Y|{(m|n,i)}
                    yield b,j,m|n,X|Y|{(m|n,j)}
@cache
def accepted(t):
    return {w for w in range(256) if any(traces(t,w,True))}
@cache
def necessary(t,w,m):
    paths=list(traces(t,w,True))
    return bool(paths) and all((m,1) in x[-1] for x in paths)

def checkcase(name,p):
    t=parse(name)
    assert sorted(p)==list(range(9))
    order=sorted(range(9),key=p.__getitem__)
    def V(w,mask=0):
        prev=None
        flips=total=0
        for i in order:
            if mask>>i&1:flips^=1
            else:
                now=((w>>i)&1)^flips
                if prev is not None: total+=now!=prev
                prev=now
        return total
    W=accepted(t)
    assert len(W) in (21,24)
    q=t
    for i in range(4):
        assert q[0][0]==i
        q=q[1]
    plans=[]
    if len(W)==24:
        assert q[0][0][0]==4 and q[0][1][0]==5
        assert q[1][0][0]==6 and q[1][1][0][0]==7 and q[1][1][1][0]==8
        assert len({q[1][0][1],q[1][1][0][1],q[1][1][1][1]})==3
        plans.append((384,4))
    else:
        assert q[0][0]==4
        q=q[1]
        if type(q[0][0]) is int:
            assert q[0][0]==5 and q[1][0][0]==6 and q[1][1][0][0]==7 and q[1][1][1][0]==8
            labels={q[1][0][1],q[1][1][0][1],q[1][1][1][1]}
            assert len(labels)==2 and q[0][1] not in labels
            plans.append((448,7))
        else:
            L,R=({x[1] for x in pair} for pair in q)
            assert len(L)==len(R)==2 and len(L&R)==1
            plans.extend(((96,6),(384,6)))
    for mask,fee in plans:
        pivot=6 if fee==4 else 0
        canon=lambda w: w if sign(w,pivot)==1 else w^511
        left={canon(w) for w in W}
        assert len(left)==len(W)
        singles=[]
        bound=0
        while left:
            w=min(left)
            left.remove(w)
            if (w^mask) not in left:
                bound+=V(w)
                singles.append(w)
                continue
            left.remove(w^mask)
            raw=V(w)+V(w^mask)
            pair=fee+V(w,mask)
            if fee==4:
                endpoints=sign(w|mask,order[0])!=sign(w|mask,order[-1])
                pair-=(pair+endpoints)%2
            bound+=min(raw,pair)
            if raw<=pair:singles.extend((w,w^mask))
        if bound<=115:return "direct"
        if bound!=116:continue
        for w,u in combinations(singles,2):
            if fee==4 and ((w^u)&384)==384:
                # The two assigned words lie on opposite sides of the inner equality.
                m=w^u
                if 2*m.bit_count()+V(w,m)<V(w)+V(u):return "opposite sides"
            for j in (order[0],order[-1]):
                a=w if sign(w,j)>0 else w^511
                b=u if sign(u,j)>0 else u^511
                if V(a)+V(b) and necessary(t,a,a^b) and necessary(t,b,a^b):
                    return "first zero"
    raise AssertionError((name,p))

def verify(log):
    rows=[]
    for line in log.splitlines():
        if line.startswith('CASE '):
            _,name,p=line.split()
            rows.append((name,tuple(map(int,p))))
    assert rows and len(set(rows))==len(rows)
    hist=Counter(checkcase(n,p) for n,p in rows)
    print("Reconstructed outside cases",len(rows),dict(hist))
    return rows
