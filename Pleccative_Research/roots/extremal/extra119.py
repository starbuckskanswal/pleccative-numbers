"""Further checks on the 204 tree/order pairs that appear at cutoff 119."""
from collections import defaultdict
from crossing import comb_code, switch_pairs, score, linear_table

def V(w,o,J=()):
    p=[o.index(j) for j in range(9)]
    r=[w[j]*(-1)**sum(p[j]<p[k] for k in J) for j in o if j not in J]
    return sum(a!=b for a,b in zip(r,r[1:]))

def small(t,rows,order):
    n=len(rows)
    o=tuple(order)
    if n==21:
        # Two mixed pairs sharing one colour. Try flipping the second pair.
        for _ in range(5):
            assert isinstance(t[0],int)
            t=t[1]
        L,R=t
        assert len(set(L))==len(set(R))==2 and len(set(L)|set(R))==3
        eq=switch_pairs(rows,(7,8),6)
        return score(o,linear_table(eq))
    if n==28:
        for _ in range(3):
            assert isinstance(t[0],int)
            t=t[1]
        for c,(a,b) in t:
            assert len({a,b,c})==3
        masks={}
        for w in rows:
            assert w[4]==-w[5] and w[7]==-w[8]
            masks[w[:4]+(w[6],)]=w
        assert len(masks)==8
        return sum(12+V(w,o,(4,5,7,8)) for w in masks.values())
    assert n==31 and comb_code(t)=='ABCABACBA'
    colours=[]
    while not isinstance(t,int):
        colours.append(t[0])
        t=t[1]
    colours.append(t)
    m=([7,8] if colours[7]==colours[5] else [8,7])+[6,5,4,3,2,1,0]
    o=tuple(m.index(j) for j in order)
    if o.index(0)>o.index(1):o=o[::-1]
    a,b,c,d=[o.index(i) for i in range(4)]
    G=1+(c>b)
    H=5 if c<b else 4 if c<d else 3
    tails=defaultdict(list)
    for w in rows:
        w=tuple(w[j]*w[6] for j in m)
        tails[w[5:]].append(w)
    result=0
    assert sorted(map(len,tails.values()))==[2]*2+[3]*5+[4]*3
    for L in tails.values():
        w=L[0]
        assert all(v[2]==1 and v[0]==-v[1] for v in L)
        if len(L)==2:
            assert L[0][2:]==L[1][2:]
            result+=4+V(w,o,(0,1))
        elif len(L)==3:
            assert len({v[4] for v in L})==1
            assert {(v[0],v[3]) for v in L}=={(-1,-1),(1,-1),(1,1)}
            result+=5+G+V(w,o,(0,1,3))
        else:
            assert {v[3] for v in L}=={-1}
            assert len({(v[0],v[4]) for v in L})==4
            result+=5+H+V(w,o,(0,1,4))
    return result
