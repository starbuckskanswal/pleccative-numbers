"""Audit every cyclic exponent order at the 119 cutoff, using exact arithmetic.
Columns record sufficient bounds, not observed root counts. The analytic
arguments that justify the deductions are in the paper.
"""
import csv,io
from math import prod
from itertools import permutations
from fractions import Fraction as Q
from collections import Counter
import crossing as cr, grouped, refine as rf, firstzero as fz
from ratios import TAILS
from extra119 import V

def first_zero(p,o):
    # Verify scope and disjointness of the first-zero deductions.
    a,b,c,d,e=p[:5]
    k=p.index(0)
    assert k>=5 and a<d<b<c and a<e<b and cr.loss(p)==0
    used=set()
    for eta in (1,-1):
        u=(1,1,-1,eta)
        t=(1,-1,1,-eta)
        w=rf.groups[fz.invert(u)][0]
        before=[w[j] if j>=2 else -1 for j in o]
        after=[w[j]*(-1 if a<p[j]<b else 1) for j in o if j>=2]
        assert after[0]*after[-1]==before[0]*before[-1]
        support={fz.invert(u)}
        if u[k-5]>0:
            support.add(u)
        else:
            assert k in (7,8) and t[k-5]>0
            support.update((t,fz.invert(t)))
        assert not (used & support)
        used.update(support)
    extra=next((t for t in TAILS if t[k-5]<0),None)
    if extra:
        assert not (used & {extra,fz.invert(extra)})
    else:
        assert k==5 and all(t not in used and fz.invert(t) not in used for t in TAILS)
    return 2+int(extra is not None)

def left_piece(p,o):
    assert p[5]==0
    words=[(-1,1,1,-1,1)+fz.invert(t) for t in TAILS]
    var=tuple(V(w,o) for w in words)
    if min(var)<=3:return ('Descartes',var)
    a,b,c,d,e=p[:5]
    cap=Q((b-a)*(b-d)*(b-e),(c-a)*(c-d)*(c-e))
    def derivative(k,ops):
        return tuple(words[k][j]*prod(p[j]-m for m in ops) for j in o)
    if p==(1,4,8,3,2,0,5,6,7):
        assert cap==Q(1,35)
        assert TAILS[0][:3]==TAILS[1][:3] and TAILS[0][3]==-TAILS[1][3]
        den=prod(p[8]-m for m in (a,d,e))
        limit=Q((b-a)*(b-d)*(b-e),den)
        assert den==120 and limit==Q(1,20)
        assert derivative(2,[e])==(2,1,0,-1,2,3,4,-5,6)
        assert cap+5*limit<1
        return ('one_operator',var)
    assert p==(3,6,8,5,4,0,1,2,7) and cap==Q(1,10)
    assert derivative(1,[4,1,0])==(0,0,4,6,0,-20,60,126,224)
    assert 20*cap<6
    return ('three_operators',var)

def audit(p,o,J,W,local):
    a,b,c,d,e=p[:5]
    A,B,C=[(j-d)*(j-e) for j in (a,b,c)]
    M=abs(B-A)
    assert cr.loss(p)==0
    z=None
    var=(None,)*3
    def row(tag,v):
        assert v<=119
        return p+(W,local,J,z,tag,*var,v)
    if c<b:
        assert J==120
        order4=[i for i in o if i<4]
        def changes(w):return sum(w[i]!=w[j] for i,j in zip(order4,order4[1:]))
        left=changes((-1,1,1,-1))
        right=changes((1,-1,1,-1))
        if left+right<5:
            return row('D_variations',J-3*(5-left-right))
        assert left+right==5 and c<a
        assert C<0 or (b-c)*M>(b-a)*A or (a-c)*M>(b-a)*B
        return row('crossing',J-6)
    assert max(d,e)<b
    z=rf.test(p)
    if z<=119:return row('separate',z)
    if a==6:
        assert (a,b,c)==(6,7,8) and {d,e}=={1,2}
        assert (A,B,C,M)==(20,30,42,10)
        assert Q(M,C)==Q(5,21)
        assert 6*Q(5,21)>1 and 7*Q(5,21)-1==Q(2,3)>Q(256,729)
        return row('first_derivative',J-6)
    saving=first_zero(p,o)
    if J-saving<120:return row('first_zero',min(z,J-saving))
    assert J==122 and saving==2
    tag,var=left_piece(p,o)
    return row(tag,J-3)

def csv_text():
    fz.check_patterns()
    code='ABCABCABC'
    plan=cr.blocks(code)
    groups=grouped.plan(rf.S,(0,1,2,3))
    local=cr.prepare([(w,I,{0:0,2:4,3:7}[len(I)]) for I,L in groups.items() for w in L])
    M=grouped.matrix(rf.S)
    buf=io.StringIO()
    out=csv.writer(buf,lineterminator='\n')
    out.writerow(list('abcdefghi')+['W','local','J','split_endpoint','method','V1','V2','V3','upper'])
    counts=Counter()
    hist=Counter()
    for p in permutations(range(9)):
        if p[0]>p[1]:continue
        o=tuple(p.index(i) for i in range(9))
        J=cr.combined(p,o,plan,code)
        if J<120:continue
        hist[J]+=1
        W=sum(M[x][y] for x,y in zip(o,o[1:]))
        v=cr.adjusted(o,local)
        if min(W,v)<120:continue
        row=audit(p,o,J,W,v)
        out.writerow(row)
        counts[row[13]]+=1
    assert hist=={120:1166,121:67,122:52},hist
    assert counts==dict(D_variations=566,crossing=304,separate=189,first_derivative=23,
                        first_zero=133,Descartes=6,one_operator=1,three_operators=1),counts
    return buf.getvalue()

if __name__=='__main__':
    if not __debug__:raise RuntimeError("Enable assertions")
    print(csv_text(),end='')
