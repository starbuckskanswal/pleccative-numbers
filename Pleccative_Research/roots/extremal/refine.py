"""Refine the 105 cyclic orders in frontier.csv by splitting and endpoint signs.
Run after frontier.py. Every operation is on an integer or a list of signs.
"""
from pathlib import Path
import io
from collections import defaultdict,Counter
import csv,upper,functools
t=functools.reduce(lambda x,y:(x,y),[1,2,3]*3)
S=sorted(tuple(v*w[2] for v in w) for w,_,ok in upper.expand(t) if ok)
groups=defaultdict(list)
for w in S:groups[w[5:]].append(w)
def test(p,ends=True):
    a,b,c,d,e=p[:5]
    assert a<b<c and max(d,e)<b
    order=sorted(range(9),key=lambda k:p[k])
    def V(w,ex=()):
        l=0;v=0
        for i in order:
            if i in ex:continue
            z=w[i]*(-1)**sum(p[i]<p[j] for j in ex)
            v+=z==-l
            l=z
        return v
    def gain(w,ex):
        if not ends:return 0
        # Only use savings at 0 by erasing powers in a fixed order.
        l=list(w)
        if len(ex)==4:
            # z<d and a>b for sufficiently small positive t. Both chains use +e.
            assert l[:4]==[-1,1,1,-1]
            l[4]=1
        old=l[order[0]]
        v=0
        for j in ex:
            for i in order:l[i]*=(p[i]>p[j])-(p[i]<p[j])
            m=next(l[k] for k in order if l[k])
            v+=int(old==m)
            old=m
        return v
    def small(L):
        if len(L)==1:return V(L[0])
        assert len(L) in (2,3)
        assert L[0][:2]==(-1,1) and L[1][:2]==(1,-1) and L[0][2:]==L[1][2:]
        w=L[0]
        value=4+V(w,(0,1))
        x=[-1 if k<2 else w[k] for k in order]
        pair=min(value-((value%2)!=(x[0]!=x[-1])),V(w)+V(L[1]),value-gain(w,(0,1)))
        if len(L)==2:return pair
        assert len(L)==3 and L[2][3]==1 and L[2][4:]==w[4:]
        return min(pair+V(L[2]),7+V(w,(3,0,1))-gain(w,(3,0,1)))
    total=0
    for k,L in groups.items():
        R=groups.get(tuple(-i for i in k),[])
        if len(R)==5:continue
        if len(L)==5:
            assert len(R)==3 and R[2][:5]==(1,-1,1,1,-1)
            both=23+sum(V(w,(4,3,0,1))-gain(w,(4,3,0,1)) for w in [L[0],R[0]])
            split=small(R[:2])+small(R[2:])+sum(small([s for s in L if s[4]==e]) for e in (1,-1))
            use=min(both,split)
        else:
            use=small(L)
        total+=use
    return total

def csv_text():
    root=Path(__file__).resolve().parent
    rows=list(csv.reader(io.StringIO((root/'frontier.csv').read_text())))
    assert len(rows)==106
    buf=io.StringIO()
    out=csv.writer(buf,lineterminator='\n')
    out.writerow(rows[0]+['split','endpoint','refined'])
    stats=Counter()
    for line in rows[1:]:
        p=tuple(map(int,line[:9]))
        u=test(p,False)
        v=test(p)
        m=min(int(line[12]),v)
        assert v<=u<=int(line[11])
        if m>120:
            assert p.index(0)>=5
            if m==122:assert p[2]==8
        stats[m]+=1
        out.writerow(line+[u,v,m])
    assert stats[121]==20 and stats[122]==24
    return buf.getvalue()

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable Python assertions')
    print(csv_text(),end='')
