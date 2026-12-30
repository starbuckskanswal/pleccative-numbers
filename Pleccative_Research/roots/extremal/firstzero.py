"""Audit the first-zero argument on all remaining orders.
The mathematical inequalities are proved in the paper. These tests certify the
finite hypotheses needed to use them and the disjointness of the deductions.
"""
from pathlib import Path
from collections import Counter
import io,csv
from ratios import TAILS
from refine import groups
import crossing

HERE=Path(__file__).resolve().parent

def invert(w):
    return tuple(-i for i in w)

def check_patterns():
    # Before the first zero of a pair the signs are opposite. The chain
    # initially negative needs a nonpositive sum, the other a nonnegative sum.
    for m,n in ((0,1),(-1,0),(0,0)):
        assert min(1,(m==0 and m+n<=0)+(n==0 and m+n>=0))<(m==0)+(n==0)
    for k in (-1,1):
        u=(1,1,-1,k)
        t=(1,-1,1,-k)
        assert t in TAILS
        P,Q,R=(groups[v] for v in (invert(u),u,invert(t)))
        assert len(P)==2 and len(Q)==3 and len(R)==3
        assert {w[:5] for w in P}=={(-1,1,1,-1,1),(1,-1,1,-1,1)}
        assert {w[:5] for w in Q}=={(-1,1,1,-1,-1),(1,-1,1,-1,-1),(1,-1,1,1,-1)}
        assert (-1,1,1,-1,1)+invert(t) in R
        assert tuple(a+b for a,b in zip(invert(u),invert(t)))==(-2,0,0,0)
    assert len(groups)==10 and sum(map(len,groups.values()))==34
    for t in TAILS:
        assert len(groups[t])==5 and len(groups[invert(t)])==3
        assert (-1,1,1,-1,1)+t in groups[t]
        assert (-1,1,1,-1,1)+invert(t) in groups[invert(t)]

def read(name):
    with (HERE/name).open() as f:
        return {tuple(int(q[j]) for j in 'abcdefghi'):q for q in csv.DictReader(f)}

def identify(t):
    return ''.join('+' if x>0 else '-' for x in t)

def csv_text():
    check_patterns()
    data=read('ratios.csv')
    raw=read('frontier.csv')
    plan=crossing.blocks('ABCABCABC')
    results=Counter()
    buf=io.StringIO()
    out=csv.writer(buf,lineterminator='\n')
    out.writerow(list('abcdefghi')+['constant','before','joint','mode_plus','mode_minus',
                 'extra_negative_tail','loss','upper'])
    for p,q in data.items():
        v=int(q['bound'])
        if v<=120:continue
        a,b,c,d,e=p[:5]
        i=p.index(0)
        assert i>=5 and a<d<b<c and a<e<b
        order=tuple(p.index(j) for j in range(9))
        assert crossing.loss(p)==0
        score=crossing.combined(p,order,plan,'ABCABCABC')
        assert score==int(raw[p]['combined']) and v<=score<=122
        # Verify that no endpoint parity discount has already been used on P.
        used=set()
        modes=[]
        for k in (1,-1):
            u=(1,1,-1,k)
            t=(1,-1,1,-k)
            w=groups[invert(u)][0]
            after=[w[j]*(-1 if a<p[j]<b else 1) for j in order if j>=2]
            before=[w[j] if j>=2 else -1 for j in order]
            assert after[0]*after[-1]==before[0]*before[-1]
            support={invert(u)}
            if u[i-5]>0:
                support.add(u)
                modes.append('PQ')
            else:
                assert i in (7,8) and t[i-5]>0
                support.update((t,invert(t)))
                modes.append('PR')
            assert not (used & support)
            used.update(support)
        # One further disjoint block suffices. If H(r)<=0 each of the
        # three blocks saves at least one by counting the cuts of H.
        extra=next((t for t in TAILS if t[i-5]<0),None)
        if extra:
            assert not (used & {extra,invert(extra)})
        assert (extra is None)==(i==5)
        loss=2+int(extra is not None)
        bound=min(v,score-loss)
        assert bound<=120
        out.writerow(p+('abcdefghi'[i],v,score,*modes,
                        identify(extra) if extra else '',loss,bound))
        results[v,bound]+=1
    assert sum(results.values())==39
    assert sum(n for (v,b),n in results.items() if v==122)==19
    return buf.getvalue()

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable Python assertions')
    print(csv_text(),end='')
