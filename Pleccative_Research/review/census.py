"""Fresh exact solver for the fixed octic. No import of manuscript routines or tables.
All indices are exponents and all intervals are rational. Run with assertions enabled.
"""
from collections import Counter
from functools import cache
from itertools import combinations, product
from sympy import Poly, Rational, ZZ, symbols

x = symbols("x")
W = (401, 1632, 4477, 7534, 9490, 8255, 5374, 2186, 577)
I = range(9)
R = range(3)
ALL = 511
DEN = 1 << 130

def roots(coeff):
    p = Poly.from_list(coeff[::-1], x, domain=ZZ)
    for (l,h),m in p.intervals(inf=0, eps=Rational(1,DEN)):
        if h == 0:
            continue
        assert l > 0 and m == 1
        yield int(l*DEN), -int((-h*DEN)//1)

def separated(items):
    items.sort()
    assert all(v[1]<w[0] for v,w in zip(items,items[1:]))
    return items

def scaled(k):
    return [w*k**i*DEN**(8-i) for i,w in enumerate(W)]

def signs():
    ties = []
    for a,b in combinations(R,2):
        for l,h in roots([w*((i%3==a)-(i%3==b)) for i,w in enumerate(W)]):
            lo,hi = [[sum(scaled(k)[r::3]) for r in R] for k in (l,h)]
            c = 3-a-b
            good = lo[a] > hi[c]
            assert good or hi[a] < lo[c]
            ties.append((l,h,a,b,good))
    print("Flat pair ties (decimal locators only)")
    for l,h,a,b,good in separated(ties):
        print("%.12f" % (l/DEN), "ABC"[a]+"ABC"[b], "top" if good else "hidden")
    assert len(ties)==15 and sum(v[-1] for v in ties)==12
    cand = []
    for s in product((-1,1), repeat=8):
        e = s+(1,)
        coeff = [a*b for a,b in zip(e,W)]
        assert Poly.from_list(coeff[::-1],x,domain=ZZ).is_irreducible
        for l,h in roots(coeff):
            cand.append((l,h,e))
    separated(cand)
    assert len(cand)==358
    separated([t[:2] for t in ties]+[c[:2] for c in cand])
    pos = [0]*512
    for j,(l,h,e) in enumerate(cand):
        u,v = scaled(l),scaled(h)
        low = [min(a*t,b*t) for a,b,t in zip(u,v,e)]
        high = [max(a*t,b*t) for a,b,t in zip(u,v,e)]
        # Prove every proper nonempty signed restriction strictly positive or negative.
        for mask in range(1,ALL):
            ids = [i for i in I if mask>>i&1]
            if sum(low[i] for i in ids)>0:
                pos[mask] |= 1<<j
            else:
                assert sum(high[i] for i in ids)<0
        assert sum(low)<=0<=sum(high)
    print("256 irreducible octics. Unique signed candidates",len(cand),"proper signs decided",len(cand)*510)
    return pos,cand

def census(pos,ordered):
    # At an admissible node the signed sum equals the physical radius up to sign.
    # The three bit vectors encode exact admissibility on the three output rays.
    def splits(s):
        a = (s-1)&s
        while a:
            b = s^a
            if (a&-a)==(s&-s) and (not ordered or a < (b&-b)):
                yield a,b
            a = (a-1)&s
    @cache
    def table(s):
        if s.bit_count()==1:
            r = (s.bit_length()-1)%3
            return {tuple((1<<358)-1 if k==r else 0 for k in R):1}
        states = Counter()
        for a,b in splits(s):
            opp = pos[a]^pos[b]
            left = opp & ~(pos[s]^pos[a])
            right = opp ^ left
            bs = table(b)
            for va,na in table(a).items():
                ua = va[0]|va[1]|va[2]
                for vb,nb in bs.items():
                    ub = vb[0]|vb[1]|vb[2]
                    state = tuple((va[k]&vb[k]&~opp) |
                              (va[k]&(ub^vb[k])&left) |
                              (vb[k]&(ua^va[k])&right) for k in R)
                    states[state] += na*nb
        return states
    tally = Counter()
    for a,b in splits(ALL):
        assert pos[a]^pos[b]==(1<<358)-1
        bs = table(b)
        for va,na in table(a).items():
            ua = va[0]|va[1]|va[2]
            for vb,nb in bs.items():
                ok = (ua & (vb[0]|vb[1]|vb[2])) & ~((va[0]&vb[0])|(va[1]&vb[1])|(va[2]&vb[2]))
                tally[ok] += na*nb
    hist = Counter()
    union = 0
    for mask,n in tally.items():
        hist[mask.bit_count()] += n
        union |= mask
    print("Ordered" if ordered else "Free order", "trees / union / #sets / incidences / maximum / attaining it")
    facts = (sum(hist.values()),union.bit_count(),len(tally),sum(k*v for k,v in hist.items()),max(hist),hist[max(hist)])
    print(*facts)
    print("Histogram from 1 to 21:",[hist[k] for k in range(1,22)])
    assert 0 not in hist and max(hist)==21
    expected = ([358,0,420,0,528,0,80,0,12,0,16,0,8,0,4,0,0,0,0,0,4] if ordered else
        [165988,159546,567868,428662,374961,166164,108456,29498,15874,4914,3640,256,478,430,222,16,2,0,2,0,48])
    assert [hist[k] for k in range(1,22)]==expected
    assert union.bit_count()==(76 if ordered else 286)
    table.cache_clear()
    return tally

if __name__=="__main__":
    assert __debug__
    pos,candidates = signs()
    for order in (True,False):
        census(pos,order)
