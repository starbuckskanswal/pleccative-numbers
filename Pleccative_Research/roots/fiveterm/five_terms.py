"""Five arbitrary powers of span <= 8. Pure integer / rational computations.
Run normally with Python 3.10+. See the mathematical note for the arguments
that justify the finite reduction and discharge the two families of folds.
"""
from itertools import combinations, permutations
from math import prod, comb
from collections import Counter
from pathlib import Path
from fractions import Fraction as Q
import csv, sys
from quartic import CAP, systems, special, notation, chamber_max, matrix

def chain_rows(p,q,words,E):
    """Coefficient rows at u=1 after successive Euler derivatives.
    The left half uses the reciprocal polynomial. On the right use P itself.
    """
    result=[]
    for w in words:
        exps=tuple(E[-1]-k for k in E) if w[p]<0 else E
        rows=[]
        for k in range(5):
            v=[s*prod(j-r for r in sorted(exps)[:k])for j,s in zip(exps,w)]
            row=(v[p]+v[q],)+tuple(y for j,y in enumerate(v) if j not in (p,q))
            if any(row):
                rows.append(row)
        result.append(rows)
    return result

def extra_cut(p,q,words,E):
    """Left words on (0,1/2) and (1/2,1). Right words keep the Euler rows."""
    result=[]
    N=E[-1]
    for w in words:
        if w[p]>0:
            result.extend(chain_rows(p,q,[w],E))
            continue
        for L in (0,1):
            # t = (L+(L+1)x)/(2+2x), x>0. Clear (2+2x)^N.
            rows=[]
            for k in range(N+1):
                v=[]
                for j,s in zip(E,w):
                    term=sum(comb(j,a)*comb(N-j,k-a)*L**(j-a)*(L+1)**a
                             for a in range(min(j,k)+1))
                    v.append(s*2**(N-j)*term)
                row=(v[p]+v[q],)+tuple(y for j,y in enumerate(v)if j not in (p,q))
                if any(row):
                    rows.append(row)
            result.append(rows)
    return result

def wordset(*strings):
    return tuple(tuple(1 if c=='+' else -1 for c in s) for s in strings)

def sharp_examples():
    # ABCBA in the power order 1,2,0,m,n. At a sign-changing zero of h
    # the fourth prefix is on B and has precisely the length of the A term.
    ts=list(map(Q,['.35','.4','.47','.7','.99','.99999','1','1.01','2']))
    assert all(t<u for t,u in zip(ts,ts[1:]))
    for m,n in [(6,7),(6,8),(7,8)]:
        X=Q(6,25)
        Y=(n*X-1)/(n-m)+Q(1,10**5)
        Z=Y-X+Q(1,10**12)
        h=[(abs(X-t+t*t) if t<=1 else X+t-t*t)-Y*t**m+Z*t**n for t in ts]
        assert all((-1)**i*y>0 for i,y in enumerate(h))
        print('Missing-ray witness',m,n,'has eight sign changes. The value at 1 is',h[6])

def lift_bounds():
    best=Counter()
    # Entry n is the number of times a newly adjoined exponent lies outside
    # the previous interval. The flag affects both N and M.
    for init in combinations(range(9),5):
        support=set(init)
        for tail in permutations(sorted(set(range(9))-support)):
            a,b=init[0],init[-1]
            N,M=11,(8 if b-a>=7 else 7)
            for j in tail:
                flag=int(j<a or j>b)
                N,M=N+M+flag,N+flag
                a,b=min(a,j),max(b,j)
            assert N<=87
            best[init[-1]-init[0]]=max(N,best[init[-1]-init[0]])
    print('Upper estimates by initial exponent span:',dict(sorted(best.items())))

def compute(spec):
    key,kind,E=spec
    p,q,W=key
    rows=chain_rows(p,q,W,E)
    peak,number=chamber_max(rows)
    if E==(0,1,2,3,4):
        assert (peak,number)==chamber_max(matrix(*key))
    tag='none'
    after=peak
    extra=0
    if kind=='auxiliary':
        assert peak<=5
    elif peak>CAP[kind]:
        tag=special(*key,kind)
        if tag:
            assert (p,q)==(0,1) and len(W)==(5 if kind=='all' else 3)
            after=CAP[kind]
        else:
            assert kind=='missing' and (p,q)==(1,2) and peak==8
            assert W==wordset('+-+-+','+-++-','++--+')
            tag='half'
            after,extra=chamber_max(extra_cut(p,q,W,E))
            assert after<=8
    return [''.join(map(str,E)),p,q,' '.join(map(notation,W)),kind,number,peak,tag,extra,after]

def main():
    if not __debug__:
        raise RuntimeError('Use normal Python with assertions enabled')
    keys,counts=systems()
    exponents=[(0,)+p for p in combinations(range(1,9),4)]
    jobs=[(key,kind,E) for key,types in sorted(keys.items()) for kind in sorted(types) for E in exponents]
    assert len(keys)==59 and len(jobs)==4130
    # Extra two-word calculation for m<n and the first branch of the
    # hand proof. The same sides and cut apply to these two words.
    jobs.extend(((0,1,wordset('-++-+','+-+-+')),'auxiliary',E) for E in exponents)
    if '--serial' in sys.argv:
        records=list(map(compute,jobs))
    else:
        from multiprocessing import Pool
        with Pool(4) as pool:
            records=pool.map(compute,jobs,chunksize=6)
    stats=Counter(row[7] for row in records)
    print('Checks including 70 auxiliary two-word bounds',len(records),dict(stats))
    assert stats=={'none':3906,'abcde':140,'abced':140,'half':14}
    exceptions=[r[0]for r in records if r[4]=='missing' and r[-1]>7]
    print('Supports still admitting eight marked crossings',exceptions)
    assert sorted(exceptions)==['01267','01268','01278']
    tab=[['exponents','p_index','q_index','oriented_words','type','open_cells','initial_bound',
          'refinement','extra_cut_cells','final_bound']]+records
    path=Path(__file__).with_name('five_terms.csv')
    if '--write' in sys.argv:
        with path.open('w',newline='') as f:
            csv.writer(f,lineterminator='\n').writerows(tab)
    with path.open(newline='') as f:
        assert list(csv.reader(f))==[list(map(str,r)) for r in tab]
    sharp_examples()
    lift_bounds()
if __name__=='__main__':
    main()
