"""Integer root counts for four specified three-ray folds. Python 3.10+.

Uses every signed octic, Sturm's theorem and interval sign determination.
Does not import the earlier verifier, signed-word table or its intervals.
"""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd
from pathlib import Path
import csv, sys

EXAMPLES = {
    'symmetric': [1,300,18000,216000,486000,216000,18000,300,1],
    'weak_dominance_fails': [4000<<240,4000<<240,800<<240,41<<240,
                             1<<224,1<<192,1<<144,1<<80,1],
    'quartic_extension': [1<<160,10<<160,21<<160,10<<160,1<<160,
                           1<<144,1<<112,1<<64,1],
    'even_seed': [1<<64,1<<48,10<<64,1<<32,21<<64,1<<16,10<<64,1,1<<64],
}
NATURAL=tuple(range(9))
ORDERS={'even_seed':(0,2,4,6,8,1,3,5,7)}

def negative_remainder(p, q):
    # Polynomials in ascending order. Each step multiplies by a POSITIVE
    # factor before eliminating the leading term. This preserves signs.
    r = list(p)
    while r and len(r) >= len(q):
        k = len(r)-len(q)
        a, b = abs(q[-1]), r[-1] if q[-1]>0 else -r[-1]
        r = [a*v for v in r]
        for j,v in enumerate(q):
            r[k+j] -= b*v
        assert not r[-1]
        while r and not r[-1]:
            r.pop()
        if r:
            d = gcd(*r)
            r = [v//d for v in r]
    return [-v for v in r]

def variations(values):
    s = [v>0 for v in values if v]
    return sum(a!=b for a,b in zip(s,s[1:]))

def sturm_positive(p):
    seq = [p,[j*v for j,v in enumerate(p) if j]]
    while len(seq[-1])>1:
        r = negative_remainder(*seq[-2:])
        if not r:
            raise ArithmeticError("Repeated factor. This check expects square-free examples.")
        seq.append(r)
    return variations(f[0] for f in seq)-variations(f[-1] for f in seq)

def sign_at(p, n, e):
    # Value at n/2^e times 2^(e*degree).
    s = 0
    for j,v in enumerate(reversed(p)):
        s = n*s+(v << (e*j))
    if not s:
        raise ArithmeticError("Dyadic zero encountered. Subdivision must handle it explicitly.")
    return 1 if s>0 else -1

def prefixes(p, lo, hi, e, order):
    # Bound each prefix in two ways. At a signed zero a prefix equals
    # minus its complementary suffix, even for an inadmissible word.
    deg = len(p)-1
    bounds = []
    for j,v in enumerate(p):
        a,b = (v*lo**j << (e*(deg-j))), (v*hi**j << (e*(deg-j)))
        bounds.append((min(a,b),max(a,b)))
    a = b = 0
    left, right = map(sum,zip(*bounds))
    signs = []
    for j in order[:-1]:
        l,h=bounds[j]
        a += l
        b += h
        left -= l
        right -= h
        low, high = max(a,-right), min(b,-left)
        assert low<=high
        if low<=0<=high:
            return None
        signs.append(1 if low>0 else -1)
    return signs

def compatible(p, signs):
    # For each prefix, its actual magnitude must be the absolute value of
    # its signed coordinate. A new sign must agree exactly for equal rays.
    ray = 0
    for j in range(1,len(p)):
        same_direction = (signs[j-1]>0)==(p[j]>0)
        if same_direction != (ray==j%3):
            return False
        if j < len(signs) and signs[j] != signs[j-1]:
            ray = j%3
    return True

def isolate(p, target):
    # Any target disjoint sign changes exhaust the positive roots, by Sturm.
    # This grid is only a way to find witnesses. Failure stops the program.
    for fine in range(5):
        e = 16+fine
        grid = [(k+(1<<fine))<<j for j in range(130) for k in range(1<<fine)]
        signs = [sign_at(p,n,e) for n in grid]
        spans = [(a,b,x) for a,b,x,y in zip(grid,grid[1:],signs,signs[1:]) if x!=y]
        assert len(spans)<=target
        if len(spans)==target:
            return spans,e
    raise ArithmeticError("Grid did not exhibit all positive roots.")

def count(w, name):
    order=ORDERS.get(name,NATURAL)
    assert tuple(sorted(order))==NATURAL
    entries = []
    counts = Counter()
    accepted_words = set()
    candidates = 0
    for s in product((-1,1),repeat=8):
        p = [a*b for a,b in zip(s+(-1,),w)]
        total = sturm_positive(p)
        candidates += total
        spans,base = isolate(p,total)
        for lo,hi,side in spans:
            e = base
            for step in range(1100):
                sig = prefixes(p,lo,hi,e,order)
                if sig is not None:
                    if not compatible([p[i]for i in order],sig):
                        break
                    # Resolve a tight isolation interval for each accepted zero.
                    if step>=300:
                        word = ''.join('+' if v>0 else '-' for v in p)
                        entries.append((Fraction(lo,1<<e),Fraction(hi,1<<e),word))
                        accepted_words.add(word)
                        counts[word]+=1
                        break
                mid = lo+hi
                lo *= 2
                hi *= 2
                e += 1
                if sign_at(p,mid,e)==side:
                    lo = mid
                else:
                    hi = mid
            else:
                raise ArithmeticError("Could not decide all intermediate signs.")
    entries.sort()
    assert all(x[1]<y[0] for x,y in zip(entries,entries[1:]))
    print(f"{name}: 256 square-free signed octics, {candidates} candidate occurrences, "
          f"{len(entries)} distinct accepted roots from {len(accepted_words)} words.")
    print("  roots per accepted word -> number of words",dict(sorted(Counter(counts.values()).items())))
    return entries

def main():
    if not __debug__:
        raise RuntimeError("Run Python with assertions enabled.")
    out = [['example','index','signed_word','lower_num','lower_den','upper_num','upper_den']]
    words={}
    for label,weights in EXAMPLES.items():
        roots = count(weights,label)
        assert len(roots)==(76 if label=='even_seed' else 87)
        words[label]=[r[2]for r in roots]
        for k,(u,v,s) in enumerate(roots,1):
            out.append([label,k,s,u.numerator,u.denominator,v.numerator,v.denominator])
    assert words['symmetric']==words['weak_dominance_fails']
    print('First and third word sequences agree:',words['symmetric']==words['quartic_extension'])
    target = Path(__file__).with_name("isolations.csv")
    if '--write' in sys.argv:
        with target.open('w',newline='')as f:
            csv.writer(f,lineterminator='\n').writerows(out)
    with target.open(newline='') as f:
        assert list(csv.reader(f))==[list(map(str,r))for r in out]
    print("All",len(out)-1,"isolated roots agree with the rational intervals.")
if __name__=="__main__":
    main()
