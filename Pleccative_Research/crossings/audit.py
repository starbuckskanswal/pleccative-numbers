"""Independent certificate checker using only Python's standard library.

This file does not import the order generator, the optimizer or SymPy.
It reads JSON, independently enumerates all relevant initial paths and
merges the parent and child event lists by strict alternation in each pair.
"""
from collections import Counter
from functools import lru_cache
from itertools import product
from fractions import Fraction
from math import prod
from pathlib import Path
import json

LETTERS = 'ABC'
BASE = Path(__file__).resolve().parent/'data'


def require(test, why):
    if not test:
        raise AssertionError(why)


def facts(c, cuts):
    terms = [prod(j-k for k in cuts) for j in range(len(c))]
    sequences = {}
    ranks = Counter()
    for a in LETTERS:
        p,q = LETTERS.replace(a,'')
        seq = [n if k==p else -n for k,n in zip(c,terms) if n and k!=a]
        require(seq, 'empty difference')
        ranks[p if seq[0]>0 else q]+=1
        sequences[a] = sum(x*y<0 for x,y in zip(seq,seq[1:]))
    return ''.join(sorted(LETTERS,key=ranks.__getitem__,reverse=True)), sequences


def colourings(d):
    # Cross-check small degrees with unpruned enumeration. Beyond that,
    # a prefix can add at most two switches per remaining exponent.
    if d<=10:
        for bits in product(LETTERS, repeat=d):
            word = "A"+''.join(bits)
            if ''.join(dict.fromkeys(word))=='ABC':
                yield word
        return
    def visit(prefix):
        if len(prefix)>=3:
            total=0
            for a in LETTERS:
                w=prefix.replace(a,'')
                total+=sum(x!=y for x,y in zip(w,w[1:]))
            if total+2*(d+1-len(prefix)) < 2*d-2:
                return
        if len(prefix)==d+1:
            if set(prefix)==set(LETTERS):
                yield prefix
            return
        for x in LETTERS:
            if x=='C' and 'B' not in prefix:
                continue
            yield from visit(prefix+x)
    yield from visit('A')


def candidates(d):
    require(d>=8, 'degree outside proof')
    threshold = 2*d-4
    require(4*d//3 < threshold,'two-pair shortcut unavailable')
    for c in colourings(d):
        order, counts = facts(c,())
        end = ''.join(dict.fromkeys(reversed(c)))
        if sum(counts.values()) < threshold+2:
            continue

        def walk(o,word,wins,bottom):
            remaining = sum(counts.values())
            if threshold>len(wins)-1+remaining or len(bottom)>3:
                return
            if not remaining:
                if o==end and len(bottom)>=2:
                    yield c,word,wins,tuple(bottom)
                return
            for i in (0,1):
                label = o[2] if i==0 else o[0]
                if counts[label]:
                    seq=list(o)
                    seq[i],seq[i+1]=seq[i+1],seq[i]
                    counts[label]-=1
                    yield from walk(''.join(seq),word+label,wins+(seq[0] if i==0 else ''),
                                    bottom+([len(word)+1] if i==1 else []))
                    counts[label]+=1
        yield from walk(order,'',order[0],[])


def merge(parent, old, new, v):
    """Weave old and new events, independently of the slot algorithm."""
    n=len(parent)
    digits={a:i for i,a in enumerate(LETTERS)}
    wants_old=[]
    for a in LETTERS:
        x,y=LETTERS.replace(a,'')
        starts_old = ((old.index(x)<old.index(y)) != (new.index(x)<new.index(y)))
        m=parent.count(a)
        require(m-1<=v[a]<=m,'non-saturating step')
        require(not (m>0 and v[a]==m-1 and not starts_old),'missing forced first zero')
        wants_old.append(starts_old)

    @lru_cache(None)
    def visit(i,o,need,rem):
        if not any(rem) and i==n:
            return frozenset([''])
        out=set()
        if i<n:
            a=digits[parent[i]]
            if need[a]:
                change=list(need)
                change[a]=False
                out.update(visit(i+1,o,tuple(change),rem))
        for j in (0,1):
            a=digits[o[2] if j==0 else o[0]]
            if not need[a] and rem[a]:
                left=list(rem)
                left[a]-=1
                change=list(need)
                change[a]=True
                order=list(o)
                order[j],order[j+1]=order[j+1],order[j]
                for tail in visit(i,''.join(order),tuple(change),tuple(left)):
                    out.add(LETTERS[a]+tail)
        return frozenset(out)

    answer = visit(0,new,tuple(wants_old),tuple(v[a] for a in LETTERS))
    visit.cache_clear()
    return answer


def audit_order(d, rows):
    expected=set(candidates(d))
    received={(r['colours'],r['events'],r['winners'],tuple(r['lower_swaps'])) for r in rows}
    require(expected==received and len(received)==len(rows),('coverage',d,expected^received))
    remaining=[]
    for r in rows:
        c=r['colours']
        require(r['roots']==len(r['winners'])-1,'bad count')
        if 'exclusion' not in r:
            remaining.append(r['roots'])
            continue
        possible={r['events']}
        cuts=[]
        old,_=facts(c,cuts)
        for step in r['exclusion']:
            k=step['k']
            require(type(k) is int and 0<=k<=d and k not in cuts,'invalid exponent')
            cuts.append(k)
            new,v=facts(c,cuts)
            require(step['order']==new and step['limits']==list(v.values()),'operator mismatch')
            possible=set().union(*(merge(p,old,new,v) for p in possible))
            require(sorted(possible)==step['words'] and len(possible)==step['count'],
                    ('successors',d,c,r['events'],cuts))
            old=new
        require(not possible,'incomplete exclusion')
    return (len(expected),len(remaining),max(remaining+[2*d-5]))


def audit_example(data):
    require(data.get("colours")=="ABCABCABC","wrong ray order")
    weights = data['weights']
    require(len(weights)==9 and all(type(v) is int and v>0 for v in weights),'invalid weights')
    last=Fraction(0)
    winners=''
    for p in data['probes']:
        t=Fraction(p)
        require(t>last,'probes out of order')
        n,b=t.numerator,t.denominator
        totals=[sum(weights[j]*n**j*b**(8-j) for j in range(i,9,3)) for i in range(3)]
        require(totals.count(max(totals))==1,'nonunique winner')
        w=LETTERS[totals.index(max(totals))]
        require(not winners.endswith(w),'no change')
        winners+=w
        last=t
    require(winners==data['winners'] and len(winners)==13,'incorrect winner word')
    return len(winners)-1


def run(through=18):
    require(8<=through<=18,'supported degrees 8 through 18')
    n=audit_example(json.loads((BASE/'octic.json').read_text()))
    print('Verified',n,'distinct positive roots by strict probes.')
    print('degree / candidate paths / survivors / upper bound')
    for d in range(8,through+1):
        rows=json.loads((BASE/f'orders_{d}.json').read_text())
        count,kept,bound=audit_order(d,rows)
        print(d,count,kept,bound,flush=True)
        if d==8:
            require(bound==n,'bounds differ')
    print('All requested upper-bound certificates passed.')


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--through',type=int,default=18)
    run(parser.parse_args().through)
