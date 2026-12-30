"""From first principles. No imports from the research implementation.
A state is a three-coordinate vector supported on at most one coordinate.
"""
from functools import cache
from itertools import product, combinations_with_replacement
from math import comb
from collections import Counter
from pathlib import Path
from json import dumps

O=(0,0,0)
def point(i,a):
    return tuple(a*(i==j) for j in range(3))
def balance(t):
    a,b,c=sorted(t)
    return point(t.index(c),c-b)
@cache
def add(x,y):
    return balance(tuple(a+b for a,b in zip(x,y)))
def dist(x,y):
    return sum(abs(a-b) for a,b in zip(x,y))
def lit(x):
    if not any(x):return '0'
    return '+|−'[x.index(max(x))]+str(sum(x))
def parse(s):
    return O if s=='0' else point('+|-'.index(s[0]),int(s[1:]))
def join(A,B):
    return {add(x,y) for x in A for y in B}

@cache
def word(w):
    if not w:return {O}
    if len(w)==1:return {point(w[0],1)}
    return set().union(*(join(word(w[:k]),word(w[k:])) for k in range(1,len(w))))
@cache
def free(t):
    if sum(t)<=1:return {t}
    out=set()
    for a in product(*(range(v+1) for v in t)):
        b=tuple(v-u for u,v in zip(a,t))
        if a!=O and a<=b:out.update(join(free(a),free(b)))
    return out
@cache
def mixed(xs):
    if len(xs)==1:return set(xs)
    out=set()
    for mask in range(1,1<<(len(xs)-1)):
        a=tuple(x for i,x in enumerate(xs) if (mask>>i)&1)
        b=tuple(x for i,x in enumerate(xs) if not ((mask>>i)&1))
        out.update(join(mixed(a),mixed(b)))
    return out
def check_extrema(vals,t):
    centre=balance(t)
    m=min(t)
    assert max(dist(centre,x) for x in vals)==m
    assert max(dist(x,y) for x in vals for y in vals)==2*m

def tables():
    labels=['0','+1','+3','|1','|3','-1','-3']
    data=[[lit(add(parse(r),parse(c))) for c in labels] for r in labels[1:]]
    expected=['+1 +2 +4 0 |2 0 −2','+3 +4 +6 +2 0 +2 0','|1 0 +2 |2 |4 0 −2',
              '|3 |2 0 |4 |6 |2 0','−1 0 +2 0 |2 −2 −4','−3 −2 0 −2 0 −4 −6']
    assert data==[row.split() for row in expected]
    examples=[]
    for row in ['+10 -1 |1','+10 -2 |5','+4 -7 |9','+5 -5 |5','+10 -2 +3','|4 |6 -3','+9 -16 |16']:
        x,y,z=map(parse,row.split())
        t=tuple(map(sum,zip(x,y,z)))
        examples.append([row.replace('-','−')]+list(map(lit,(balance(t),add(add(x,y),z),add(x,add(y,z))))))
    return dict(labels=[v.replace('-','−') for v in labels],cells=data,examples=examples)

def main():
    if not __debug__:raise RuntimeError("Do not disable assertions")
    a=tables()
    print('42 binary entries agree with archived transcription. Triples:',a['examples'])
    N=0
    for t in product(range(15),repeat=3):
        n=sum(t)
        if 1<=n<=14:
            vals=free(t)
            region={p for i in range(3) for k in range(n%2,n+1,2) if dist((p:=point(i,k)),balance(t))<=min(t)}
            assert vals==region,(t,vals,region)
            check_extrema(vals,t)
            N+=1
    assert N==comb(17,3)-1
    print('All nonempty unit multisets through mass 14:',N)
    count=0
    for size in range(1,7):
        for xs in combinations_with_replacement([point(i,k) for i in range(3) for k in [1,2,3]],size):
            t=tuple(map(sum,zip(*xs)))
            check_extrema(mixed(xs),t)
            count+=1
    print('Extrema on all multisets of 1 to 6 terms with radii in {1,2,3}:',count)
    total=yes=0
    for n in range(11):
        nd=0
        for w in product(range(3),repeat=n):
            counts=tuple(w.count(i) for i in range(3))
            hit=O in word(w)
            assert hit==(n%2==0 and 2*max(counts)<=n), w
            nd+=int(hit)
        print(f'Ordered n={n:2d}: {nd} of {3**n} attain zero')
        total+=3**n
        yes+=nd
    assert (total,yes)==(88573,50887)
    print('Ordered totals including empty word:',total,yes)
    a.update(multisets=N,mixed=count,ordered=total,zero=yes)
    Path(__file__).with_name('evidence').joinpath('independent.json').write_text(dumps(a,indent=2,ensure_ascii=False)+'\n',encoding='utf8')
if __name__=='__main__':main()
