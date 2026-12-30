"""Rebuild the seeded array and its answers without importing project kernels."""
from pathlib import Path
import json
import numpy as np
from itertools import zip_longest
from functools import reduce
def combine(x,y):
    a,b=x
    c,d=y
    if a==c:return a,b+d
    if b>d:return a,b-d
    if d>b:return c,d-b
    return (0,0)
def pack(x):
    a,b=x
    return int((a<<30)+b)
def main():
    if not __debug__:raise RuntimeError("Assertions required")
    n=10**6
    rng=np.random.default_rng(2026)
    tags=rng.integers(0,3,n,dtype=np.uint32).tolist()
    mags=rng.integers(1,256,n,dtype=np.uint32).tolist()
    values=list(zip(tags,mags))
    t=[0,0,0]
    for i,x in values:t[i]+=x
    left=reduce(combine,values)
    while len(values)>1:
        it=iter(values)
        values=[combine(a,b) for a,b in zip_longest(it,it,fillvalue=(0,0))]
    tree=values[0]
    m,b,a=sorted(t)
    bal=(t.index(a),a-b) if a>b else (0,0)
    answers=dict(tree=pack(tree),balance=pack(bal),left=pack(left),totals=t)
    print("Ray indices 0,1,2 stand for +, bar, minus.")
    print("Totals",t,"Left",left,"Tree",tree,"Balance",bal)
    for i in range(1,4):
        d=json.loads((Path(__file__).parent/'evidence'/f'native{i}.json').read_text())
        for r in d['sequential']+d['parallel']:
            assert answers[r['strategy']]==r['result']
        print('Independent output comparison passed, batch',i)
if __name__=='__main__':main()
