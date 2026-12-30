"""Reproducible upper bound for the number of distinct positive binary roots.
Run python grouped.py. Standard library only. No sampling of magnitudes.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations_with_replacement, product
from pathlib import Path
import json
import upper

LIMIT = 131

def shapes():
    """All unordered, three-coloured binary trees. No quotient by colour."""
    levels = [[], [1,2,3]]
    for n in range(2,10):
        layer=[]
        for i in range(1,n//2+1):
            A, B=levels[i],levels[n-i]
            layer.extend(combinations_with_replacement(A,2) if i*2==n
                         else product(A,B))
        levels.append(layer)
    return levels[9]

def local_choices(t):
    """Find ((a,b),c), optionally followed by d of colour a.
    Indices refer to the original, left-to-right positions of the leaves.
    """
    options=[]
    rays=[]
    def visit(node,parent=None):
        if isinstance(node,int):
            rays.append(node)
            return
        # Children are generated in order of nondecreasing size.
        c=len(rays)
        visit(node[0])
        visit(node[1], c if isinstance(node[0],int) else None)
        if len(rays)-c!=3 or len(set(rays[c:]))!=3:
            return
        a,b=c+1,c+2
        if parent is not None and rays[parent] in (rays[a],rays[b]):
            if rays[parent]==rays[b]:
                a,b=b,a
            options.append((a,b,c,parent))
        else:
            options.append((a,b,c))
    visit(t)
    return options

def plan(rows,choice):
    """Return groups of one, two or three marked by the erased positions."""
    a,b,c=choice[:3]
    d=choice[3] if len(choice)==4 else None
    groups=defaultdict(list)
    for row in rows:
        w=tuple(x*row[c] for x in row)
        assert w[c]==1 and w[a]==-w[b]
        if d is not None:
            assert w[d]==-1 or (w[a],w[b])==(1,-1)
        key=tuple(v for i,v in enumerate(w) if i not in (a,b,d))
        groups[key].append(w)
    result=defaultdict(list)
    for g in groups.values():
        full=d is not None and len(g)==3
        if full:
            assert {(w[a],w[b],w[d]) for w in g}=={(-1,1,-1),(1,-1,-1),(1,-1,1)}
            result[(a,b,d)].append(g[0])
            continue
        by_tail=defaultdict(list)
        for w in g:
            by_tail[None if d is None else w[d]].append(w)
        for pair in by_tail.values():
            assert len(pair) in (1,2)
            result[(a,b) if len(pair)==2 else ()].append(pair[0])
    assert sum({0:1,2:2,3:3}[len(k)]*len(v) for k,v in result.items())==len(rows)
    return result

def matrix(words):
    return [[sum(s[i]!=s[j] for s in words) for j in range(9)] for i in range(9)]

def compile_plan(blocks):
    # When traversing the remaining exponents, crossing one erased position
    # flips the sign contributed by the Euler derivative at that exponent.
    tables=[]
    for deleted,words in blocks.items():
        tables.append((deleted,matrix(words),len(words),{0:0,2:4,3:8}[len(deleted)]))
    return tables

def breakdown(order,tables):
    result=[]
    for deleted,edges,count,fee in tables:
        val=0
        last=None
        flip=False
        for k in order:
            if k in deleted:
                flip=not flip
            else:
                if last is not None:
                    delta=edges[last][k]
                    val+=count-delta if flip else delta
                last=k
                flip=False
        result.append([len(deleted),count,fee*count,val])
    return sorted(result)

def test_tree(t,rows):
    E=matrix(rows)
    @lru_cache(None)
    def best(i,mask):
        if not mask:return 0
        return max(E[i][j]+best(j,mask^(1<<j)) for j in range(9) if mask>>j&1)
    top=max(best(i,511^(1<<i)) for i in range(9))
    if top<=LIMIT:
        best.cache_clear()
        return top,None
    options=local_choices(t)
    assert options
    # Use just one subtree for each tree. Prefer four leaves when possible.
    choice=max(options,key=len)
    tables=compile_plan(plan(rows,choice))
    count=0
    spectrum=Counter()
    maximum=-1
    maximizer=None
    def walk(p,mask,value):
        nonlocal count,maximum,maximizer
        i=p[-1]
        if value+best(i,mask)<=LIMIT:return
        if not mask:
            if p[0]>p[-1]:return  # reversal preserves all sums
            count+=1
            pieces=breakdown(p,tables)
            grouped=sum(fee+var for _,_,fee,var in pieces)
            if grouped>LIMIT:spectrum[grouped]+=1
            if grouped>maximum:
                maximum=grouped
                maximizer=dict(order=p,raw=value,terms=pieces)
            return
        while_mask=mask
        while while_mask:
            bit=while_mask & -while_mask
            j=bit.bit_length()-1
            walk(p+[j],mask^bit,value+E[i][j])
            while_mask^=bit
    for i in range(9):walk([i],511^(1<<i),0)
    best.cache_clear()
    assert count>0
    return top,dict(tree=t,choice=choice,raw_max=top,orders=count,
                    grouped_max=maximum,above=dict(sorted(spectrum.items())),witness=maximizer)

def compute():
    hist=Counter()
    summary={}
    difficult=[]
    for tree in shapes():
        rows=[s for s,_,ok in upper.expand(tree) if ok]
        n=len(rows)
        hist[n]+=1
        if n<21:continue
        assert len(set(rows))==n
        r=summary.setdefault(n,dict(trees=0,raw_max=0,selected=0,orders=0,grouped_max=0))
        r['trees']+=1
        raw,detail=test_tree(tree,rows)
        r['raw_max']=max(r['raw_max'],raw)
        if detail is None:continue
        r['selected']+=1
        r['orders']+=detail['orders']
        r['grouped_max']=max(r['grouped_max'],detail['grouped_max'])
        difficult.append(detail)
    assert sum(hist.values())==232947
    stored=json.loads(Path(__file__).with_name("upper.json").read_text())[-1]['frequencies']
    assert {str(k):v for k,v in hist.items()}==stored
    return dict(threshold=LIMIT,summary=dict(sorted(summary.items())),selected=difficult)

if __name__=='__main__':
    if not __debug__:raise RuntimeError("Please enable assertions")
    result=compute()
    print(json.dumps(result,indent=2))
    assert all(r['grouped_max']<=(141 if n==34 else LIMIT) for n,r in result['summary'].items())
