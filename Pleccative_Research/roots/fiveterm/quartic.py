"""Exact checks for the five-term problem. Python >=3.10, no dependencies.

All ordered binary trees are included, with all label and exponent orders.
A leaf is a ray number, 1 to 3. Signs on the auxiliary real equations have
nothing to do with the names of the three rays. See the accompanying note.
"""
from itertools import combinations, permutations, product
from functools import lru_cache
from collections import defaultdict, Counter
from math import comb, gcd
from pathlib import Path
from fractions import Fraction as Q
import csv, sys

@lru_cache(None)
def trees(n):
    if n==1:
        return (1,2,3)
    return tuple((x,y) for k in range(1,n) for x in trees(k) for y in trees(n-k))

def leaves(t):
    return 1 if type(t)==int else leaves(t[0])+leaves(t[1])

def locate(t, start=0):
    if type(t)==int:
        return None
    x,y=t
    if leaves(t)==3:
        # One two-leaf pair, and one singleton of a third colour.
        if type(x)==int:
            pair,other,positions=y,x,(start+1,start+2,start)
        else:
            pair,other,positions=x,y,(start,start+1,start+2)
        return positions if len(set((*pair,other)))==3 else None
    return locate(x,start) or locate(y,start+leaves(x))

def evaluate_symbols(t,w):
    if type(t)==int:
        return {t*w[0]},set()
    left,right=t
    d=leaves(left)
    X,_=evaluate_symbols(left,w[:d])
    Y,_=evaluate_symbols(right,w[d:])
    possible=X & Y
    missing=set()
    for u in X:
        for v in Y:
            if u*v<0 and abs(u)!=abs(v):
                possible.update((u,v))
                missing.add(6-abs(u)-abs(v))
    return possible,missing

def retained(t):
    result={}
    for tail in product((1,-1),repeat=leaves(t)-1):
        w=(1,)+tail
        _,M=evaluate_symbols(t,w)
        if M:
            result[w]=M
    return result

def sign_changes(w):
    return sum(a!=b for a,b in zip(w,w[1:]))

def canon(t,order,W):
    a,b,c=locate(t)
    def orient(o):
        p,q=sorted((o.index(a),o.index(b)))
        words=tuple(sorted(tuple(w[i]*w[c] for i in o)for w in W))
        assert all(w[p]==-w[q] for w in words)
        return p,q,words
    return min(orient(order),orient(order[::-1]))

def check_exception_structure(t,order,W,col):
    # In each case sent to the hand proof, verify the tree, label pattern
    # and powers as well as the equation set. Child order is immaterial.
    a,b,c=locate(t)
    for o in (order,order[::-1]):
        if set(o[:2])!={a,b} or o[2]!=c:
            continue
        S=tuple(sorted(tuple(w[i]*w[c] for i in o)for w in W))
        tag=special(0,1,S,'missing' if col else 'all')
        node=t
        indices=list(range(5))
        outside=[]
        colours={}
        for _ in range(3):
            if type(node[0])==int:
                j=indices.pop(0)
                colours[j],node=node
            else:
                assert type(node[1])==int
                j=indices.pop()
                node,colours[j]=node
            outside.append(j)
        assert set(indices)=={a,b} and len(indices)==2
        colours.update(zip(indices,node))
        e,d,k=outside
        assert k==c and colours[d]==colours[o[0]]
        assert colours[e] in (colours[o[1]],colours[c])
        assert o.index(d)==tag.index("d") and o.index(e)==tag.index("e")
        if col:
            assert {col,colours[e],colours[o[0]]}=={1,2,3}
        else:
            assert colours[e]==colours[o[1]]
        return
    raise AssertionError("Unexpected orientation")

CAP={'all':11,'split':10,'missing':7}

def sparse():
    for n in range(1,5):
        largest=max(len(retained(t)) for t in trees(n))
        assert largest==n-1
        # One alternating word at most. Each other word loses one variation.
        peak=max((sum(sign_changes(tuple(w[j] for j in o)) for w in retained(t))
                  for t in trees(n) for o in permutations(range(n))),default=0)
        assert peak<=7
        print(f'{n} leaves: {len(trees(n))} labelled shapes, maximum {largest} words, raw bound {peak}.')

def systems():
    # For each full word set, also screen the subcollection for a
    # prescribed missing ray. Group only AFTER actually scoring each case.
    count=Counter()
    cases=defaultdict(Counter)
    for t in trees(5):
        complete=retained(t)
        for col in range(4):
            W=tuple(w for w,M in complete.items() if not col or col in M)
            category='missing' if col else ('all' if 1 in map(leaves,t) else 'split')
            cap=CAP[category]
            for o in permutations(range(5)):
                count[category]+=1
                score=sum(sum(w[u]!=w[v]for u,v in zip(o,o[1:]))for w in W)
                if score<=cap:
                    continue
                assert locate(t) is not None
                key=canon(t,o,W)
                if category!='split' and key[0:2]==(0,1) and len(W)==(3 if col else 5):
                    tag=special(*key,category)
                    if tag:
                        check_exception_structure(t,o,W,col)
                cases[key][category]+=1
    assert len(trees(5))==14*3**5
    assert count=={'all':291600,'split':116640,'missing':1224720}
    return cases,count

def matrix(p,q,words):
    # Variables are the common mass of the pair at the cut and the three
    # remaining masses in exponent order. Left maps t=1/(1+u), right t=1+u.
    result=[]
    for w in words:
        left=w[p]<0
        rows=[]
        for k in range(5):
            v=[s*comb(4-j if left else j,k) for j,s in enumerate(w)]
            row=(v[p]+v[q],)+tuple(y for j,y in enumerate(v)if j not in (p,q))
            if any(row):
                rows.append(row)
        result.append(rows)
    return result

def primitive(v):
    d=gcd(*v)
    assert d>0
    return tuple(z//d for z in v)

def det3(a,b,c):
    return (a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])
            +a[2]*(b[0]*c[1]-b[1]*c[0]))

def normal(triple):
    return tuple((-1)**i*det3(*(row[:i]+row[i+1:] for row in triple)) for i in range(4))

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def chamber_max(matrices):
    # Keep all nonnegative intersections of triples of boundary planes.
    # Every realizable open cell in the positive simplex has such vertices.
    hyperplanes=[]
    patterns=[]
    for rows in matrices:
        seq=[]
        for raw in rows:
            if min(raw)>=0 or max(raw)<=0:
                seq.append((0,1 if min(raw)>=0 else -1))
                continue
            s=1 if next(i for i in raw if i)>0 else -1
            v=primitive(tuple(s*i for i in raw))
            if v not in hyperplanes:
                hyperplanes.append(v)
            seq.append((1+hyperplanes.index(v),s))
        patterns.append(seq)
    faces=[tuple(int(i==j)for j in range(4))for i in range(4)]
    vertices=set()
    for sel in combinations(hyperplanes+faces,3):
        v=normal(sel)
        if not any(v) or min(v)<0<max(v):
            continue
        u=primitive(tuple(map(abs,v)))
        assert all(dot(u,r)==0 for r in sel)
        vertices.add(u)
    verts=sorted(vertices)
    def side_masks(h):
        pos=neg=0
        for i,v in enumerate(verts):
            z=dot(h,v)
            pos |= int(z>0)<<i
            neg |= int(z<0)<<i
        return pos,neg
    masks=list(map(side_masks,hyperplanes))
    chambers=0
    peak=-1
    def visit(alive,required,state):
        nonlocal chambers,peak
        if len(state)-1==len(hyperplanes):
            # The sum of the surviving vertices is strictly feasible.
            chambers+=1
            value=sum(sign_changes([state[k]*s for k,s in seq])for seq in patterns)
            peak=max(peak,value)
            return
        pos,neg=masks[len(state)-1]
        for s,inside,outside in ((1,pos,neg),(-1,neg,pos)):
            keep=alive & ~outside
            if keep&inside and all(keep&m for m in required):
                visit(keep,required+[inside],state+[s])
    visit((1<<len(verts))-1,[side_masks(f)[0] for f in faces],[1])
    assert chambers>0 and peak>=0
    return peak,chambers

def notation(w):
    return ''.join('+'if s>0 else '-' for s in w)

def special(p,q,W,kind):
    # Check every exceptional system by its actual oriented equations.
    # The proof in the note uses precisely these equations and domains.
    if kind=='split':
        return None
    for rev in (False,True):
        x,y=(4-q,4-p) if rev else (p,q)
        if (x,y)!=(0,1):
            continue
        words={notation(w[::-1] if rev else w) for w in W}
        for swap in (False,True):
            eq={s[:3]+s[3:][::-1] if swap else s for s in words}
            expected={'-++-+','+-+-+','+-++-'}
            if kind=='all':
                expected.update({'-++--','+-+--'})
            if eq==expected:
                return 'abced' if swap else 'abcde'
    return None

def fold_value(t,weights):
    r=1
    c=Q(weights[0])
    for i,v in enumerate(weights[1:],1):
        u=v*t**i
        x=1+i%3
        if r==x:
            c+=u
        elif u>c:
            c,r=u-c,x
        else:
            c-=u
    assert c>0
    return r

def witnesses():
    # Disjoint intervals follow from consecutive nonzero samples.
    w=[1,10,21,10,1]
    samples=[
        ['1/20','1'],
        ['1/20','1/10','1/5','1/2'],
        ['1/20','1/10','7/50','1/5','1/3','1','3'],
        ['1/20','0.08533','1/10','0.1367','7/50','1/5','1/3','1/2','1','3/2','3','8']
    ]
    for degree in range(1,5):
        points=list(map(Q,samples[degree-1]))
        assert all(x<y for x,y in zip(points,points[1:]))
        last=None
        missing=Counter()
        found=[]
        for x in points:
            r=fold_value(x,w[:degree+1])
            if last is not None and r!=last:
                missing[6-last-r]+=1
                found.append((prev,x))
            prev=x
            last=r
        print(f'degree {degree}: {len(found)} ray changes, missing counts {sorted(missing.values())}')
        assert len(found)==(1,3,6,11)[degree-1]
        if degree==4:
            assert missing=={1:4,3:7}
            assert ''.join(' ABC'[fold_value(x,w)] for x in points)=='ABCBABABCBAB'
            print('Quartic witnesses:',', '.join(f'({u}, {v})'for u,v in found))
            leading=2
            for step,(r,bound) in enumerate(zip((3,1,2,3),(19,32,53,87)),5):
                new=Counter({i:missing[i]+missing[r] for i in (1,2,3) if i!=r})
                assert leading!=r
                new[6-leading-r]+=1
                leading,missing=r,new
                assert sum(new.values())==bound
                print('Successive small term of degree',step,'gives',bound,'roots with missing counts',
                      [missing[j] for j in (1,2,3)])

def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    sparse()
    cases,total=systems()
    print('Cases before reductions:',dict(total))
    audit=[['p','q','oriented_words','type','cases','open_cells','bound_before_hand_checks','hand_check']]
    summary=Counter()
    for (p,q,W),counts in sorted(cases.items()):
        peak,number=chamber_max(matrix(p,q,W))
        for kind,frequency in sorted(counts.items()):
            tag=special(p,q,W,kind) if peak>CAP[kind] else 'none'
            assert tag is not None
            if tag!='none':
                assert (p,q)==(0,1) and len(W)==(5 if kind=='all' else 3)
            summary[kind,peak]+=frequency
            audit.append([p,q,' '.join(map(notation,W)),kind,frequency,number,peak,tag])
    print('Remaining cases by type and bound:',dict(sorted(summary.items())))
    print('Distinct systems:',len(cases),'table rows:',len(audit)-1)
    path=Path(__file__).with_name('quartic_checks.csv')
    if '--write' in sys.argv:
        with path.open('w',newline='') as f:
            csv.writer(f,lineterminator='\n').writerows(audit)
    with path.open(newline='') as f:
        assert list(csv.reader(f))==[list(map(str,r))for r in audit]
    witnesses()

if __name__=='__main__':
    main()
