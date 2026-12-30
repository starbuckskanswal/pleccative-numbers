"""Rebuild the evidence tables and check the proofs on finite cases.

Uses the unmodified Round 7 core for direct evaluations. The independent
oracle never undoes a step. At exact rational interval endpoints, different
output rays force a zero by continuity. All candidate intervals are disjoint.
"""
import csv
import json
from pathlib import Path
from itertools import permutations, product
from fractions import Fraction as Q
from functools import lru_cache
from collections import Counter

import flat
import octic
import bracket as b
from pleccative_core import Pl, combine

OUT=Path(__file__).parent/'data'

def save(name,heading,rows):
    with (OUT/name).open('w',encoding='utf8',newline='') as f:
        w=csv.writer(f)
        w.writerow(heading.split())
        w.writerows(rows)

def check(cond,msg):
    if not cond:
        raise AssertionError(msg)

@lru_cache(None)
def ends(d):
    rows=[]
    last=Q(2)
    for word in b.candidates(d):
        lo,hi=b.isolate(word,36)
        check(last<lo<hi<Q(3),'disjoint candidates')
        last=hi
        rows.append((lo,hi))
    return rows

@lru_cache(maxsize=4096)
def terms(d,t):
    a,z=t.as_integer_ratio()
    return tuple(tuple(Pl(k,(1+(j==d-1))*a**j*z**(d-j)) for k in range(3)) for j in range(d+1))

def direct(signs,tree,t):
    v=terms(len(signs)-1,t)
    def evaluate(node):
        if isinstance(node,int):
            return v[node][signs[node]]
        return combine(evaluate(node[0]),evaluate(node[1]))
    p=evaluate(tree)
    check(p.mag>0,'an endpoint vanished')
    return p.ray

def direct_count(signs,tree):
    return sum(direct(signs,tree,l)!=direct(signs,tree,h) for l,h in ends(len(signs)-1))

def check_trees():
    from random import Random
    rng=Random(20261225)
    rows=[]
    for d in range(2,6):
        hist=Counter()
        for tr in b.trees(tuple(range(d,-1,-1))):
            # A global output rotation normalizes the leading ray to zero.
            for tail in product(range(3),repeat=d):
                signs=tail+(0,)
                n=direct_count(signs,tr)
                check(n==b.count(signs,tr),(d,tr,signs,n))
                hist[n]+=1
        total=sum(hist.values())
        predicted=b.moments(d)
        actual=(1-Q(hist[0],total),)+tuple(Q(sum(k**j*f for k,f in hist.items()),total) for j in (1,2,3))
        check(actual==predicted,('moment check',d,actual,predicted))
        check(max(hist)==b.fib(d),'sharp at d='+str(d))
        rows.append(dict(degree=d,ordered_cases=total,histogram=dict(sorted(hist.items()))))
    # Unordered trees with 5 leaves, with each unordered tree generated once.
    def canonical(t):
        if isinstance(t,int):
            return t
        a,c=map(canonical,t)
        return tuple(sorted((a,c),key=str))
    trees=set(canonical(t) for perm in permutations(range(5)) for t in b.trees(perm))
    check(len(trees)==105,'tree orbit count')
    free=0
    for t in trees:
        for word in product(range(3),repeat=4):
            signs=word+(0,)
            n=direct_count(signs,t)
            check(n==b.count(signs,t)<=3,(signs,t,n))
            free+=1
    extra=0
    for d in range(6,10):
        for _ in range(100):
            word=tuple(rng.randrange(3) for _ in range(d+1))
            ray=rng.randrange(3)
            tags=tuple((k+j*ray)%3 for j,k in enumerate(word))
            pool=list(range(d+1))
            while len(pool)>1:
                rng.shuffle(pool)
                pool.append((pool.pop(),pool.pop()))
            tree=pool[0]
            check(direct_count(tags,tree)==b.count(word,tree,ray)<=b.fib(d),'shuffled test')
            extra+=1
    return dict(ordered=rows,all_labelled_trees_degree_4=free,shuffled=extra,seed=20261225)

def check_flat():
    probes=[]
    roots=[]
    for d in range(1,8):
        w,points=flat.example(d)
        cert=flat.witnesses(w,points)
        n=len(cert)-1
        check(n==flat.lower(d)==flat.upper(d),'extremal witnesses')
        probes.extend((d,*row) for row in cert)
        isolated=flat.sturm_roots(w)
        check(len(isolated)==n,'Sturm count')
        for (l,h,key),x,y in zip(isolated,points,points[1:]):
            check(x<l<=h<y,'candidate outside witness gap')
            roots.append((d,key,l,h,format(float((l+h)/2),'.11f')))
    save('winner_certificates.csv','d radius winner lead A B C',probes)
    save('flat_roots.csv','d pair lo hi approximate',roots)
    # A double contact, a three-way tie, a sole colour, and a tied lower pair.
    check(flat.sturm_roots([1,2,1],[0,1,0])==[(Q(1),Q(1),'AB')],'tangency')
    check(flat.sturm_roots([1,1,1])==[(Q(1),Q(1),'ABC')],'triple tie')
    check(flat.sturm_roots([0,3,0,2],[0,1,0,1])==[],'single colour')
    check(len(flat.sturm_roots([1,3,1]))==2,'lower tie')
    for d in range(8,19):
        w,xs=flat.example(d)
        check(len(flat.witnesses(w,xs))-1==flat.lower(d),'glued certificate')
    return len(roots)

def check_combs():
    out=[]
    for d in range(2,17):
        signs=b.extremal(d)
        tree=b.comb_tree(d)
        cnt=0
        for w,l,h in b.comb_roots(d):
            u,v=direct(signs,tree,l),direct(signs,tree,h)
            check(u!=v,'no ray switch')
            if d in (5,12,16):
                out.append((d,''.join('+' if s==1 else '-' for s in w),l,h,'+|-'[u],'+|-'[v]))
            cnt+=1
        check(cnt==b.fib(d),'wrong Fibonacci count')
    save('comb_intervals.csv','d signed_tail lo hi left_ray right_ray',out)
    for s in range(2,8):
        f=[1]
        for d in range(2,31):
            f.append(sum(f[-(s-1):]))
            check(b.count(b.extremal(d,s),rays=s)==f[-1],('more rays',s,d))
    return len(out)

def check_cover():
    d=12
    tags=b.extremal(d)
    right=0
    for j in range(1,d+1):
        right=(j,right)
    roots=flat.sturm_roots([1]*(d-1)+[2,1],tags)
    check(all(h<2 or l>3 or 2<l<=h<3 for l,h,_ in roots),'uncertain boundary')
    n=sum(2<l<=h<3 for l,h,_ in roots)
    right_n=direct_count(tags,right)
    left_n=direct_count(tags,b.comb_tree(d))
    check((n,right_n,left_n)==(1,1,144),'cover comparison')
    check(b.count(tags,right)==right_n and b.count(tags)==left_n,'cover counts')
    return dict(flat=n,right=right_n,left=left_n)

def check_quadratics():
    # Each equation is tested at exact rational solutions. For h=3/16
    # the middle equation contributes both roots, for h=1/4 a double one.
    total=0
    for mode,r,h in [('H',Q(2),Q(2)),('L',Q(1),Q(2)),
                     ('M',Q(1,2),Q(1,4)),('M',Q(1,4),Q(3,16)),('M',Q(3,4),Q(3,16))]:
        for c,y in product(range(3),repeat=2):
            vals=[Pl(2*y%3,r*r),Pl(y,r),Pl(c,h)]
            for i,j,k in [(0,1,2),(1,2,0),(0,2,1)]:
                actual=combine(combine(vals[i],vals[j]),vals[k]).is_zero
                if c==0:
                    expected=(y!=0 and 'HML'.index(mode)!=k)
                else:
                    expected=mode==('L' if y==0 else 'H' if y==c else 'M')
                check(actual==expected,('quadratic',mode,y,c,i,j))
                total+=1
    return total

def check_generating_functions():
    import sympy as sy
    t=sy.Symbol('t')
    z=t*(1-t)
    values=[]
    for M,v,a,c in [([[4]],[2],[2],[4]),([[5,1],[2,2]],[4,2],[0,2],[2,2]),
                    ([[11,9],[5,7]],[8,4],[-1,3],[1,3])]:
        matrix=sy.Matrix(M)/(6 if len(values)==2 else 3)
        series=t*(sy.eye(len(v))-t*matrix).inv()*sy.Matrix(v)
        H=z*z*(sy.Matrix([a])*series)[0]/9+z*t*t*(sy.Rational(2,9)+(sy.Matrix([c])*series)[0]/27)
        values.append(sy.factor(H))
    ratios=[sy.diff(f,t).subs(t,sy.Rational(1,2)) for f in values[:2]]
    pole=sy.limit(values[2]*(1-z*sy.Rational(64,15)),t,sy.Rational(3,8))
    check(ratios==[Q(7,12),Q(143,12)] and pole==Q(243,28672),'moment constants')
    for j,H in enumerate(values):
        expansion=H.series(t,0,11).removeO().expand()
        for d in range(2,10):
            value=sum(expansion.coeff(t,k)*b.forest(d+1,k) for k in range(1,d+2))
            check(value==b.moments(d)[j+1]*b.forest(d+1,1),'series coefficient')
    return list(map(str,values))

def main():
    OUT.mkdir(exist_ok=True)
    print('Checking positive roots and flat examples',flush=True)
    results={'flat_through_degree_7':check_flat()}
    (OUT/'degree8_conditions.txt').write_text('\n'.join(octic.conditions())+'\n',encoding='utf8')
    check(len(octic.WINNERS)==14 and len(octic.COLOURS)==9,'octic length')
    check([''.join(sorted(pair)) for pair in zip(octic.WINNERS,octic.WINNERS[1:])]
          ==['AB']*4+['AC']*5+['BC']*4,'octic pair sequence')
    results['quadratic_checks']=check_quadratics()
    results['cover_degree_12']=check_cover()
    print('Checking direct bracket evaluations',flush=True)
    results.update(check_trees())
    results['exported_comb_intervals']=check_combs()
    print('Checking generating functions',flush=True)
    results['moment_series_in_T']=check_generating_functions()
    rows=[]
    for d in [2,3,4,5,6,7,8,9,10,12,16,20,30,50,100,256,512]:
        p,m,q,r=b.moments(d)
        rows.append([d,flat.lower(d),flat.upper(d),b.count(b.extremal(d)),p,m,q,r,*map(float,(p,m,q,r))])
    save('counts_and_moments.csv','degree flat_lower flat_upper outer_max prob_exact mean_exact raw2_exact raw3_exact prob mean raw2 raw3',rows)
    (OUT/'checks.json').write_text(json.dumps(results,indent=2)+'\n',encoding='utf8')
    print(json.dumps(results,indent=2))
    print('All checks passed.')

if __name__=='__main__':
    main()
