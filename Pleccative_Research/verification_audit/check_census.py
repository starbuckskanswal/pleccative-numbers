"""Read table values, reconstruct grid samples and compare with the manuscript.
Usage: python check_census.py Pleccative_Research [log_of_verify_full]
No project imports. Run with assertions on.
"""
from pathlib import Path
from sys import argv
from fractions import Fraction as Q
from itertools import product
from operator import itemgetter
import re,csv,json
if not __debug__:raise RuntimeError("Enable assertions.")
base=Path(argv[1])
src=next((base/'manuscript').glob('*Integrated.tex')).read_text(encoding='utf-8')
t=['']+re.findall(r'\\begin\{table\}(.*?)\\end\{table\}',src,re.S)
def rows(i):
    return [[k.strip() for k in line.split(r'\\')[0].split('&')] for line in t[i].splitlines() if '&' in line]
def records(path):
    with (base/path).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def data(path):return json.loads((base/path).read_text())
o=data('roots/census/octic.json')
def close(s,x):
    s=s.strip('$').replace(',','')
    k=0
    if '\\times' in s:s,k=s.split('\\times'); k=int(k.split('{')[1].split('}')[0])
    places=len(s.split('.')[1]) if '.' in s else 0
    return abs(Q(s)*10**k-x)<=Q(10)**(k-places)/2
def pm():
    # All five ordered four-leaf trees. Root splits give weights 1,1,2,1,1.
    z=[[0]*3 for _ in range(5)]
    def op(x,y):
        a,b=x;c,d=y
        return (a,b+d) if a==c else ((a,b-d) if b>=d else (c,d-b))
    for v in product(range(3),repeat=4):
        a,b,c,d=[(i,1) for i in v]
        for j,q in enumerate([op(op(op(a,b),c),d),op(op(a,op(b,c)),d),op(op(a,b),op(c,d)),op(a,op(op(b,c),d)),op(a,op(b,op(c,d)))]):
            z[j][q[1]//2]+=1
    for row,weights in zip(rows(1)[1:],[[1,0,0,0,0],[0,0,1,0,0],[1,1,2,1,1],[1]*5]):
        assert [Q(y.strip('$')) for y in row[1:]]==[Q(sum(u*v for u,v in zip(a,weights)),81*sum(weights)) for a in zip(*z)]
    for r in records('arithmetic/research/round7/catalan_float.csv'):
        n=int(r['n'])
        if n in (4,16,64,256,1024):
            col=next(x for x in rows(2) if x[0].replace(',','')==str(n))
            for s,h in zip(col[1:],['p_zero','mean','second_moment','second_over_n']):assert close(s,Q(r[h])),(s,r[h])
    for line in rows(10)[1:]:
        d=int(line[0]);n=d+1
        r=next(x for x in records('polynomials/data/counts_and_moments.csv') if x['degree']==str(d))
        assert Q(r['prob_exact'])==Q(2,9)*(1+Q(n,4*n-6))
        for s,h in zip(line[1:],['prob_exact','mean_exact','raw2_exact','raw3_exact']):assert close(s,Q(r[h])),(s,h)
    print('Tables 1, 2 and 10, all sampling laws at four leaves, displayed Catalan and outer moment entries agree.')
def flat(t,w):
    sums=[sum(w[i]*t**i for i in range(j,len(w),3)) for j in range(3)]
    i,k=sorted(range(3),key=sums.__getitem__)[-2:]
    assert sums[k]>sums[i]
    return 'ABC'[k],sums[k]-sums[i]
def flat_tables():
    for d,w,pts,word in rows(3)[1:]:
        parse=lambda s:[Q(k) for k in s.replace(r'\allowbreak','').strip('$').split(',')]
        assert int(d)+1==len(parse(w))
        assert ''.join(flat(x,parse(w))[0] for x in parse(pts))==word
    ties=[r for r in o['events'] if r['kind']=='zero']
    assert len(ties)==12
    gaps=rows(12)[1:]
    for j,(probe,ray,gap,rt,who) in enumerate(rows(4)[1:]):
        a,m=flat(Q(probe),o['weights'])
        assert a==ray and close(gap,m)
        if j==12:continue
        v=ties[j]
        assert who==''.join('ABC'[h] for h in v['pair'])
        assert close(rt,Q(v['L'])) and close(rt,Q(v['H']))
        x,y,z=gaps[j%6][3*(j//6):3*(j//6)+3]
        assert x==rt and y.strip('$ ')==who
        assert close(z,Q(v['gap_lo'])) and close(z,Q(v['gap_hi']))
    assert rows(7)[1:]==[list(q.values()) for q in records('crossings/data/bounds.csv')]
    f=data('crossings/data/nonic_grid.json')
    nums=[int(line[1].replace(',','')) for line in rows(8)[1:]]
    assert sorted(nums[:-1])==sorted(f['counts'].values()) and sum(nums[:-1])==nums[-1]==f['tested']
    print('Tables 3, 4, 7, 8 and 12 agree on probe winners, margins, ties, binary minima, bound tables and grid totals.')
def grids():
    roots=o['candidates']
    assert len(roots)==358 and len(o['tree_hits'])==1430 and len(o['tree_hits'][15])==1
    assert all(Q(b['L'])-Q(a['H'])>Q('1.11e-7') for a,b in zip(roots,roots[1:]))
    assert Q(roots[0]['L'])>0 and Q(roots[-1]['H'])<6
    assert o['tree_hits'][-1][:2]==[36,37] and [roots[j]['free'] for j in (36,37)]==[455584,190152]
    for r in records('roots/census/grid_counts.csv'):
        n=int(r['intervals'])
        def after(x):
            a,b=Q(x['L'])*n/6,Q(x['H'])*n/6
            k=a//1+1
            assert k-1<a<=b<k
            return k
        def changes(ys):return sum(a!=b for a,b in zip(ys,ys[1:]))
        flat_k={0}|{after(x) for x in o['events'] if x['kind']=='zero'}
        f=changes([flat(Q(6*k,n),o['weights'])[0] for k in sorted(flat_k)])
        ks=[after(x) for x in roots]; counts=[];ok=0
        for hits,tr in zip(o['tree_hits'],o['trees']):
            states=[]
            for k in sorted({0}|{ks[j] for j in hits}):
                # A common factor n**8 gives integer evaluations at exact grid points.
                v=[(s,u*(6*k)**j*n**(8-j)) for j,(s,u) in enumerate(zip(o['tags'],o['weights']))]
                def fold(u):
                    if isinstance(u,int):return v[u]
                    a,x=fold(u[0]);b,y=fold(u[1])
                    if a==b:return a,x+y
                    return (a,x-y) if x>y else (b,y-x)
                s,m=fold(tr)
                assert m>0
                states.append(s)
            counts.append(changes(states));ok+=int(counts[-1]==len(hits))
        actual=[n,f,counts[0],counts[-1],ok,sum(counts)]
        assert actual==list(map(int,r.values())),actual
    print('All 9 grid sizes reproduced for 1430 ordered trees and flat evaluation. Certified gaps and first two left-fold frequencies agree.')
def hist(log):
    s=Path(log).read_text(encoding='utf-8')
    a=[l.lower().split() for l in s.splitlines() if re.search(r'^ (dense|strided|random)\s+(identity|mag|split|full|ORBIT)\s+',l)]
    assert len(a)==36
    for j,r in enumerate(rows(41)[2:]):
        if not r[0]:r[0]=family
        family=r[0]
        assert [x.lower() for x in r]==a[j]+a[j+15][3:],(j,r)
    assert rows(42)[1:]==a[30:]
    print('Tables 41 and 42 agree with the fresh hash-table implementation run, all 21 rows.')
pm()
flat_tables()
grids()
if len(argv)>2:hist(argv[2])
