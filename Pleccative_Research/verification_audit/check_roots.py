"""Direct checks of the manuscript's root data without loading project modules.
Use Python 3.10+ in normal mode. Argument is the extracted Pleccative_Research directory.
"""
from collections import Counter,defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import prod
from pathlib import Path
from sys import argv
import json,csv,re

if not __debug__:raise RuntimeError("Enable assertions.")
root=Path(argv[1])
tex=next((root/"manuscript").glob("*Integrated.tex")).read_text(encoding="utf-8")
def data(filename):
    with (root/"roots"/filename).open(encoding="utf-8-sig",newline="") as fd:
        return list(csv.DictReader(fd))
def evaluate(word):
    s=None
    m=F(0)
    for ray,z in word:
        assert z>0
        if ray==s:m+=z
        elif z<m:m-=z
        elif z==m:m=F(0);s=None
        else:m=z-m;s=ray
    return s,m
def patterns():
    # Reconstruct all 16 patterns directly from the typeset table.
    cases=re.findall(r"\\ttfamily ([LR]{7}) & ([0-8]{9}) & ([ABC]{9}) & \$([\d,]+)\$",tex)
    assert len(cases)==len({r[0] for r in cases})==16
    boxes=defaultdict(list)
    for r in data("dominance/root_brackets.csv"):
        shift=F(2)**int(r['binary_shift'])
        boxes[r['case']].append((int(r['gap']),int(r['left_integer'])*shift,int(r['right_integer'])*shift))
    assert len(boxes)==16
    for key,perm,colors,exp in cases:
        p=list(map(int,perm));b=list(map(int,exp.split(',')))
        assert sorted(p)==list(range(9)) and len(b)==9
        def lengths(t):return [F(2)**-j*t**k for k,j in enumerate(b)]
        def point(t):
            w=lengths(t)
            return evaluate([(c,w[j]) for c,j in zip(colors,p)])[0]
        bands=[]
        for j in range(8):
            h=F(2)**(b[j+1]-b[j])
            bands.append((h/2,h*2))
            for k,t in [(j,h/2),(j+1,2*h)]:
                v=lengths(t)
                assert 2*v[k]>sum(v)
        prev=0
        assert len(boxes[key])==87
        for gap,l,u in boxes[key]:
            a,z=bands[gap]
            assert 0<=prev<=l<u and a<=l<u<=z
            assert None not in (x:= (point(l),point(u))) and x[0]!=x[1]
            prev=u
    print('16 printed examples, 256 strict comparisons, 1392 disjoint open cells within their respective examples')
def levels():
    weights={'symmetric':[1,300,18000,216000,486000,216000,18000,300],
             'sparse_scale':[4000,4000,800,41]+[F(2)**-j for j in (16,48,96,160)],
             'quartic':[1,10,21,10,1]+[F(2)**-j for j in (16,48,96)]}
    table=data("dominance/levels.csv")
    assert len(table)==12
    assert tuple(sum(int(r[k]) for r in table) for k in ['polynomials','root_occurrences','distinct_cuts'])==(2136,5812,5808)
    counts=defaultdict(Counter);previous=defaultdict(int)
    peaks=data("dominance/critical_values.csv")
    for r in peaks:
        f=r['family'];d=int(r['added_power'])
        scale=F(1,2**int(r['dyadic_denominator_power']))
        a,b=(int(r['radius_'+s+'_numerator'])*scale for s in ('lower','upper'))
        assert 0<a<=b
        w=weights[f][:d]
        word=[('ABC'[j%3],c*a**j) for j,c in enumerate(w)]
        ray,h=evaluate(word)
        delta=sum(c*(b**j-a**j) for j,c in enumerate(w))
        lo,hi=map(F,[r['lambda_lower'],r['lambda_upper']])
        assert ray==r['peak_ray'] and h>delta
        assert previous[f,d]<lo<=(h-delta)/b**d<=(h+delta)/a**d<=hi
        previous[f,d]=hi
        counts[f,d][ray]+=1
        assert sum(counts[f,d].values())==int(r['rank'])
    assert len(peaks)==345 and len(counts)==12
    for (f,d),num in counts.items():
        vals=tuple(2*(sum(num.values())-num[x])+int(x!='A') for x in 'ABC')
        assert vals==[(16,11,19),(32,27,19),(32,53,45),(74,53,87)][d-5]
    print('345 certified height intervals checked from rational radii, increasing within each family. All 36 maxima agree.')
def sign_changes(p,w):
    x=[w[p.index(j)] for j in range(9)]
    return sum(i!=j for i,j in zip(x,x[1:]))
def final_eight():
    body=tex.split(r'\label{tab:piece119}')[1].split(r'\end{tabular}')[0]
    cases=re.findall(r'\$\(([0-8,]+)\)\$&(\d+)&(\d+)&(\d+)&(\d+)',body)
    assert len(cases)==8
    no_gain=[]
    for row in cases:
        p=list(map(int,row[0].split(',')))
        words=[[-1,1,1,-1,1,-1,1,-1,-1],[-1,1,1,-1,1,-1,1,-1,1],[-1,1,1,-1,1,-1,1,1,-1]]
        v=[sign_changes(p,w) for w in words]
        assert v==list(map(int,row[2:]))
        if min(v)>3:no_gain.append(p)
    assert no_gain==[[1,4,8,3,2,0,5,6,7],[3,6,8,5,4,0,1,2,7]]
    def coeffs(p,w,seq):
        return tuple(a*prod(d-q for q in seq) for d,a in zip(p,w))
    def bound(p):
        a,b,c,d,e=p[:5]
        return F((b-a)*(b-d)*(b-e),(c-a)*(c-d)*(c-e))
    p,q=no_gain
    assert bound(p)==F(1,35) and bound(q)==F(1,10)
    assert coeffs(p,words[2],[2])==(1,2,6,-1,0,2,3,4,-5)
    assert F(6,(7-1)*(7-3)*(7-2))==F(1,20) and bound(p)+F(5,20)<1
    assert coeffs(q,words[1],[4,1,0])==(6,60,224,-20,0,0,0,4,126)
    assert 20*bound(q)<6
    print('All 24 first-piece variations, both coefficient bounds and both exceptional differentiated expressions agree at 119.')
def cases115():
    rows=data("bound115/cyclic.csv")
    methods=Counter();patterns=Counter();base=Counter()
    required=set();empty=set()
    groups=defaultdict(list)
    joint=[r for r in rows if r['method_D_positive']=='joint inequalities']
    records=json.loads((root/'roots/bound115/multipliers.json').read_text())
    for r in rows:
        key=r['powers_abcdefghi']
        p=list(map(int,key))
        assert sorted(p)==list(range(9))
        a,b,c,d,e=p[:5]
        l,u=sorted([d,e])
        mode=('low' if u<a else 'high' if b<l else 'mid' if a<l<u<b else '?')+('L' if c<a else 'R' if b<c else 'M')
        assert a<b and mode==r['family']
        groups[mode].append(key)
        m=r['method_D_positive']
        methods[m]+=1
        if mode in ('highR','lowR'):
            A,B,C=[(h-d)*(h-e) for h in [a,b,c]]
            M=abs(B-A);s=b-a;q=c-b
            assert min(A,B,C,s,q)>0
            loss= M*q>s*A or M*(q+s)>s*B or M**s*(s+q)**(s+q)>C**s*s**s*q**q
            if mode=='highR':assert loss and 0 in p[5:]
            elif loss:patterns['loss']+=1
            else:
                assert b==a+1 and c==b+1
                patterns[key[:5]]+=1
                # If e<d the least allowed y is obtained at x=M/C.
                t=F((c-e)*M,C)-s
                if e>d:assert t>=0 and key[:5] in ('56701','67801','67802','67812')
                else:assert t/(d-e)=={'56710':F(2,3),'67821':F(2,3),'67810':F(5,7),'67820':F(5,12)}[key[:5]]
        if m=='short right interval':assert key[:5]=='67853' and p[6:8]==[1,0]
        if m=='joint inequalities':
            B=int(r['before_active_sets']);base[B]+=1
            retained=0
            for k in range(4):
                if B-2*(3-k)<=115:continue
                for subset in combinations('012',k):
                    code=key+'_'+''.join(subset)
                    required.add(code)
                    if 'empty' in records[code]:empty.add(code)
                    else:retained+=1
            assert int(r['feasible_or_retained_sets'])==retained
            assert bool(retained)==bool(r['maximum_on_retained_sets'])
        else:
            assert [r[k] for k in ('before_active_sets','feasible_or_retained_sets','maximum_on_retained_sets')]==['','0','']
    assert len(rows)==811 and len(joint)==167
    assert len(required)==356 and required==set(records) and len(empty)==5
    assert sorted(base)==[116,117,118,119,120]
    assert patterns['loss']==43 and sum(patterns.values())==103
    assert len(groups['highR'])==326
    z=[r for r in joint if r['feasible_or_retained_sets']=='0']
    assert len(z)==5
    assert sum(r['maximum_on_retained_sets']=='115' for r in joint)==24
    print('Power families',dict((key,len(val)) for key,val in groups.items()))
    print('lowR split',dict(patterns))
    print('644 rows with placeholder zero. Actual 167 joint rows by initial score',dict(sorted(base.items())))
    print('356 required active subsets, five excluded subsets. Joint orders with zero retained subsets', [r['powers_abcdefghi'] for r in z])
    print('24 final estimates equal 115. The score counts only designated joint rows.')
if __name__=='__main__':
    patterns()
    levels()
    final_eight()
    cases115()
