"""Verify the shipped certificates, including binary64 rounding by rational bounds.
Run python check.py --cpp to compile the second upper-bound implementation.
"""
import csv,sys,os,math,subprocess,tempfile,json
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
from itertools import product
import witness,upper

here=Path(__file__).resolve().parent

def point(w,t):
    # Independent three-accumulator rule, using exact rational arithmetic.
    v=[Q(0)]*3
    for i,a in enumerate(w):
        v[i%3]+=a*t**i
        mid=sorted(v)[1]
        v=[max(Q(0),x-mid) for x in v]
    x=max(v)
    assert x>0
    return '+|-'[v.index(x)],x

def read(name):
    with (here/name).open(newline='') as f:return list(csv.DictReader(f))

def lower():
    p=read('probes25.csv')
    assert len(p)==26
    label=None
    t0=Q(0)
    for row in p:
        t=Q(int(row['p_for_t=p/1000']),1000)
        assert t>t0
        a,r=point(witness.SIMPLE,t)
        assert a==row['ray'] and a!=label and r*1000**8==int(row['radius_times_1000_to_power_8'])
        label,t0=a,t
    print('Verified 25 disjoint ray changes for the small witness.')
    roots=read('roots87.csv')
    assert len(roots)==87
    cells=Counter()
    previous=Q(0)
    doubles=[]
    for row in roots:
        j=int(row['cell'])
        L,H=Q(row['lower_exact']),Q(row['upper_exact'])
        assert previous<L<H and H-L<Q(1,10**50)
        assert Q(witness.KNOTS[j],1000)<L<H<Q(witness.KNOTS[j+1],1000)
        a,b=row['left_ray'],row['right_ray']
        assert point(witness.STRONG,L)[0]==a!=b==point(witness.STRONG,H)[0]
        pol=[w if k=='+' else -w for k,w in zip(row['signs_low_to_high'],witness.STRONG)]
        def value(x):return sum(v*x**i for i,v in enumerate(pol))
        assert value(L)*value(H)<0
        previous=H
        cells[j]+=1
        # Prove that the entire isolator lies in one open rounding cell.
        y=float(L)
        lo=(Q(math.nextafter(y,-math.inf))+Q(y))/2
        hi=(Q(math.nextafter(y,math.inf))+Q(y))/2
        assert lo<L<H<hi
        doubles.append(y)
    assert [cells[i] for i in range(8)]==[34,21,13,8,5,3,2,1]
    assert len(set(doubles))==74
    assert Counter(Counter(doubles).values())=={1:61,2:13}
    print('Verified 87 rational isolators. Correct binary64 rounding gives 74 values.')
    assert len(set(doubles[:34]))==21
    print('The 13 pairs that round together all occur in cell zero.')

def grouped_check(tmp):
    import grouped,cyclic
    data=grouped.compute()
    assert json.loads(json.dumps(data))==json.loads((here/'grouped.json').read_text())
    assert data['threshold']==131
    S=data['summary']
    assert all(row['grouped_max']<=(141 if n==34 else 131) for n,row in S.items())
    assert sum(r['orders'] for r in S.values())==6920673
    assert sum(r['selected'] for r in S.values())==531
    assert len(data['selected'])==531
    spectrum=Counter()
    exceptional=[]
    for tree in data['selected']:
        spectrum.update(tree['above'])
        if tree['above']:
            exceptional.append(tree['tree'])
    # Characterize the six labelled combs by all permutations of the rays.
    import itertools
    cyclic_trees=set()
    for A,B,C in itertools.permutations((1,2,3)):
        comb=tuple(sorted((A,B)))
        for ray in (C,A,B,C,A,B,C):
            comb=(ray,comb)
        cyclic_trees.add(comb)
    assert set(exceptional)==cyclic_trees and S[34]['trees']==6
    assert max(spectrum)==141 and spectrum[141]==156
    assert (here/'cyclic141.csv').read_text()==cyclic.csv_text()
    print('Verified 6,920,673 grouped cases on 531 trees. Only six cyclic colourings exceed 131.')
    print('Grouped maximum 141. All 26 orders up to reversal and ray relabelling verified.')
    if '--cpp' in sys.argv:
        exe=tmp/('grouped.exe' if os.name=='nt' else 'grouped')
        subprocess.run([os.environ.get('CXX','g++'),'-std=c++17','-O3',str(here/'grouped.cpp'),'-o',str(exe)],check=True)
        result=subprocess.check_output([str(exe)],text=True)
        assert result==(here/'grouped.txt').read_text()
    else:
        result=(here/'grouped.txt').read_text()
    lines,high=result.split('score count_above_131\n')
    keys=lines.splitlines()[0].split()[1:]
    observed={}
    for x in lines.splitlines()[1:]:
        n,*row=map(int,x.split())
        observed[n]=dict(zip(keys,row,strict=True))
    assert observed==S
    assert dict(tuple(map(int,x.split())) for x in high.splitlines())==dict(spectrum)
    print(('Fresh C++ run' if '--cpp' in sys.argv else 'Saved C++ output')+
          ' agrees on all grouped maxima and the distribution above 131.')


def joint_check(tmp):
    import joint,cuts
    cuts.verify()
    data=joint.compute()
    assert json.loads(json.dumps(data))==json.loads((here/'joint.json').read_text())
    assert data['bound']==124
    summary=data['summary']
    assert sum(r['orders'] for r in summary.values())==12995817
    assert sum(r['joint'] for r in summary.values())==198612
    assert {s:r['peak'] for s,r in data['combs'].items()}=={'ABCABCABC':124,'ABCABCBAC':116,'ABCACBACB':115}
    print('Verified 12,995,817 cases above 124. The opposite-tail calculation covers 198,612 cases.')
    result=(here/'joint.txt').read_text()
    if '--cpp' in sys.argv:
        exe=tmp/('joint.exe' if os.name=='nt' else 'joint')
        subprocess.run([os.environ.get('CXX','g++'),'-std=c++17','-O3',str(here/'joint.cpp'),'-o',str(exe)],check=True)
        assert subprocess.check_output([str(exe)],text=True)==result
    lines=result.splitlines()
    keys=lines[0].split()[1:]
    seen={}
    hist={}
    for line in lines[1:]:
        k,*vals=line.split()
        if k.isdecimal():
            seen[int(k)]=dict(zip(keys,map(int,vals),strict=True))
        else:
            hist[k]=dict(tuple(map(int,p.split('='))) for p in vals)
    assert seen==summary
    assert hist=={s:r['histogram'] for s,r in data['combs'].items()}
    print(('Fresh C++ run' if '--cpp' in sys.argv else 'Saved C++ output')+
          ' agrees on all shared-cut counts and the three score histograms. Upper bound 124.')


def crossing_check(tmp):
    import crossing,frontier,refine

    data=crossing.compute()
    assert json.loads(json.dumps(data))==json.loads((here/'crossing.json').read_text())
    assert data['bound']==122 and data['cutoff']==120
    summary=data['summary']
    assert sum(r['orders'] for r in summary.values())==18280515
    assert sum(r['joint'] for r in summary.values())==383280
    assert {s:r['peak'] for s,r in data['combs'].items()}=={'ABCABCABC':122,'ABCABCBAC':114,'ABCACBACB':115,'ABCABCACB':113,'ABCACBCAB':111}
    print('Verified 18,280,515 cases above 120. The opposite-tail calculation covers 383,280 cases.')
    result=(here/'crossing.txt').read_text()
    if '--cpp' in sys.argv:
        exe=tmp/('crossing.exe' if os.name=='nt' else 'crossing')
        subprocess.run([os.environ.get('CXX','g++'),'-std=c++17','-O3',str(here/'crossing.cpp'),'-o',str(exe)],check=True)
        assert subprocess.check_output([str(exe)],text=True)==result
    lines=result.splitlines()
    keys=lines[0].split()[1:]
    seen={}
    hist={}
    for line in lines[1:]:
        k,*vals=line.split()
        if k.isdecimal():
            seen[int(k)]=dict(zip(keys,map(int,vals),strict=True))
        else:
            hist[k]=dict(tuple(map(int,p.split('='))) for p in vals)
    assert seen==summary
    assert hist=={s:r['histogram'] for s,r in data['combs'].items()}
    print(('Fresh C++ run' if '--cpp' in sys.argv else 'Saved C++ output')+
          ' agrees on the counts at 120 and the five score histograms. Upper bound 122.')


    assert frontier.csv_text()==(here/'frontier.csv').read_text()
    assert Counter(int(r['minimum']) for r in read('frontier.csv'))=={121:59,122:46}
    print('Verified 118 exclusions, 59 orders at 121 and 46 at 122.')

    assert refine.csv_text()==(here/'refined.csv').read_text()
    print('After splitting and endpoint signs, 20 orders score 121 and 24 score 122.')
    import ratios
    assert ratios.csv_text()==(here/"ratios.csv").read_text()
    print("Five further exclusions. Verified 4,680 rational signs on 39 orders, including 19 at 122.")

def both_cuts_check():
    import bothcuts,firstzero
    assert bothcuts.csv_text()==(here/'bothcuts.csv').read_text()
    assert firstzero.csv_text()==(here/'firstzero.csv').read_text()
    assert len(read("bothcuts.csv"))==39 and sum(int(r["signs"]) for r in read("bothcuts.csv"))==28080
    assert Counter(int(r['upper']) for r in read('firstzero.csv'))=={118:11,119:22,120:6}
    print('Verified 28,080 rational interval signs on 39 rows, including both later zeros of g.')
    print('Verified disjoint groups, pair parity and the first-zero deductions. Intermediate upper bound 120.')

def main():
    lower()
    with tempfile.TemporaryDirectory() as d:
        tmp=Path(d)
        subprocess.run([sys.executable,str(here/'witness.py'),d],check=True)
        for name in ('probes25.csv','roots87.csv'):
            assert (tmp/name).read_text()==(here/name).read_text()
        data=json.loads((here/'upper.json').read_text())
        assert json.loads(json.dumps(upper.compute()))==data
        assert data[-1]['max_path']==data[-1]['max_tree_weight']==201
        print('Python upper enumeration matches the certificate.')
        if '--cpp' in sys.argv:
            exe=tmp/('counter.exe' if os.name=='nt' else 'counter')
            subprocess.run([os.environ.get('CXX','g++'),'-std=c++17','-O3',str(here/'recheck.cpp'),'-o',str(exe)],check=True)
            result=subprocess.check_output([str(exe)],text=True)
        else:
            result=(here/'recheck.txt').read_text()
        lines=result.splitlines()
        for line,obj in zip(lines[:8],data):
            fields={a:int(b) for a,b in (s.split('=') for s in line.split())}
            assert fields['n']==obj['leaves'] and fields['trees']==obj['trees']
            assert fields['max_forms']==obj['max_forms'] and fields['bound']<=201
        assert fields['bound']==201 and fields['refined']==174
        hist={k:int(v) for k,v in (line.split() for line in lines[8:])}
        assert hist==data[-1]['frequencies']
        print(('Fresh C++ run' if '--cpp' in sys.argv else 'Saved C++ output')+' agrees on the full histogram and ungrouped bound.')
        grouped_check(tmp)
        joint_check(tmp)
        crossing_check(tmp)
        both_cuts_check()
        import verify119
        verify119.main()

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run with Python assertions enabled')
    main()
