"""Independent exact checks for octic.json. Python 3.10+, SymPy, C++17."""
import itertools,json,subprocess,tempfile,os,sys
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
import sympy as sp
root=Path(__file__).resolve().parent
path=Path(sys.argv[1]) if len(sys.argv)>1 else root/'octic.json'
data=json.loads(path.read_text())
w=[401,1632,4477,7534,9490,8255,5374,2186,577]
assert data['weights']==w and data['tags']==[i%3 for i in range(9)]
t=sp.Symbol('t')
pools=[sum(w[i]*t**i for i in range(j,9,3)) for j in range(3)]
D=[sp.Poly(a-b,t) for a,b in itertools.combinations(pools,2)]
signs=[tuple(x)+(1,) for x in itertools.product([-1,1],repeat=8)]
P=[sp.Poly(sum(i*v*t**j for j,(i,v) in enumerate(zip(s,w))),t) for s in signs]
assert all(p.gcd(q).degree()==0 for p in P for q in D)
assert all(p.is_irreducible for p in P)
def sturm(p,L,H):
    if L==H:return int(p.eval(L)==0)
    return int(p.count_roots(L,H))
def checkboxes(rows):
    assert all(0<F(r["L"])<=F(r["H"]) for r in rows)
    assert all(F(a["H"])<F(b["L"]) for a,b in zip(rows,rows[1:]))
    assert all(float(F(r['L']))==r['x'] for r in rows)
boxes=data['candidates']
checkboxes(boxes)
assert len(boxes)==358
assert max(F(box['H']) for box in boxes)<6
assert min(F(y['L'])-F(x['H']) for x,y in zip(boxes,boxes[1:]))>F(111,10**9)
sturm_counts=[sturm(p,0,sp.oo) for p in P]
cases=[]
for r in boxes:
    L,H=F(r['L']),F(r['H'])
    [(idx,mult)]=r['forms']
    assert mult==1 and sturm(P[idx],L,H)==1
    sturm_counts[idx]-=1
    # Choose an integer scale. Round each leaf down at the RIGHT endpoint.
    # Exact input magnitudes after scaling have total error at most E.
    hi=[v*H**j for j,v in enumerate(w)]
    lo=[v*L**j for j,v in enumerate(w)]
    scale=10**16//sum(hi)
    assert scale>0
    leaf=[int(y*scale) for y in hi]
    assert sum(leaf)<=10**16
    E=9+int((sum(hi)-sum(lo))*scale)
    residual=[abs(sum(v*y for v,y in zip(s,leaf))) for s in signs]
    assert residual[idx]<=E and all(v>3*E for k,v in enumerate(residual) if k!=idx)
    cases.append(' '.join(map(str,[E]+leaf)))
assert not any(sturm_counts)
print('All 256 signed polynomials checked by Sturm counts. All 768 gcds are constant.',flush=True)
ev=data['events']
checkboxes(ev)
assert sum(sturm(p,0,sp.oo)-(p.eval(0)==0) for p in D)==len(ev)
for r in ev:
    L,H=F(r['L']),F(r['H'])
    a,b=r['pair']
    p=sp.Poly(pools[a]-pools[b],t)
    assert sturm(p,L,H)==1 and p.gcd(p.diff()).degree()==0
    k=3-a-b
    f=lambda i,x:sum(w[j]*x**j for j in range(i,9,3))
    assert (r['kind']=='zero' and f(a,L)>f(k,H)) or (r['kind']=='corner' and f(a,H)<f(k,L))
assert sum(e['kind']=='zero' for e in ev)==12
print('All flat zeros and lower ties verified.',flush=True)
with tempfile.TemporaryDirectory() as d:
    exe=Path(d)/('replay.exe' if os.name=='nt' else 'replay')
    subprocess.run([os.getenv('CXX','g++'),'-O3','-std=c++17',str(root/'replay.cpp'),'-o',str(exe)],check=True)
    out=subprocess.check_output([str(exe)],input='\n'.join(cases)+'\n',text=True).splitlines()
    assert list(map(int,out[:len(boxes)]))==[r['free'] for r in boxes]
    assert [list(map(int,r.split())) for r in out[len(boxes):]]==data['stats']['free']
print('C++ enumeration matches the complete histogram and all 358 unrestricted counts.',flush=True)
# Independently compute all ordered results by triples and ordinary integer arithmetic.
def pool(a,b):
    totals=[x+y for x,y in zip(a,b)]
    mid=sorted(totals)[1]
    return tuple(max(x-mid,0) for x in totals)
def symbol(tree):
    if type(tree)==int:return (tree,)
    return symbol(tree[0])+symbol(tree[1])
def code(tree):
    if type(tree)==int:return tree
    return code(tree[0]),code(tree[1])
trees=[code(r) for r in data['trees']]
assert len(set(trees))==len(trees)==1430 and all(symbol(t)==tuple(range(9)) for t in trees)
seen=[[] for _ in trees]
for j,line in enumerate(cases):
    E,*v=map(int,line.split())
    memo={i:tuple(x if i%3==s else 0 for s in range(3)) for i,x in enumerate(v)}
    def point(t):
        if t not in memo:memo[t]=pool(point(t[0]),point(t[1]))
        return memo[t]
    hits=[idx for idx,t in enumerate(trees) if sum(point(t))<=E]
    assert len(hits)==boxes[j]['ordered']
    for idx in hits: seen[idx].append(j)
assert seen==data['tree_hits']
assert [list(x) for x in sorted(Counter(map(len,seen)).items())]==data['stats']['ordered']
print('All 511,940 ordered tree and candidate decisions match.')
assert len({tuple(s) for s in seen})==334
assert sum(r['free']>0 for r in boxes)==286 and sum(r['ordered']>0 for r in boxes)==76
assert sum(r['free'] for r in boxes)==8022315 and sum(r['ordered'] for r in boxes)==5350
assert max(F(boxes[j]['H']) for j in seen[-1]) < F(893,1000)
assert min(F(boxes[j]['L']) for j in seen[0]) > F(1028,1000)
assert len(seen[15])==1 and len(seen[-1])==len(seen[0])==21
assert min(abs(sum(a*b for a,b in zip(w,s))) for s in signs)==18
a=(0,0,0)
for j in (8,7,5,6,3,4,2,1,0):
    a=pool(a,tuple(w[j] if r==j%3 else 0 for r in range(3)))
assert sum(a)==18
print('The two folds, one-root example, separation, overlaps and incidences agree.')
