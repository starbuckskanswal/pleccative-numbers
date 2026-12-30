"""Compare the printed values directly with observations and certificates.
Usage: python check_tables.py Pleccative_Research
Uses only the standard library. No measuring or updating files.
"""
import pathlib,sys,csv,json,re,collections,math
from statistics import median as med
from fractions import Fraction as F
from itertools import groupby
if not __debug__:raise RuntimeError('Use normal Python')
root=pathlib.Path(sys.argv[1])
s=next((root/'manuscript').glob('*Integrated.tex')).read_text(encoding='utf-8')
tables=['']+re.findall(r'\\begin\{table\}(.*?)\\end\{table\}',s,re.S)
assert len(tables)==66
def data(path):
    with open(root/path,newline='',encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def strip(x):
    return re.sub(r'[\s,\$]','',x)
checks=collections.Counter()
errors=[]
def row(n,*v):
    k='&'.join(map(str,v))+r'\\'
    checks[n]+=1
    if strip(k) not in strip(tables[n]):errors.append((n,k))
# Certificates for the proposed upper estimate
d='roots/bound115/'
text=(root/d/'verification.txt').read_text()
m=re.findall(r'^([ABC]{9}): words (\d+), peak (\d+), above 115 = (\d+)$',text,re.M)
assert len(m)==7
for name,a,b,c in m:row(33,r'\texttt{'+name+'}',a,b,c)
o=data(d+'outside.csv')
assert len(o)==len({(x['ordered_tree'],x['powers']) for x in o})==120
print('Outside the seven folds',collections.Counter(r['method'] for r in o))
a=data(d+'cyclic.csv')
assert len(a)==len({q["powers_abcdefghi"] for q in a})==811
eligible=[q for q in a if q['method_D_positive']=='joint inequalities']
assert len(eligible)==167
final=[q['powers_abcdefghi'] for q in eligible if q['maximum_on_retained_sets']=='115']
assert final==(root/d/'ceiling.txt').read_text().splitlines()[4].split()
assert len(final)==24
for family,number in sorted(collections.Counter(q['family'] for q in a).items()):
    peak=max(int(q['basic_J']) for q in a if q['family']==family)
    checks[34]+=1
    assert any(line.startswith(family) and f'&{number}&{peak}&' in line for line in tables[34].splitlines())
key='478563210,119,122,midR,joint inequalities,119,4,115'
assert key in s and key in (root/d/'cyclic.csv').read_text()
# Independent variations in the worked example, with signs listed by power.
p=[4,7,8,5,6,3,2,1,0]
def variation(x):return sum(i!=j for i,j in zip(x,x[1:]))
def signs(co):
    return ''.join('+' if c>0 else '-' for c in co if c)
def endpoints(w):
    a=[0]*9
    for j,x in enumerate(w):a[p[j]]=x
    left,right=[],[]
    for j in [6,5,4,7,None]:
        word=signs(a)
        left.append(word[0]);right.append(word[-1])
        if j is not None:a=[(i-j)*val for i,val in enumerate(a)]
    return variation(left),variation(right),word
for t,end in [([-1,1,1,-1],'-++-+'),([-1,1,-1,-1],'--+-+')]:
    l=[-1,1,1,-1,1]+t
    r=[1,-1,1,-1,1]+t
    vl,_,el=endpoints(l); _,vr,er=endpoints(r)
    assert end==el==er and variation(end)==3
    assert variation([l[p.index(i)] for i in range(9)])==3
    assert (vl+4-vr+3,4-vr+3,4-vr+3-1)==(11,7,6)
print('Cyclic cases',len(a),'joint cases',len(eligible),'score 115',len(final),'worked example checked')
# Exact finite and limiting probabilities
weights=data('weighted/counts.csv')
q=[F(1)]; h=[F(0)]
for r in weights[1:49]:
    i=int(r['n']);assert i==len(q)
    n=48**i
    assert n==int(r['words'])
    q.append(F(int(r['all_intervals_valid']),n))
    h.append(1+sum((q[k]-q[k+1])*h[i-k] for k in range(1,i)))
    assert h[-1]*n==int(r['sum_optimal_blocks'])
    if i in (4,8,16,24,32,48):
        row(36,i,'%.8f'%(int(r['prefix_valid'])/n),'%.8f'%q[i],'%.6f'%h[i])
S=sum(q[1:]);low=(1-q[-1])/S;hi=1/S
print('Density by exact sums',float(low),float(hi),'mean',float(S),float(1/low))
assert F('.15087752')<low<=hi<F('.15087786')
assert F('6.62787')<S<=1/low<F('6.62790')
# The three launch medians and within-launch ratios
g=collections.defaultdict(list)
for n in (1,2,3):
    o=json.loads((root/f'evidence/native{n}.json').read_text())
    assert len(o['sequential']+o['parallel'])==24
    for r in o['sequential']+o['parallel']:
        assert len(r['samples_ms'])==9
        t=med(r['samples_ms'])
        assert t==r['median_ms']
        g[r['strategy'],r['backend'],r.get('workers',0)].append((t,r.get('baseline_ms')))
for kind,name in [('left','Left fold'),('tree','Canonical tree'),('totals','Totals')]:
    row(47,name,*[f'{med(x for x,b in g[kind,w,0]):.3f}' if (kind,w,0) in g else '---' for w in ['python','numpy','native']])
for (kind,w,k),v in g.items():
    if not k:continue
    t=[x for x,b in v]; ratio=med(b/x for x,b in v)
    if kind=='tree':
        row(48,k,f'{med(t):.3f}',f'{min(t):.3f}--{max(t):.3f}',f'{ratio:.2f}')
    else:row(49,k,*['%.3f'%x for x in t+[med(t)]],f'{ratio:.2f}')
print('Native timing calls',sum(map(len,g.values()))*9)
def grouped(rs,keys):
    result=collections.defaultdict(list)
    for r in rs:result[tuple(r[k] for k in keys.split())].append(r)
    return result
for (b,e,k),v in grouped(data('evidence/scaling_summary.csv'),'backend executor task').items():
    a={(int(r['run']),int(r['P'])):float(r['serial_ms'])/float(r['parallel_ms']) for r in v}
    assert len(a)==8
    row(50,b.title() if b=='python' else 'NumPy',e,'Tree' if k=='canon_tree' else 'Balance',*['%.2f / %.2f'%(a[1,j],a[2,j]) for j in (1,2,4,8)])
# Unit interval timing observations
obs=[]
for i in ('','2','3'):
    rs=data(f'folds/times{i}.csv')
    for r in rs:
        assert med([F(r[f't{k}']) for k in range(1,6)])==F(r['batch_ms'])
    obs.extend(rs)
pairs=grouped(obs,'family unit_length threads method')
def time(f,l,k,t,b=True):
    return med([F(r['batch_ms'])+b*F(r['build_ms']) for r in pairs[f,str(l),str(k),t]])
for l in [16,256,4096,16384]:
    row(51,l,*['%.3f'%time('uniform',l,k,m,False) for k in (1,4) for m in ['replay','paths','doubling']])
    for f in ['uniform','cyclic','single']:row(52,l,*['%.3f'%time(f,l,4,m) for m in ['replay','paths','doubling']])
    for m in ('replay','paths'):
        value=math.log10(float(time('uniform',l,4,m)))
        assert f'{value:.6f}' in s
        print('Plot coordinate',l,m,'%.6f'%value,'shown',f'{value:.6f}' in s)
print('Batches, break-even 256',[float(F(p['build_ms'])/(F(r['batch_ms'])-F(p['batch_ms']))) for r,p in zip(pairs['uniform','256','4','replay'],pairs['uniform','256','4','paths'])])
# Weighted prefix and query times, including matched comparisons
def paired(v):
    row(64,*['%.4f'%x for x in [min(v),med(v),max(v)]],f'{sum(x>1 for x in v)}/{len(v)}')
for (n,),rs in grouped(data('weighted/scan_timings.csv'),'steps').items():
    row(62,n,*['%.4f'%med(float(r[k]) for r in rs) for k in ('serial_ms','turn1_ms','turn_p_ms','scan1_ms','scan_p_ms')])
    paired([float(r['serial_ms'])/float(r['turn_p_ms']) for r in rs])
for a,rs in grouped(data('weighted/timings.csv'),'word batch').items():
    t=[(float(r['build_ms']),float(r['parallel_replay_ms']),float(r['parallel_ms'])) for r in rs]
    b,r,i=map(med,zip(*t)); total=med(c+x for c,_,x in t)
    row(63,rs[0]['n'],rs[0]['cells'],*['%.3f'%v for v in [b,r,i,total]],('%.3f' if r/total<1 else '%.2f')%(r/total))
    paired([y/(x+z) for x,y,z in t])
    if a[0]=='mixed':print('Mixed threshold',b/(r-i),[sum(x+k*z<k*y for x,y,z in t) for k in [6,8]])
print('Row comparisons by table',dict(checks))
print('Disagreements',errors)
assert not errors
