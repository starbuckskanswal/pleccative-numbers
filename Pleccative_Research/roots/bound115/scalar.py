"""Integer proof for the cyclic orders that remain after the vectorized screen.
No saved scores enter the upper-bound calculation. Only inequality certificates
are loaded. Their two sides are rebuilt and checked coordinate by coordinate.
"""
from collections import Counter
from math import prod
from itertools import combinations
from pathlib import Path
import csv, json
if not __debug__:raise RuntimeError("Enable Python assertions.")
T=((1,-1,-1,1),(1,-1,1,-1),(1,-1,1,1))
U=((1,1,-1,-1),(1,1,-1,1))
E4=(4,3,0,1)
BOTH=(E4,(4,3,1,0))
def poly(w,p,E=()):
    return tuple(s*prod(p[i]-p[j] for j in E) for i,s in enumerate(w))
def var(x):
    return sum(i!=j for i,j in zip(x,x[1:]))
def signs(p,w,J=()):
    q=poly(w,p,J)
    return [1 if q[i]>0 else -1 for i in sorted(range(len(w)),key=p.__getitem__) if q[i]]
def V(p,w,J=()):return var(signs(p,w,J))
def end(p,w,J,last):
    return var([signs(p,w,J[:i])[-int(last)] for i in range(len(J)+1)])
def sheets(p,t,ep):
    a,b,c,d,e=p[:5]
    tail=tuple(ep*v for v in t)
    w=(-1,1,1,-1,-1 if ep==1 and c<min(a,d) else 1)+tail
    v=(1,-1,1,1 if b>c else -1,-1 if b>c or (ep==1 and c>d) else 1)+tail
    return w,v
def whole(p,t,ep):
    w,v=sheets(p,t,ep)
    # Both deletion orders have the same endpoint cost here.
    costs={end(p,w,J,0)+4+V(p,w,J)-end(p,v,J,1) for J in BOTH}
    assert len(costs)==1
    return costs.pop()
def halves(p,t,ep,active=False):
    w,v=sheets(p,t,ep)
    chains=((4,3),(4,3,0),(4,3,1))+BOTH
    left_chains=((4,),)+chains+(((),) if ep<0 else ())
    L=min(end(p,w,J,0)+V(p,w,J) for J in left_chains)
    R=min(len(J)-end(p,v,J,1)+V(p,v,J) for J in chains)
    # A negative initial terminal coefficient and J(1)>=0 use one zero by t=1.
    if active and signs(p,w,E4)[0]<0:
        R=min(R,4-end(p,v,E4,1)+V(p,v,E4)-1)
    return L,R
def unmatched(p,G):
    # Returns local minima, basic sum with pair parity, sum without parity.
    a,b,c,d,e=p[:5]
    order=sorted(range(9),key=p.__getitem__)
    def pair(L,R):
        y=4+V(p,L,(0,1))
        s=(-1,-1)+L[2:]
        basic=y-(y+(s[order[0]]!=s[order[-1]]))%2
        best=min(basic,V(p,L)+V(p,R),*(y-2+end(p,L,K,0)-end(p,R,K,1)
                                        for K in ((0,1),(1,0))))
        return best,basic,y
    total=[0]*3
    for u in U:
        L=(-1,1,1,-1,1)+tuple(-v for v in u)
        R=(1,-1)+L[2:]
        total=[x+y for x,y in zip(total,pair(L,R))]
        L=(-1,1,1,-1,-1)+u
        R=(1,-1)+L[2:]
        S=(1,-1,1,1,-1)+u
        top=S if b>c else R
        basic=5+G+V(p,L,(3,0,1))
        best=min(pair(L,R)[0]+V(p,S),V(p,L)+1+V(p,R,(3,))+G-end(p,top,(3,),1),
                 *(basic-3+end(p,L,K,0)-end(p,top,K,1)
                   for K in ((3,0,1),(3,1,0))))
        total=[total[0]+best,total[1]+basic,total[2]+basic]
    return tuple(total)

def low_order(p):
    # Low d,e with no automatic two-unit loss. The explicit estimates in
    # the text cover exactly these five-letter strings.
    return ''.join(map(str,p[:5]))
def classification(p):
    a,b,c,d,e=p[:5]
    assert a<b
    box='low' if max(d,e)<a else 'high' if min(d,e)>b else 'mid'
    if box=='mid':assert a<min(d,e)<max(d,e)<b
    return box+('L' if c<a else 'M' if c<b else 'R')
def automatic(p):
    a,b,c,d,e=p[:5]
    A,B,C=((k-d)*(k-e) for k in (a,b,c))
    M=abs(B-A)
    s=b-a
    q=c-b
    if min(A,B,C)<0:return 4
    bad=(abs(q)*M>s*A or abs(s+q)*M>s*B)
    if q>0:bad|=M**s*(s+q)**(s+q)>C**s*s**s*q**q
    return 2 if bad else 0

def first_left(p):
    # Requires the unique left zero described in the text.
    k=p.index(0)
    assert k>=5
    used=set()
    for u in U:
        if u[k-5]<0:
            s=(1,-1,1,-u[-1])
            assert s in T and s not in used and s[k-5]>0
            assert tuple(i+j for i,j in zip(s,u))==(2,0,0,0)
            used.add(s)
    return 2+sum(t[k-5]<0 for t in T)
def early_pairs(p):
    k=p.index(0)
    return sum(u[k-5]>0 for u in U) if k>=5 else 0

def handle(row):
    p,screen,joint,G,H,H2,loss=row
    a,b,c,d,e=p[:5]
    k=p.index(0)
    mode=classification(p)
    assert 115<screen<=122 and sorted(p)==list(range(9))
    assert G==1+(c>b) and H==(5 if c<b else 4 if c<d else 3)
    assert H2==min(H,V(p,(-1,1,1,-1))+V(p,(1,-1,1,-1)),3 if c<d<a else 5)
    assert loss==automatic(p)
    local,basic,plain=unmatched(p,G)
    blocks=[sum(whole(p,t,i) for i in (1,-1)) for t in T]
    separate=[sum(min(whole(p,t,i),sum(halves(p,t,i))) for i in (1,-1)) for t in T]
    raw=sum(16+2*G+H+sum(V(p,sheets(p,t,i)[0],E4) for i in (1,-1)) for t in T)
    assert raw+basic==joint
    # For c>b, a double or absent g cut costs at most one in each matched block.
    if G==2:assert joint-9<=115
    def per_block(h,discount):
        return local+sum(min(x-discount,y)+2*G+h for x,y in zip(blocks,separate))
    W=sum(blocks)
    def at(h,discount,unm=local):
        return W+3*(2*G+h-discount)+unm
    def beginning(h,discount):
        assert k>=5
        return at(h,discount,min(local,plain-first_left(p)))
    assert mode in {'highL','highR','midM','midR','lowL','lowR'}
    if mode=='highL':
        assert c<a<b<min(d,e) and per_block(3,0)<=115
        return mode,'three D cuts',None
    if mode=='midM':
        assert a<c<b and (c-d)*(c-e)>0 and H2==4 and per_block(4,2)<=115
        return mode,'terminal signs',None
    if mode=='lowL':
        assert low_order(p) in ('67510','67512','67521') and per_block(H2,2)<=115
        return mode,'small d and e',None
    if mode=='lowR':
        assert a<b<c and H2==3
        if loss==0:
            assert low_order(p) in '56701 56710 67801 67802 67810 67812 67820 67821'.split()
        else:assert loss==2
        if per_block(3,2)<=115:return mode,'two per block',None
        if at(3,2,plain-early_pairs(p))<=115:return mode,'initial pair',None
        # The remaining exponents have p_d=5, p_a=6. If D(1)<=0 the
        # right positive hump cannot rise. Otherwise use the unique left zero.
        assert low_order(p)=='67853' and k==7 and loss==2
        assert at(2,2)<=115 and beginning(3,2)<=115
        return mode,'short right interval',None
    # From here c>b and d>a. When d<c, the left D word has exactly
    # one variation. For b<c<d it has two and the right-hand case is easier.
    assert a<b<c and d>a
    assert H2==(3 if d<c else 4)
    # Branch D(1)<=0. Combine at most two D costs with the crossing
    # loss, or use one effective D cost alone. No double counting at a tie.
    small=at(2,loss)
    if d<c:small=min(small,at(1,0,min(local,plain-early_pairs(p))))
    assert small<=115,(p,small)
    if per_block(H2,loss)<=115:return mode,'endpoint costs',None
    if k>=5 and beginning(H2,loss)<=115:return mode,'initial zeros',None
    if mode=='highR':
        assert a<b<c<min(d,e) and k==5 and H2==4 and loss==2
        assert beginning(3,2)<=115 and beginning(4,2)<=116
        assert p.index(8) in (6,7,8) and any(t[p.index(8)-5]<0 for t in T)
        return mode,'final switch',None
    assert mode=='midR' and loss==0 and H2==3
    base=at(3,0) if k==0 else beginning(3,0)
    assert 115<base<=121
    return mode,'joint inequalities',base

def tasks(p,base):
    for size in range(4):
        peak=base-2*(3-size)
        if peak<=115:continue
        for A in combinations(range(3),size):
            key=''.join(map(str,p))+'_'+''.join(map(str,A))
            yield key,A,peak
def contract(w):return (w[0]+w[1],*w[2:])
def cone(p,A):
    rows=[tuple(int(i==j) for i in range(8)) for j in range(8)]
    rows.append((0,1,-1,0,0,0,0,0))
    for i in A:
        for ep in (1,-1):
            for side in (1,-1):
                w=(-side,side,1,-1,-ep)+tuple(ep*v for v in T[i])
                for E in ((),(4,),(4,3),(4,3,0),(4,3,1),E4):
                    rows.append(tuple(v*side**len(E) for v in contract(poly(w,p,E))))
    return rows
def targets(p,w,E):
    v=poly(w,p,E)
    h=signs(p,w,E)[0]
    cum=[0]*9
    for j in sorted(range(9),key=p.__getitem__):
        cum[j]=h*v[j]
        b=contract(cum)
        if cum[j]<0 and min(b)<0:yield b
def certify(rows,b,proof):
    D,terms=proof
    assert type(D) is int and D>0
    for i,m in terms:assert type(i) is int and 0<=i<len(rows) and type(m) is int and m>0
    for j in range(8):assert b[j]*D==sum(m*rows[i][j] for i,m in terms)
def validate(p,A,peak,item,stats):
    rows=cone(p,A)
    if 'empty' in item:
        i,pr=item['empty']
        assert type(i) is int and 0<=i<=8
        certify(rows,tuple(-x for x in rows[i]),pr)
        stats['empty']+=1
        stats['identities']+=1
        return None
    for i in A:
        for ep in (-1,1):
            L,R=halves(p,T[i],ep,True)
            key=str(i)+('+' if ep==1 else '-')
            if key in item:
                E,proofs=item[key]
                assert 1<=len(E)<=4 and len(set(E))==len(E)
                assert all(type(j) is int and 0<=j<9 for j in E)
                if ep==1:assert E[0]==4
                w=sheets(p,T[i],ep)[0]
                forms=list(targets(p,w,E))
                assert len(forms)==len(proofs)
                for b,pr in zip(forms,proofs):certify(rows,b,pr)
                stats['identities']+=len(forms)
                stats['restarts']+=1
                L=min(L,len(E))
            peak-=max(0,whole(p,T[i],ep)-L-R)
    assert peak<=115,(p,A,peak)
    return peak
def verify(rows,regenerate=False):
    source=Path(__file__).with_name('multipliers.json')
    record={} if regenerate else json.loads(source.read_text())
    stats=Counter()
    types=Counter()
    results=[]
    keys=set()
    assert len(rows)==len({r[0] for r in rows})==811
    for row in rows:
        p=row[0]
        box,method,base=handle(row)
        types[box,method]+=1
        bounds=[]
        if base is not None:
            for key,A,peak in tasks(p,base):
                assert key not in keys
                keys.add(key)
                if regenerate:
                    from discover import find
                    record[key]=find(p,A,peak)
                ans=validate(p,A,peak,record[key],stats)
                if ans is not None:bounds.append(ans)
        results.append([''.join(map(str,p)),row[1],row[2],box,method,base or '',
                        len(bounds),max(bounds,default='')])
    assert set(record)==keys
    if regenerate:source.write_text(json.dumps(record,indent=1)+'\n')
    table=Path(__file__).with_name('cyclic.csv')
    output=[['powers_abcdefghi','screen','basic_J','family','method_D_positive',
             'before_active_sets','feasible_or_retained_sets','maximum_on_retained_sets']]+results
    if regenerate:
        with table.open('w',newline='')as f:csv.writer(f,lineterminator='\n').writerows(output)
    with table.open(newline='') as f:assert list(csv.reader(f))==[[str(v)for v in r] for r in output]
    print('Cyclic families',dict(Counter(x[3]for x in results)))
    for k,n in sorted(types.items()):print(*k,n)
    print('Block subsets',len(keys),dict(stats))
    return stats
