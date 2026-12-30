"""Cross-checks with a different representation and targeted negative controls."""
from collections import Counter
from itertools import product
from pathlib import Path
import json
import numpy as np
import flat, outside

def raw(log):
    hist=flat.raw()
    other=Counter()
    trees=Counter()
    for line in log.splitlines():
        if line[0].isdigit():
            n,k,high,rest,peak,score=map(int,line.split())
            trees[n]+=k
            other[n]+=high
    paths=np.array([p for p in flat.permutations(range(9)) if p[0]<p[-1]],dtype=np.int16)
    for name in ('ABCABCABA','ABCABACBA','ABCABCACB','ABCABCBAC','ABCACBACB','ABCACBCAB','ABCABCABC'):
        t=name[0]
        for c in name[1:]:t='('+t+c+')'
        W=outside.accepted(outside.parse(t))
        n=len(W)
        D=np.array([[sum(((w>>i)^(w>>j))&1 for w in W) for j in range(9)]for i in range(9)])
        totals=D[paths[:,:-1],paths[:,1:]].sum(axis=1)
        other[n]+=6*int((totals>115).sum())
        trees[n]+=6
    assert set(hist)==set(trees)
    for n,t in hist.items():assert t['high']==other[n] and t['trees']==trees[n]
    print('Flat truth tables agree with every raw total by word count.',sum(other.values()))

def signs():
    # At a g crossing the first values exchange and negate. For an exact
    # zero, the one-sided signs are the negative/positive of the next sign.
    def v(a,b,c):return (a!=b)+(b!=c)
    hist=Counter()
    for s,t in product((-1,0,1),repeat=2):
        for a,b,f,g,x,y in product((-1,1),repeat=6):
            if (a-f)*(b-g)<0:continue
            old=v(s or -a,a,x)+v(t or -b,b,y)
            new=v(-t or f,f,x)+v(-s or g,g,y)
            jump=new-old+int(not(s and t))
            assert jump<=2
            hist[jump]+=1
    assert sum(hist.values())==504 and max(hist)==2
    print('Simultaneous g switches, all sign states',sum(hist.values()),'maximum',max(hist))
    count=0
    for s,u in product((-1,1),repeat=2):
        for l in product((-1,1),repeat=3):
            for r in product((-1,1),repeat=3):
                if l[0]<r[0]:continue
                V=lambda w:sum(x!=y for x,y in zip(w,w[1:]))
                delta=V((s,*r,u))-V((s,*l,u))
                assert delta%2==0 and delta<=4
                if delta==4:assert s==u==1 and l==(1,1,1) and r==(-1,1,-1)
                if l[1]==r[1]==-1 and l[2]>=r[2]:assert delta<=0
                count+=1
    print('Adjusted four-step crossing states',count)

def identities():
    # Reconstruct in exponent space. The usual checker works in leaf space.
    source=json.loads(Path(__file__).with_name('multipliers.json').read_text())
    n=0
    def same(t,proof):
        nonlocal n
        D,terms=proof
        assert D>0 and all(m>0 for j,m in terms)
        rhs=[0]*8
        for j,m in terms:
            for h in range(8):rhs[h]+=m*rows[j][h]
        assert [D*x for x in t]==rhs
        n+=1
    for k,info in source.items():
        powers,A=k.split('_')
        p=list(map(int,powers))
        labels=[p.index(j) for j in range(9)]
        rows=[[int(i==j)for j in range(8)]for i in range(8)]+[[0,1,-1,0,0,0,0,0]]
        def vector(word,E):
            v=[1 if word[i]=='+' else -1 for i in labels]
            for u in E:
                for j in range(9):v[j]*=j-p[u]
            return v
        def coord(v):
            z=[0]*8
            for d,x in enumerate(v):z[max(0,labels[d]-1)]+=x
            return z
        def tail(i,ep):
            t=['+--+','+-+-','+-++'][int(i)]
            return t if ep=='+' else t.translate(str.maketrans('+-','-+'))
        for i in A:
            for ep in '+-':
                for pair in ('-+','+-'):
                    w=pair+'+-'+('-'if ep=='+' else '+')+tail(i,ep)
                    for op in ('','4','43','430','431','4301'):
                        v=coord(vector(w,map(int,op)))
                        rows.append([-x for x in v] if pair=='+-' and len(op)%2 else v)
        if 'empty' in info:
            i,pr=info['empty']
            same([-x for x in rows[i]],pr)
            continue
        for key,(E,proofs) in info.items():
            w='-++-+'+tail(*key)
            v=vector(w,E)
            if next(x for x in v if x)<0:v=[-x for x in v]
            it=iter(proofs)
            for d,a in enumerate(v):
                if a>=0:continue
                b=coord(v[:d+1])
                if min(b)<0:same(b,next(it))
            assert next(it,None) is None
    assert n==776
    print('Independently reconstructed integer identities',n)
    import scalar
    for key,item in source.items():
        if 'empty' not in item:continue
        i,pr=item['empty']
        pr[1][0][1]+=1
        p,A=key.split('_')
        try:scalar.validate(tuple(map(int,p)),tuple(map(int,A)),116,item,Counter())
        except AssertionError:
            print('Altered multiplier rejected as required.')
            break
        raise AssertionError("Negative control failed")
    else:raise AssertionError("Missing negative control")
