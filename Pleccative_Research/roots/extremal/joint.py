"""Shared-cut certificate. Run python joint.py to regenerate joint.json.
Python 3.10+, standard library. No sampling or floating point operations.
"""
import json
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import permutations
from pathlib import Path
import upper,grouped

LIMIT=124
RANGE=range(9)
# Leaf order from innermost to outermost. Letters are canonical ray codes.
CODES={34:'ABCABCABC',30:'ABCABCBAC',29:'ABCACBACB'}

def comb_code(tree):
    out=[]
    while not isinstance(tree,int):
        x,tree=tree
        if not isinstance(x,int):return None
        out.append(x)
    v=[tree]+out[::-1]
    if v[3]==v[1]:v[0],v[1]=v[1],v[0]
    if len(set(v[:3]))<3 or v[0]!=v[3]:return None
    return ''.join('ABC'[v[:3].index(x)] for x in v)

def switch_pairs(rows,J,fee):
    groups=defaultdict(list)
    for w in rows:
        groups[tuple(x for i,x in enumerate(w) if i not in J)].append(w)
    result=[]
    for words in groups.values():
        if len(words)==1:result.append((words[0],(),0))
        else:
            assert len(words)==2 and all(words[0][i]==-words[1][i] for i in J)
            result.append((words[0],J,fee))
    return result

def exceptional(tree,rows):
    """Two-colour block or two distinct two-colour pairs."""
    x=tree
    for i in range(5):
        assert isinstance(x[0],int)
        x=x[1]
    left,right=x
    if isinstance(left,int):
        col={right[0],*right[1]}
        assert len(col)==2 and left not in col
        return switch_pairs(rows,(6,7,8),7)
    assert len(set(left))==len(set(right))==2 and len(set(left)&set(right))==1
    return switch_pairs(rows,(5,6),6)

def linear_table(eq):
    mat=defaultdict(list)
    base=0
    for w,J,b in eq:
        mat[J].append(w)
        base+=b
    return base,[(J,upper_matrix(W),len(W)) for J,W in mat.items()]

def upper_matrix(W):
    return [[sum(s[i]!=s[j] for s in W) for i in RANGE] for j in RANGE]

def score(order,table):
    val,parts=table
    for J,E,n in parts:
        last=-1
        parity=0
        for i in order:
            if i in J:
                parity^=1
                continue
            if last>=0:
                v=E[last][i]
                val+=n-v if parity else v
            last=i
            parity=0
    return val

def blocks(code):
    """Use positions a,b,c,d,e, then four tail letters, in fold order."""
    assert code in CODES.values()
    tree='ABC'.index(code[0])+1
    for x in code[1:]:tree=(tree,'ABC'.index(x)+1)
    tails=defaultdict(list)
    for w,_,ok in upper.expand(tree):
        if ok:
            s=tuple(t*w[2] for t in w)
            tails[s[5:]].append(s)
    outer={(-1,1,1,-1,1),(1,-1,1,-1,1),(1,-1,1,1,-1)}
    extra={(-1,1,1,-1,-1),(1,-1,1,-1,-1)} if code[4]=='B' else {(1,-1,1,1,1)}
    eq=[]
    used=set()
    for k,v in tails.items():
        if len(v)<4:continue
        m=tuple(-t for t in k)
        assert {s[:5] for s in v}==outer|extra and {s[:5] for s in tails[m]}==outer
        assert not used.intersection({k,m})
        used.update({k,m})
        for w in (v[0],tails[m][0]):eq.append((w,(0,1,3,4),8))
    assert len(used)==6
    triples=0
    for k,v in tails.items():
        if k in used:continue
        if len(v)==3:
            assert {s[:4] for s in v}=={(-1,1,1,-1),(1,-1,1,-1),(1,-1,1,1)}
            assert len({s[4] for s in v})==1
            eq.append((v[0],(0,1,3),5))
            triples+=1
        elif len(v)==2:
            assert v[0][2:]==v[1][2:]
            eq.append((v[0],(0,1),4))
        else:
            assert len(v)==1
            eq.append((v[0],(),0))
    return linear_table(eq),triples,[w for w,J,b in eq if len(J)==2]

def comb_scores(code):
    table,n3,pairs=blocks(code)
    hist=Counter()
    example={}
    for order in permutations(RANGE):
        a,b,c,d=(order.index(i) for i in range(4))
        if a>b:continue
        G=2 if c>b else 1
        if code[4]=='C':H=2
        elif c<b:H=5
        elif c>d:H=3
        else:H=4
        result=score(order,table)+3*(2*G+H)+n3*G
        # The two final polynomials in an opposite-tail block sum to
        # twice the differentiated c term. A negative sum precludes
        # simultaneous maximal variation gain at the cherry crossing.
        if b<c<d and order.index(4)<c:result-=3
        for w in pairs:
            # Variation parity of the remaining seven-term polynomial
            # follows just from its first and last nonzero coefficients.
            lo=next(i for i in order if i>=2)
            hi=next(i for i in reversed(order) if i>=2)
            def after(i):
                return -w[i] if a<order.index(i)<b else w[i]
            def before(i):
                return -1 if i<2 else w[i]
            if (after(lo)!=after(hi)) != (before(order[0])!=before(order[-1])):
                result-=1
        hist[result]+=1
        example.setdefault(result,order)
    assert sum(hist.values())==181440 and max(hist)<=LIMIT
    return dict(peak=max(hist),order=example[max(hist)],histogram=dict(sorted(hist.items())))

def analyze(t,rows,combs):
    choices=sorted(grouped.local_choices(t),key=len,reverse=True)
    code=comb_code(t)
    tables=[]
    for ch in choices:
        eq=[(w,J,{0:0,2:4,3:7}[len(J)]) for J,W in grouped.plan(rows,ch).items() for w in W]
        tables.append(linear_table(eq))
    E=upper_matrix(rows)
    result=Counter()
    @lru_cache(None)
    def best(i,mask):
        if not mask:return 0
        return max(E[i][j]+best(j,mask^(1<<j)) for j in RANGE if mask>>j&1)
    raw=max(best(i,511^(1<<i)) for i in RANGE)
    def walk(p,mask,v):
        i=p[-1]
        if v+best(i,mask)<=LIMIT:return
        if mask==0:
            if p[0]>p[-1]:return
            result['orders']+=1
            s=score(p,tables[0])
            if s<=LIMIT:result['first']+=1
            elif any(score(p,q)<=LIMIT for q in tables[1:]):
                result['other']+=1
            else:
                assert code==CODES.get(len(rows)) and code in combs,(t,code,p,s)
                result['joint']+=1
            return
        bits=mask
        while bits:
            step=bits&-bits
            j=step.bit_length()-1
            walk(p+[j],mask^step,v+E[i][j])
            bits^=step
    if raw>LIMIT:
        if not tables:tables=[linear_table(exceptional(t,rows))]
        for i in RANGE:walk([i],511^(1<<i),0)
    best.cache_clear()
    return raw,result

def compute():
    combs={code:comb_scores(code) for code in CODES.values()}
    stats={}
    cache={}
    count=0
    for tree in grouped.shapes():
        count+=1
        words=[s for s,_,ok in upper.expand(tree) if ok]
        n=len(words)
        if n<20:continue
        rec=stats.setdefault(n,dict(trees=0,raw=0,selected=0,orders=0,first=0,other=0,joint=0))
        rec['trees']+=1
        # Two trees can share the complete sign list. Include the geometry
        # of the available local choices in the cache key as well.
        ch=tuple(grouped.local_choices(tree))
        key=(tuple(sorted(words)),ch,comb_code(tree)) if ch else tree
        if key not in cache:cache[key]=analyze(tree,words,combs)
        raw,counts=cache[key]
        rec['raw']=max(rec['raw'],raw)
        rec['selected']+=int(raw>LIMIT)
        for k,v in counts.items():rec[k]+=v
    assert count==232947
    hist=json.loads(Path(__file__).with_name('upper.json').read_text())[-1]['frequencies']
    assert {int(k):v for k,v in hist.items() if int(k)>=20}=={k:v['trees'] for k,v in stats.items()}
    assert all(x['orders']==x['first']+x['other']+x['joint'] for x in stats.values())
    return dict(bound=LIMIT,summary=dict(sorted(stats.items())),combs=combs)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    print(json.dumps(compute(),indent=2))
