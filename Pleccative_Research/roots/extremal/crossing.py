"""Common coefficient certificate. Run python crossing.py to regenerate crossing.json.
Python 3.10+, standard library. No sampling or floating point operations.
"""
import json
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import permutations
from pathlib import Path
import upper,grouped

from joint import comb_code, switch_pairs, linear_table, upper_matrix, score
LIMIT=120
RANGE=range(9)
CODES={34:'ABCABCABC',30:'ABCABCBAC',29:'ABCACBACB',31:'ABCABCACB',27:'ABCACBCAB'}

def exceptional(tree,rows):
    """Two-colour block or two pairs spanning three rays."""
    x=tree
    for i in range(5):
        assert isinstance(x[0],int)
        x=x[1]
    left,right=x
    if isinstance(left,int):
        col={right[0],*right[1]}
        assert len(col)==2 and left not in col
        return switch_pairs(rows,(6,7,8),7)
    assert len(set(left)|set(right))==3
    return switch_pairs(rows,(5,6) if len(set(left))==2 else (7,8),6)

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
    assert len(used)==(4 if code=="ABCABCACB" else 6)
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
    return prepare(eq),triples,len(used)//2

def prepare(eq):
    return linear_table(eq),[(w,J) for w,J,b in eq if b==4]

def adjusted(order,plan,offset=0,prune=False):
    table,pairs=plan
    v=score(order,table)+offset
    if prune and v<=LIMIT:return v
    for w,J in pairs:
        i=0
        while order[i] in J:i+=1
        j=8
        while order[j] in J:j-=1
        after=w[order[i]]*w[order[j]]*(-1)**(i+8-j)
        before=(-1 if order[0] in J else w[order[0]])*(-1 if order[8] in J else w[order[8]])
        v-=int(before!=after)
    return v

def loss(p):
    a,b,c,d,e=p[:5]
    assert a<b
    if c<b:return 0
    A,B,C=[(x-d)*(x-e) for x in (a,b,c)]
    s,q,M=b-a,c-b,abs(A-B)
    if min(A,B,C)<0:return 2
    if M**s*(s+q)**(s+q)>C**s*s**s*q**q:return 2
    if (s+q)*M>s*B or q*M>s*A:return 2
    return 0

def combined(p,order,plan,code):
    eq,n3,nblocks=plan
    a,b,c,d=p[:4]
    G=2 if c>b else 1
    H=2 if code[4]=='C' else (5 if c<b else (3 if c>d else 4))
    return adjusted(order,eq,nblocks*(2*G+H-loss(p))+n3*G)

def comb_scores(code):
    plan=blocks(code)
    hist=Counter()
    example={}
    for order in permutations(RANGE):
        if order.index(0)>order.index(1):continue
        p=tuple(order.index(i) for i in RANGE)
        result=combined(p,order,plan,code)
        hist[result]+=1
        example.setdefault(result,order)
    assert sum(hist.values())==181440 and max(hist)<=(122 if code=='ABCABCABC' else LIMIT)
    return dict(peak=max(hist),order=example[max(hist)],histogram=dict(sorted(hist.items())))

def analyze(t,rows,combs):
    choices=sorted(grouped.local_choices(t),key=len,reverse=True)
    code=comb_code(t)
    tables=[]
    for ch in choices:
        eq=[(w,J,{0:0,2:4,3:7}[len(J)]) for J,W in grouped.plan(rows,ch).items() for w in W]
        tables.append(prepare(eq))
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
            s=adjusted(p,tables[0],prune=True)
            if s<=LIMIT:result['first']+=1
            elif any(adjusted(p,q,prune=True)<=LIMIT for q in tables[1:]):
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
        if not tables:tables=[prepare(exceptional(t,rows))]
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
        if n<19:continue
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
    assert {int(k):v for k,v in hist.items() if int(k)>=19}=={k:v['trees'] for k,v in stats.items()}
    assert all(x['orders']==x['first']+x['other']+x['joint'] for x in stats.values())
    return dict(bound=122,cutoff=LIMIT,summary=dict(sorted(stats.items())),combs=combs)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    print(json.dumps(compute(),indent=2))
