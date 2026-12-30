"""Recompute the finite census. Run without -O to preserve assertions."""
from solver import *
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from array import array
from pathlib import Path
import json, argparse, time
from hashlib import sha256

def work(job):
    lab,low,high,E=job
    L=tuple(zip(lab,low))
    H=tuple(zip(lab,high))
    hits=array('I',tree_ids((L,E)))
    check=spectrum(H)
    assert sum(check.values())==size((1<<len(lab))-1)
    assert len(hits)==sum(z for (i,v),z in check.items() if v<=E)
    ordhits=[]
    for j,t in enumerate(ordered(0,len(lab))):
        if evaltree(t,L)[1]<=E:
            ordhits.append(j)
    assert len(ordhits)<=len(hits)
    return hits,ordhits

def gapdata(w,c):
    pools=[sp.Poly(sum(a*T**j for j,a in enumerate(w) if c[j]==k),T) for k in range(3)]
    diffs=[a-b for a,b in itertools.combinations(pools,2) if a!=b]
    P=signed_forms(w)
    gcds=[p.gcd(d).degree() for p in P for d in diffs]
    events=[]
    for (lo,hi),roots in sp.intervals(diffs,strict=True,inf=0,eps=sp.Rational(1,10**22)):
        if hi==0:continue
        a,b=Fraction(lo),Fraction(hi)
        l,h,e,D=terms(w,a,b)
        v=[sum(x for i,x in zip(c,l) if i==j) for j in range(3)]
        v.sort()
        upper=(v[2]-v[1]<=e)
        assert v[2]-v[0]>3*e and min(v[2]-v[1],v[1]-v[0])<=e, "Need a tighter isolator or a triple-tie rule"
        # The octic has no triple ties. Enclose all pairwise differences.
        assert max(v[2]-v[1],v[1]-v[0])>3*e
        assert len(roots)==1 and list(roots.values())==[1]
        gap=min(x for i,x in spectrum(tuple(zip(c,l))))
        events.append(dict(L=str(a),H=str(b),x=float(a),kind='zero' if upper else 'corner',
                       pair=list(itertools.combinations(range(3),2))[next(iter(roots))],
                       gap_lo=str(Fraction(max(gap-e,0),D)),gap_hi=str(Fraction(gap+e,D)),
                       min_radius=gap/D))
    return events,Counter(gcds)

def run(w,c,jobs=1):
    assert len(w)==len(c) and 2<=len(w)<=9 and set(c)<={0,1,2}
    n=len(w)
    trees=list(ordered(0,n))
    boxes=candidates(w)
    h=(1<<n)-1
    freq=array('H',[0])*size(h)
    ordsets=[[] for t in trees]
    rows=[]
    args=[(c,l,u,e) for a,b,which,l,u,e,D in boxes]
    executor=ProcessPoolExecutor(jobs) if jobs>1 else None
    try:
        results=map(work,args) if executor is None else executor.map(work,args)
        for j,(ranks,order) in enumerate(results):
            a,b,which,low,high,e,D=boxes[j]
            for rank in ranks: freq[rank]+=1
            for x in order: ordsets[x].append(j)
            rows.append(dict(L=str(a),H=str(b),x=float(a),forms=which,
                             free=len(ranks),ordered=len(order)))
    finally:
        if executor: executor.shutdown()
    def example(idx):
        t=unrank(h,idx)
        loc=[]
        for j,(a,b,which,l,u,e,D) in enumerate(boxes):
            if evaltree(t,tuple(zip(c,u)))[1]<=e:loc.append(j)
        assert len(loc)==freq[idx]
        return dict(index=idx,tree=t,ids=loc)
    assert sum(freq)==sum(x["free"] for x in rows)
    assert sum(map(len,ordsets))==sum(x['ordered'] for x in rows)
    stats=dict(free=sorted(Counter(freq).items()),ordered=sorted(Counter(map(len,ordsets)).items()),
        incidences=sum(freq),ordered_incidences=sum(map(len,ordsets)),
        distinct=sum(x['free']>0 for x in rows),ordered_distinct=sum(x['ordered']>0 for x in rows))
    return dict(weights=w,tags=c,stats=stats,candidates=rows,trees=trees,tree_hits=ordsets,
        min_example=example(freq.index(min(freq))),max_example=example(freq.index(max(freq))),
        histogram_check=sha256(b''.join(i.to_bytes(2,'little') for i in freq)).hexdigest())

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--jobs',type=int,default=1)
    ap.add_argument('--out',type=Path,default=Path('octic.json'))
    ap.add_argument('--weights',default=','.join(map(str,W)))
    ap.add_argument('--rays',default='012012012',help='coefficients in ascending order, 0 positive, 1 pleccative, 2 negative')
    ap.add_argument('--input',type=int,choices=[0,1,2],default=0)
    opt=ap.parse_args()
    w=tuple(map(int,opt.weights.split(',')))
    c=tags(tuple(map(int,opt.rays)),opt.input)
    t=time.perf_counter()
    v=run(w,c,opt.jobs)
    if w==W and c==C:
        v['events'],v['gcd_degrees']=gapdata(w,c)
        assert v['gcd_degrees']=={0:768}
    opt.out.write_text(json.dumps(v,separators=(',',':'))+'\n',encoding="utf-8")
    print(v['stats'],v['min_example'],v['max_example'],round(time.perf_counter()-t,2))
    for row in v.get('events',[]): print(row['kind'],row['x'],row['min_radius'])

if __name__=='__main__': main()
