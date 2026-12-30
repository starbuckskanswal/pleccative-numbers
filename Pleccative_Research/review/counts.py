"""Independent probability check. Counts by distance from the low end
of a running interval, with optional resets when the next step fails.
"""
from collections import Counter
from fractions import Fraction as Q
import csv
from pathlib import Path

M=16
n=48
def word_counts(reset):
    # Width w of the walk's range and current position i measured from
    # its trailing end in the direction of its most recent increment.
    rows=[[1]]
    answers=[1]
    cuts=[0]
    for k in range(1,n+1):
        new=[[0]*(w+1) for w in range(k*M+1)]
        more=[0]*(k*M+2)
        failed=0
        for w,row in enumerate(rows):
            delta=[0]*(w+2)
            total=sum(row)
            if not total: continue
            failed+=(total-row[-1])*M
            for i,s in enumerate(row):
                # A turn reflects i to w-i. Two choices only at the leading end.
                z=s+row[w-i]*(1+(i==0))
                if z:
                    delta[i+1]+=z
                    delta[min(w,i+M)+1]-=z
                    if i+M>w:
                        more[w+1]+=z
                        more[i+M+1]-=z
            z=0
            for i in range(1,w+1):
                z+=delta[i]
                new[w][i]=z
        z=0
        for w in range(1,len(new)):
            z+=more[w]
            new[w][w]+=z
            if reset and w<=M:
                new[w][w]+=failed//M
        rows=new
        answers.append(sum(map(sum,rows)))
        if reset:
            assert answers[-1]==(3*M)**k
            cuts.append(cuts[-1]*3*M+failed)
            answers[-1]+=cuts[-1]
        else:
            assert answers[-1]+failed==answers[-2]*3*M
    if reset: answers[0]=0
    return answers

def prefix():
    # Retain physical radius and whether the physical ray is the current ray.
    state=Counter({(0,True):1})
    out=[1]
    for k in range(128):
        nxt=Counter()
        for (r,on),mult in state.items():
            for a in range(1,M+1):
                nxt[(r+a,True)]+=mult
                nxt[(abs(r-a),a>=r)]+=mult*(2 if on else 1)
        state=nxt
        out.append(sum(state.values()))
    return out

if __name__=="__main__":
    assert __debug__
    p=prefix()
    q=word_counts(False)
    blocks=word_counts(True)
    print("n, prefix probability, all-interval probability, mean minimum block count")
    for k in (4,8,16,24,32,48):
        print(k,*[v[k]/(3*M)**k for v in (p,q,blocks)])
    qs=[Q(v,(3*M)**k) for k,v in enumerate(q)]
    total=sum(qs[1:])
    lo,hi=(1-qs[-1])/total,1/total
    print("Bounds (rounded)",float(lo),float(hi))
    assert Q("0.15087752")<lo<hi<Q("0.15087786")
    src=Path(__file__).resolve().parents[1]/"weighted"/"counts.csv"
    if src.is_file():
        with src.open(encoding="utf-8-sig") as f:
            rows=list(csv.reader(f))[1:]
        assert len(rows)==129
        for k,row in enumerate(rows):
            assert list(map(int,row[:4]))==[M,k,(3*M)**k,p[k]]
            assert row[4:]==([str(q[k]),str(blocks[k])] if k<=n else ["",""])
        print("Every count in all 129 rows of counts.csv agrees.")
