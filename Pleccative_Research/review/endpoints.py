"""Enumerate endpoint folds using ordered ray lists. Check every supplied bracket."""
import csv
from itertools import product
from fractions import Fraction as Q
from pathlib import Path
from collections import defaultdict,Counter

root=Path(__file__).resolve().parents[1]/"roots"/"dominance"

def insert(chain,r,left):
    out=[chain[0]]
    for s in chain[1:]:
        if r!=s and r!=out[-1]:
            out.append(r)
        out.append(s)
    if left and out[0]!=r: out.insert(0,r)
    if not left and out[-1]!=r: out.append(r)
    return "".join(out)

def search():
    high={}
    scores=Counter()
    def descend(code,labels,indices,chain):
        if len(indices)==9:
            scores[len(chain)-1]+=1
            if len(chain)==88:
                high[code,labels]=indices
            return
        for side,j in (("L",min(indices)-1),("R",max(indices)+1)):
            if 0<=j<=8:
                for r in "ABC":
                    descend(side+code,labels+r,indices+(j,),insert(chain,r,side=="L"))
    for start in range(8):
        descend("","AB",(start,start+1),"AB")
    print("Assignments, maximum, number attaining it:",sum(scores.values()),max(scores),len(high))
    assert sum(scores.values())==279936 and max(scores)==87 and len(high)==scores[87]==16
    return high

def readcsv(name):
    with (root/name).open(encoding="utf-8-sig") as f:return list(csv.DictReader(f))

def fold(t,weights,labels,order):
    a=[Q(0)]*3
    for s,j in zip(labels,order):
        a["ABC".index(s)]+=weights[j]*t**j
        i=max(range(3),key=a.__getitem__)
        m=a[i]-max(a[k] for k in range(3) if k!=i)
        a=[Q(0)]*3
        a[i]=m
    assert max(a)>0
    return a.index(max(a))

def validate(high):
    boxes=defaultdict(list)
    for row in readcsv("root_brackets.csv"):
        s=Q(2)**int(row["binary_shift"])
        boxes[row["case"]].append(tuple(s*int(row[j+"_integer"]) for j in ("left","right")))
    count=0
    for row in readcsv("weights.csv"):
        code=row["case"]
        labels=row["labels"]
        order=tuple(map(int,row["order"].split()))
        assert high.pop((code,labels))==order
        b=list(map(int,row["exponents_b_in_power_order"].split()))
        weights=[Q(1,2**j) for j in b]
        for i in range(8):
            for target,k in ((i,-1),(i+1,1)):
                t=Q(2)**(b[i+1]-b[i]+k)
                lengths=[w*t**j for j,w in enumerate(weights)]
                assert 2*lengths[target]>sum(lengths)
        iv=sorted(boxes.pop(code))
        assert len(iv)==87
        last=0
        for a,c in iv:
            assert last<a<c
            assert fold(a,weights,labels,order)!=fold(c,weights,labels,order)
            count+=1
            last=c
    assert not high and not boxes and count==1392
    print("Strict dominance comparisons",16*16,"disjoint brackets",count,"rational endpoint evaluations",2*count)
if __name__=="__main__":
    assert __debug__
    validate(search())
