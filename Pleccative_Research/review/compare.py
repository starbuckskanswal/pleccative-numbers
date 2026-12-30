"""Compare the fresh solver with the archived enumeration, including root sets.
This file deliberately calls both methods. The fresh census.py runs independently.
"""
from pathlib import Path
from fractions import Fraction as F
import sys
import json
from collections import Counter
import census

def check():
    pos,boxes=census.signs()
    ordered=census.census(pos,True)
    free=census.census(pos,False)
    base=Path(__file__).resolve().parents[1]/"roots"/"census"
    sys.path.append(str(base))
    import solver
    o=json.loads((base/"octic.json").read_text(encoding="utf-8"))
    assert tuple(o["weights"])==census.W
    assert o["tags"]==[j%3 for j in range(9)]
    assert ordered==Counter(sum(1<<j for j in row) for row in o["tree_hits"])
    jobs=solver.candidates(census.W)
    assert len(jobs)==len(boxes)==len(o["candidates"])
    records=[0]*2027025
    for j,((l,h,_),(a,b,_,low,high,E,d),data) in enumerate(zip(boxes,jobs,o["candidates"])):
        assert a<=F(h,census.DEN) and F(l,census.DEN)<=b
        ids=solver.tree_ids((tuple(zip(o["tags"],low)),E))
        bit=1<<j
        n=0
        for k in ids:
            assert not records[k]&bit
            records[k]|=bit
            n+=1
        assert n==data["free"]
        assert sum(count for group,count in ordered.items() if bit&group)==data["ordered"]
    assert Counter(records)==free
    print("Every root set and its multiplicity agree for both ordering conventions.")
    print("Distinct sets",len(ordered),len(free))
    assert (len(ordered),len(free))==(334,135853)
if __name__=="__main__":
    assert __debug__
    check()
