"""Tree counts and equality patterns. Python 3.10+ with assertions enabled.
All exponent indices are distinct, and exchanging two children does not change a tree.
"""
from functools import cache
from itertools import combinations,product
from collections import Counter
from math import prod
from pathlib import Path
import csv,sys

def fib(k):
    a,b=0,1
    for _ in range(k):
        a,b=b,a+b
    return a

@cache
def scores(S):
    if len(S)==1:
        return Counter({(0,0,True):1})
    result=Counter()
    # Put the least index in the first child to avoid sibling duplication.
    for i in range(1,len(S)):
        for rest in combinations(S[1:],i-1):
            A=(S[0],)+rest
            B=tuple(j for j in S if j not in A)
            cross=sum(j+1 in S and ((j in A)!=(j+1 in A))for j in S)
            peeled=any(len(C)==1 and C[0] in (S[0],S[-1])for C in (A,B))
            for (u,v,p),a in scores(A).items():
                for (x,y,q),b in scores(B).items():
                    N=cross+u+(v if len(B)==1 else u)+x+(y if len(A)==1 else x)
                    M=cross+u+x
                    result[N,M,peeled and p and q]+=a*b
    return result

def fold_order(n,peels):
    remaining=list(range(n))
    stack=[remaining.pop(0 if side=='L' else -1)for side in peels]
    return tuple(remaining+stack[::-1])

def score_labels(o,labels):
    # Orthogonal count for the nested interval case, including ray labels.
    # Each initial gap gives one pair if the two meeting rays differ.
    v=[0,0,0]
    a=b=o[0]
    left=right=labels[0]
    for e,r in zip(o[1:],labels[1:]):
        v=[0 if s==r else v[s]+v[r] for s in range(3)]
        if e==a-1:
            a,previous,left=e,left,r
        else:
            assert e==b+1
            b,previous,right=e,right,r
        if r!=previous:
            v[3-r-previous]+=1
    return v

def gap_check(o,labels):
    # Independent per-gap recurrence without using endpoint peeling.
    pieces=[]
    for j in range(len(o)-1):
        h,k=o.index(j),o.index(j+1)
        a,b=labels[h],labels[k]
        if a==b:
            pieces.append(0)
            continue
        pairs=[(a,b)]
        for x in labels[max(h,k)+1:]:
            new=[]
            for u,v in pairs:
                if x in (u,v):
                    new.append((u,v))
                else:
                    new.extend([(u,x),(x,v)])
            pairs=new
        pieces.append(len(pairs))
    return pieces

def check_table(path,data):
    if '--write' in sys.argv:
        with path.open('w',newline='')as f:csv.writer(f,lineterminator='\n').writerows(data)
    with path.open(newline='')as f:
        assert list(csv.reader(f))==[list(map(str,r)) for r in data]

def main():
    if not __debug__:
        raise RuntimeError('Run without -O')
    report=[['leaves','candidate_upper_bound','tree_count','endpoint_peeling_count']]
    for n in range(2,10):
        D=scores(tuple(range(n)))
        total=sum(D.values())
        assert total==prod(range(1,2*n-2,2))
        top=fib(n+2)-2
        assert max(x for x,y,p in D)==top
        assert all((x==top)==p for x,y,p in D)
        assert sum(count for (_,_,p),count in D.items() if p)==2**(n-2)
        for x in sorted({x for x,y,p in D},reverse=True):
            report.append([n,x,sum(count for (a,_,_),count in D.items() if a==x),
                           sum(count for (a,_,p),count in D.items() if a==x and p)])
        print(n,'leaves, tree count',total,'largest score',top,'attaining trees',2**(n-2))
    check_table(Path(__file__).with_name('tree_scores.csv'),report)
    table=[['peel_from_root','exponents_in_fold_order','rays_in_fold_order',
            'rays_in_ascending_exponent_order','bounds_by_gap','missing_A','missing_B','missing_C']]
    histogram=Counter()
    for peels in product('LR',repeat=7):
        order=fold_order(9,peels)
        # For equality the bottom two labels must differ. Renaming them A,B
        # costs a factor six. All remaining 3^7 assignments are tested.
        for tail in product(range(3),repeat=7):
            labels=(0,1)+tail
            m=score_labels(order,labels)
            score=sum(m)
            histogram[score]+=1
            if score==87:
                gaps=gap_check(order,labels)
                assert sum(gaps)==score
                table.append([''.join(peels),' '.join(map(str,order)),''.join('ABC'[i]for i in labels),
                              ''.join('ABC'[labels[order.index(j)]]for j in range(9)),
                              ' '.join(map(str,gaps)),*m])
    assert sum(histogram.values())==128*3**7 and max(histogram)==87
    assert len(table)==17 and len({r[0]for r in table[1:]})==16
    print('Normalized assignments checked',sum(histogram.values()),'maximizers',len(table)-1,
          'including six ray permutations',6*(len(table)-1))
    check_table(Path(__file__).with_name('equality_cases.csv'),table)
if __name__=='__main__':main()
