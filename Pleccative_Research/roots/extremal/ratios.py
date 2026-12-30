"""Check necessary first-derivative conditions and rational first-crossing tests.
The rows certify local signs of the bounding chains only. They do not count roots.
"""
from pathlib import Path
from fractions import Fraction as Q
from math import prod
from collections import Counter
import csv,io

TAILS=((1,-1,1,1),(1,-1,1,-1),(1,-1,-1,1))

def signs(p,x):
    # At r=1 the initial pair has weights 1,1. Since x>d, the plus
    # chain uses -e and the extended minus chain uses +e.
    assert x>Q(1,2**18)
    count=0
    for tail in TAILS:
        for sigma in (1,-1):
            for side in (-1,1):
                w=[side,-side,x,-Q(1,2**18),-sigma*Q(1,2**20)]
                w.extend(Q(sigma*y,2**30) for y in tail)
                for ops in ((4,3,0,1),(4,3,1,0)):
                    for k in range(5):
                        value=sum(w[i]*prod(p[i]-p[j] for j in ops[:k]) for i in range(9))
                        assert value*(-side)**k>0
                        count+=1
    return count

def csv_text():
    path=Path(__file__).with_name('refined.csv')
    rows=list(csv.DictReader(io.StringIO(path.read_text())))
    buf=io.StringIO()
    out=csv.writer(buf,lineterminator='\n')
    out.writerow(list('abcdefghi')+['initial_bound','bound','k_over_1024_numerator','checked_signs'])
    stats=Counter()
    for line in rows:
        v=int(line['refined'])
        if v<=120:continue
        p=tuple(int(line[i]) for i in 'abcdefghi')
        a,b,c,d,e=p[:5]
        s,q=b-a,c-b
        A,B,C=[(j-d)*(j-e) for j in (a,b,c)]
        M=abs(B-A)
        if a==6:
            assert (a,b,c)==(6,7,8) and {d,e}=={1,2} and v==122
            assert (A,B,C,M)==(20,30,42,10)
            assert Q(M,C)==Q(5,21)
            assert 6*Q(5,21)>1 and 7*Q(5,21)-1==Q(2,3)
            assert Q(256,729)<Q(2,3)
            out.writerow(p+(v,120,'',0))
            stats[120]+=1
            continue
        for k in range(1,1025):
            x=Q(k,1024)
            if (C*x>M and x**s*(s+q)**(s+q)<s**s*q**q
                and (s+q)*C*x<s*B and q*C*x<s*A and (c-e)*x<s):
                break
        else:raise AssertionError(p)
        count=signs(p,x)
        assert count==120
        out.writerow(p+(v,v,k,count))
        stats[v]+=1
    assert stats=={120:5,121:20,122:19}
    return buf.getvalue()

if __name__=='__main__':
    if not __debug__:raise RuntimeError("Enable Python assertions")
    print(csv_text(),end='')
