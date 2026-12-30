"""Local obstructions and reproducible tests on independent pseudorandom words."""
import csv
import itertools
import random
import sys
from fractions import Fraction as F

def local_events():
    # The ray tests are separate from the length tests because the draws are independent.
    def rainbow_count(d):
        return sum(all(len(set(row[i:i+3]))==3 for i in range(d-2))
                   for row in itertools.product('ABC',repeat=d))
    a=range(1,17)
    p3=F(rainbow_count(3),3**3)*F(sum(x>y for x,y in itertools.product(a,repeat=2)),16**2)
    p6=F(rainbow_count(6),3**6)*F(sum(y>x+z for x,y,z in itertools.product(a,repeat=3)),16**3)
    assert p3==F(5,48) and p6==F(35,31104)
    return p3,p6

def trial(n,rng):
    # End-of-run tests for one prefix stream, all intervals, and greedy splitting.
    current=prev=-1
    eps=-1
    Z=0
    low=high=0
    passed=True
    count=1
    for _ in range(n):
        s=rng.randrange(3)
        a=rng.randrange(1,17)
        if current!=s:
            if prev!=-1 and prev!=s:
                if eps*Z<0:passed=False
                if (eps>0 and Z<high)or (eps<0 and Z>low):
                    count+=1
                    high=low=Z
            prev,current=current,s
            eps=-eps
        Z+=eps*a
        low=min(low,Z)
        high=max(high,Z)
    return passed,count

def generate(target):
    local_events()
    result=csv.writer(target,lineterminator='\n')
    result.writerow(['steps','seed','trials','prefix_accepted','all_intervals_accepted','sum_blocks'])
    for n in [8,16,32,64,128,256,512]:
        seed=912400+n
        rng=random.Random(seed)
        p=allok=blocks=0
        for j in range(2000):
            accepted,count=trial(n,rng)
            p+=int(accepted)
            allok+=int(count==1)
            blocks+=count
        result.writerow([n,seed,2000,p,allok,blocks])
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    generate(sys.stdout)
