"""Exhaustive physical replay, all intervals and minimum cuts for small alphabets."""
from itertools import product
import counts
from words import op,O
def brute(w):
    n=len(w)
    # Each interval is evaluated directly on rays and by its signed coordinate.
    ok=[[True]*(n+1) for _ in range(n+1)]
    for l in range(n):
        point=O
        s=0
        active=prev=None
        for j in range(l,n):
            r,a=w[j]
            point=op(point,w[j])
            if active!=r:
                prev,active=active,r
                s=-s
            s+=a
            guess=(active,s) if s>0 else ((prev,-s) if s<0 else O)
            ok[l][j+1]=(point==guess)
    prefix=all(ok[0])
    # ok[l][r] will now denote success on every subinterval of [l,r).
    opt=[0]+[n+1]*n
    for r in range(1,n+1):
        for l in reversed(range(r)):
            ok[l][r] &= ok[l+1][r] and ok[l][r-1]
            if ok[l][r]:
                opt[r]=min(opt[r],opt[l]+1)
    return prefix,ok[0][n],opt[n]

def run(M,n):
    counts.M,counts.n=M,n
    p=counts.prefix()
    q=counts.word_counts(False)
    h=counts.word_counts(True)
    total=0
    for k in range(n+1):
        vals=[0,0,0]
        for w in product(list(product(range(3),range(1,M+1))),repeat=k):
            for i,b in enumerate(brute(w)):vals[i]+=b
            total+=1
        assert vals==[p[k],q[k],h[k]]
    print("M, maximum length, words including empty",M,n,total)
    return total
if __name__=="__main__":
    assert __debug__
    print("Total words",sum(run(*v) for v in [(1,7),(2,6),(3,5),(4,4)]))
