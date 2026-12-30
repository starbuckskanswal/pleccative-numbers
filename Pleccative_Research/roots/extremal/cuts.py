"""Exhaust local sign possibilities in the shared-cut proof.
Signs at a zero are one-sided polynomial limits, not zero entries.
"""
from itertools import product
S=(-1,1)
def V(seq):
    return sum(i!=j for i,j in zip(seq,seq[1:]))

def verify():
    # At the pair crossing the first and last entries agree after the
    # zero-endpoint convention in the proof. Check the sharp parity cap.
    for n in (2,3,4):
        maximum=-100
        for z in product(S,repeat=2*n):
            left=z[:n+1]
            right=(left[0],)+z[n+1:]+(left[-1],)
            jump=V(right)-V(left)
            maximum=max(maximum,jump)
            if n==4 and left[-1]==-1 and right[1]<=left[1]:
                assert jump<=3
        assert maximum==n-n%2
    # At the trinomial cut the two polynomial values are interchanged
    # and negated. The two first derivatives jump in the same direction.
    peak=-100
    count=0
    for a,b,l,r,u,v,h,k in product(S,repeat=8):
        if (r-l)*(v-u)<0:continue
        value=V((-b,r,h))-V((a,l,h))+V((-a,v,k))-V((b,u,k))
        peak=max(peak,value)
        assert value<=2
        count+=1
    assert peak==2 and count==224
    # Check the optional reassignment when a first entry is zero.
    # On the left it has opposite sign to the next entry, on the
    # right it has the same sign. For a zero pair we may choose the
    # left sign freely and use either the same or its negative at right.
    for l,r,relation in product(S,repeat=3):
        old=V((r,r))-V((-l,l))
        assert max(V((relation*t,r))-V((t,l)) for t in S)>=old+1
    print('Verified the 224 local sign configurations, endpoint rule and crossing parity.')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run with assertions enabled')
    verify()
