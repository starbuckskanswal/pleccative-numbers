"""Rational enclosure proof for all consecutive ratios in [4.1,4.3].
No evaluations at sampled coefficient vectors occur here.
"""
from fractions import Fraction as Q
from itertools import product

A,B=Q(41,10),Q(43,10)

def tail(x):
    v=x/A**3
    m=x**3/A**3/(1-v)
    return m,m*(3+v/(1-v))

def main():
    if not __debug__:raise RuntimeError("Assertions are required")
    assert Q(1,2)+Q(5,4)/A+tail(Q(1,2))[0]+tail(Q(1))[0]<1
    assert (Q(48,100)**2)*B<1
    assert 1-2*Q(48,100)-Q(48,100)**2/B+2*tail(Q(1,2))[0]<0
    N=512
    tests=active=0
    margins=[]
    for j in range(N):
        l,h=Q(j,N),Q(j+1,N)
        for s in (-1,1,0):
            if s:
                r=1/(B*h)
                if r>h:continue
                t=min(h,1/(A*l)) if l else h
                if r>t:continue
            else:r=t=Q(0)
            x,w=tail(t)
            y,z=tail(h)
            for i,k in product((-1,0,1) if s else (0,),(-1,0,1)):
                tests+=1
                ul,uh=sorted((s*r,s*t))
                dl,dh=sorted((i*r*r/B,i*t*t/A))
                el,eh=sorted((k*l*l/B,k*h*h/A))
                Y=x*(i!=0)+y*(k!=0)
                Z=w*(i!=0)+z*(k!=0)
                if 1-h+ul+dl+el>Y or 1-l+uh+dh+eh< -Y:continue
                active+=1
                margin=l+ul+2*dl-2*eh-Z
                assert margin>Q(7,50),(j,s,i,k,margin)
                margins.append(margin)
    assert margins and min(margins)>Q(7,50)
    print('Ratio boxes with signs:',tests,'retained:',active)
    print('Signed derivative margin strictly above 7/50 in every retained box.')

if __name__=='__main__':main()
