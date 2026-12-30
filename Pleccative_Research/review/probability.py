"""Independent arithmetic for the Catalan enclosure and outer-root law."""
from fractions import Fraction as F
from pathlib import Path
from math import comb,isqrt
import json
import sympy as s

def stationary():
    data=json.loads((Path(__file__).resolve().parents[1]/
       "arithmetic/research/round7/limit_certificate.json").read_text(encoding="utf-8"))
    q=data["drive_lower_numerators"]
    d=2**data["denominator_bits"]
    assert len(q)==253 and all(type(v)==int and v>=0 for v in q)
    lost=F(d-sum(q),d)
    assert 0<lost<F("3.65e-12")
    # Branching equation by multiplying ordinary and reversed polynomials.
    t=s.symbols("t")
    a=s.Poly.from_list(q[::-1],t,domain=s.ZZ)
    b=s.Poly.from_list(q,t,domain=s.ZZ)
    c=a*a
    e=a*b
    for j,mass in enumerate(q):
        w=c.nth(j)+2*(e.nth(252-j)+(e.nth(252+j) if j else 0))
        assert 6*d*mass<=3*d*d*(j==1)+w
    slope,*values=map(F,data["test_coefficients"])
    assert slope<0 and len(values)==170
    vals=dict(enumerate(values))
    vmin,vmax=min(values+[0]),max(values+[0])
    scale=10**40
    r=isqrt(3*scale*scale//2)
    mu0,mu1=F(r,scale),F(r+1,scale)
    assert mu0**2<F(3,2)<mu1**2
    lo,hi=[],[]
    # Residual mass tau has known first moment mu - sum j q_j.
    # The bound for truncated mass is min(mu, known + i*tau).
    tail=len(values)+len(q)-1
    assert tail==422
    for i in range(tail+1):
        u=F(sum(m*min(i,j) for j,m in enumerate(q)),d)
        cap=mu1 if i==tail else min(mu1,u+i*lost)
        known=F(sum(m*(vals.get(i+j,0)+2*vals.get(abs(i-j),0)) for j,m in enumerate(q)),3*d)
        g=(i==0)+known-vals.get(i,0)
        lo.append(2*(g+lost*vmin+slope*(mu1-4*u/3)))
        hi.append(2*(g+lost*vmax+slope*(mu0-4*cap/3)))
    print("Driving deficit",float(lost))
    print("Enclosure",min(lo),max(hi))
    print("Rounded decimal endpoints",float(min(lo)),float(max(hi)))
    assert F("0.2674346277")<min(lo)<=max(hi)<F("0.2674346281")

def outer():
    # Two nonzero target counts x,y. Work in the monomial basis of homogeneous forms.
    x,y,u=s.symbols("x y u")
    z=u*(1-u)
    def at(p,a,b):
        return p.subs({x:a,y:b},simultaneous=True)
    for j in (1,2,3):
        basis=[x**i*y**(j-i) for i in range(j+1)]
        def coefficients(p):
            v=s.Poly(p,x,y)
            return s.Matrix([[v.coeff_monomial(b) for b in basis]])
        A=s.Matrix.vstack(*(coefficients((f+at(f,x+y,x)+at(f,x+y,y))/3) for f in basis))
        first=s.ones(j+1,1)
        total=u*(s.eye(j+1)-u*A).inv()*first
        f=coefficients(2*(x**j+y**j)/9)
        g=coefficients(2*(x**j+y**j+(x+y)**j)/27)
        H=s.cancel(z**2*(f*total)[0]+z*u**2*(s.Rational(2,9)+(g*total)[0]))
        print("Moment",j,"generating function",s.factor(H))
        if j<3:
            val=s.diff(H,u).subs(u,s.Rational(1,2))
            assert val==[s.Rational(7,12),s.Rational(143,12)][j-1]
            print("Limiting moment",val)
        else:
            val=s.cancel((1-z*64/15)*H).subs(u,s.Rational(3,8))
            print("Pole coefficient",val)
            assert val==s.Rational(243,28672)
        # Expand in u, then use [z^n]u^m = m/n binom(2n-m-1,n-m).
        num,den=[s.Poly(h,u) for h in s.fraction(H)]
        co=[]
        for m in range(514):
            co.append((num.nth(m)-sum(den.nth(k)*co[m-k] for k in range(1,min(m,den.degree())+1)))/den.nth(0))
        for n in (6,13,31,101,513):
            v=sum(co[m]*m*comb(2*n-m-1,n-m) for m in range(1,n+1))/comb(2*n-2,n-1)
            print(" degree",n-1,"rounded",float(v))
if __name__=="__main__":
    assert __debug__
    stationary()
    outer()
