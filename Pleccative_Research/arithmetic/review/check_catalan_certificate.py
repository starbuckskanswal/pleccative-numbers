"""Independent integer verification of the Round 7 probability enclosure.

Uses no project imports, NumPy, LP or numerical linear algebra. All file
coefficients are integers or decimal strings. Run with ordinary Python.
"""
import json
from fractions import Fraction
from math import isqrt
from pathlib import Path


def check(path):
    data=json.loads(Path(path).read_text(encoding="utf-8"))
    scale=10**16
    unit=1<<data["denominator_bits"]
    mass=data["drive_lower_numerators"]
    assert all(type(y) is int and y>=0 for y in mass) and sum(mass)<unit
    # Sum by target index, independently of the coefficient search code.
    size=len(mass)
    for k in range(size):
        same=sum(mass[j]*mass[k-j] for j in range(k+1))
        diff=(1 if k==0 else 2)*sum(mass[j]*mass[j+k] for j in range(size-k))
        rhs=3*unit**2*(k==1)+same+2*diff
        if rhs<6*unit*mass[k]:
            raise ArithmeticError("invalid drive lower bound")
    coeff=[Fraction(t)*scale for t in data["test_coefficients"]]
    if not all(x.denominator==1 for x in coeff):
        raise ValueError("coefficient precision mismatch")
    a,*h=[int(x) for x in coeff]
    assert a<=0
    def f(x):
        return h[x] if x<len(h) else 0
    # Numerators of g(r) with denominator 3 * scale^2 * unit.
    den=3*scale*scale*unit
    mu=isqrt(3*scale**2//2)
    rem=unit-sum(mass)
    lo,hi=den,-den
    boundary=size+len(h)
    for r in range(boundary+1):
        z=den*(r==0)-3*scale*unit*f(r)
        known_min=0
        for m,w in enumerate(mass):
            z+=scale*w*(f(r+m)+2*f(abs(r-m)))
            known_min+=w*min(m,r)
        smallest=known_min*scale
        largest=(mu+1)*unit
        if r<boundary:
            largest=min(largest,(known_min+r*rem)*scale)
        lo=min(lo,z+3*rem*scale*min(0,*h)+a*(3*(mu+1)*unit-4*smallest))
        hi=max(hi,z+3*rem*scale*max(0,*h)+a*(3*mu*unit-4*largest))
    return Fraction(2*lo,den),Fraction(2*hi,den)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("use regular Python with checks enabled")
    path=Path(__file__).resolve().parents[1]/"research"/"round7"/"limit_certificate.json"
    lo,hi=check(path)
    if not Fraction("0.2674346277")<lo<=hi<Fraction("0.2674346281"):
        raise ArithmeticError("failed enclosure")
    print("PASS. The even limit is strictly between 0.2674346277 and 0.2674346281.")
    print("Rational lower endpoint",lo)
    print("Rational upper endpoint",hi)
