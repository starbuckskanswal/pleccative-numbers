"""Reproducible rational bounds on the limiting even Catalan zero probability.

The certificate is checked using only exact integer convolutions, rational
inequalities and an enclosure of sqrt(3/2). No LP package is needed to verify it.
"""
from __future__ import annotations
from fractions import Fraction as Q
from math import isqrt
import json
from pathlib import Path


def scaled_residual(q,unit):
    """6*unit^2 times F(q/unit)-q/unit for indices 0 through len(q)-1."""
    out=[-6*unit*x for x in q]
    out[1]+=3*unit*unit
    for i,a in enumerate(q):
        if not a:
            continue
        for j,b in enumerate(q):
            pair=a*b
            if i+j<len(q):
                out[i+j]+=pair
            out[abs(i-j)]+=2*pair
    return out


def check_subsolution(proof):
    bits=proof["denominator_bits"]
    q=proof["drive_lower_numerators"]
    if type(bits) is not int or not 1<=bits<=1024 or not 2<=len(q)<=2048:
        raise ValueError("invalid certificate dimensions")
    unit=1<<bits
    if any(type(x) is not int or x<0 for x in q) or sum(q)>=unit:
        raise ValueError("not a strict subprobability")
    if min(scaled_residual(q,unit))<0:
        raise ValueError("subsolution inequality failed")
    return tuple(Q(x,unit) for x in q)


def _sqrt_bounds():
    scale=10**15
    lo=isqrt(3*scale*scale//2)
    return Q(lo,scale), Q(lo+1,scale)


def certify(d, coeffs, *, upper):
    """Test pi(0) using a*r+h(r). Coefficients can be chosen by any method."""
    d=tuple(map(Q,d))
    a,*h=map(Q,coeffs)
    if a>0 or not h or not d or min(d)<0 or sum(d)>1:
        raise ValueError("expected subprobabilities, a<=0 and at least one h value")
    tau=1-sum(d)
    mu_lo,mu_hi=_sqrt_bounds()
    tail_h = (max if upper else min)([Q(0)]+h)
    extreme = None
    # At r >= len(d)+len(h)-1 all known h terms vanish and the lower
    # bound for E[min(r,M)] is constant. Include the entire remaining tail.
    threshold=len(d)+len(h)-1
    for r in range(threshold+1):
        known=sum(min(r,m)*p for m,p in enumerate(d))
        if upper:
            upper_min = mu_hi if r==threshold else min(mu_hi,known+r*tau)
            drift=a*(mu_lo-Q(4,3)*upper_min)
        else:
            drift=a*(mu_hi-Q(4,3)*known)
        value=int(r==0)+drift+tau*tail_h
        if r<len(h):
            value-=h[r]
        for m,p in enumerate(d):
            if r+m<len(h):
                value+=p*h[r+m]/3
            if abs(r-m)<len(h):
                value+=2*p*h[abs(r-m)]/3
        extreme=value if extreme is None else (max if upper else min)(extreme,value)
    return 2*extreme


def verify_certificate(path):
    proof=json.loads(Path(path).read_text(encoding="utf-8"))
    d=check_subsolution(proof)
    lo=certify(d,proof["test_coefficients"],upper=False)
    hi=certify(d,proof["test_coefficients"],upper=True)
    if not (0<lo<=hi<1):
        raise ArithmeticError("inconsistent certificate")
    return lo,hi,1-sum(d)


if __name__=="__main__":
    lo,hi,error=verify_certificate(Path(__file__).resolve().parents[1]/"research"/"round7"/"limit_certificate.json")
    print("Exact lower bound",lo)
    print("Exact upper bound",hi)
    print("Unaccounted drive mass",error)
    print("Endpoints as decimal approximations",float(lo),float(hi))
