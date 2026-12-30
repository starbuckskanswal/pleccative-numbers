"""Generate a numerical proposal. Verify it independently with pleccative_bounds.py.

This file only searches for parameters. Platform-dependent floating linear
solves are excluded from the proof. The saved certificate uses integers and
decimal strings which are interpreted as exact rationals.
"""
from pathlib import Path
import json
import numpy as np
from pleccative_bounds import scaled_residual, verify_certificate


def propose(radius=252, length=170, bits=160):
    unit=1<<bits
    q=[0]*(radius+1)
    i,j=np.indices((radius+1,radius+1))
    def kernel(d):
        def pick(k):
            return np.where((k>=0)&(k<=radius),d[np.clip(k,0,radius)],0)
        return (pick(i-j)+2*pick(i+j)+2*pick(j-i)*(i>0))/3
    # Dyadic subsolution search by damped Newton corrections.
    # A positive margin keeps every rational residual nonnegative.
    for _ in range(60):
        res=scaled_residual(q,unit)
        missing=unit-sum(q)
        if 0<missing<unit*1e-8 and min(res)>=0 and max(res)<unit**2*1e-23:
            break
        d=np.array([x/unit for x in q])
        correction=np.array([x/(6*unit**2)-1e-31 for x in res])
        delta=np.linalg.solve(np.eye(radius+1)-kernel(d),correction)
        q=[max(0,x+round(y*unit)) for x,y in zip(q,delta)]
    if sum(q)>=unit or min(scaled_residual(q,unit))<0:
        raise ArithmeticError("search failed to find a subsolution")
    d=np.array([x/unit for x in q])
    mu=np.sqrt(1.5)
    r=np.arange(length+1)
    drifts=mu-4/3*(np.minimum.outer(r,np.arange(radius+1))@d)
    K=kernel(d).T[:length+1,:length+1]
    # Fit g(r)=1_{r=0}+Kf(r)-f(r) to match the tail constant -a*mu/3.
    # One extra evaluation near the boundary pins the slope.
    mat=np.column_stack([drifts+mu/3,(K-np.eye(length+1))[:,:length]])
    target=np.zeros(length+1)
    target[0]=-1
    coeffs=np.linalg.solve(mat,target)
    return {"denominator_bits":bits,"drive_lower_numerators":q,
            "test_coefficients":[format(v,".16f") for v in coeffs]}


if __name__=="__main__":
    path=Path(__file__).resolve().parents[1]/"research"/"round7"/"limit_certificate.json"
    proof=propose()
    path.write_text(json.dumps(proof,indent=2)+"\n",encoding="utf-8")
    print([float(x) for x in verify_certificate(path)])
