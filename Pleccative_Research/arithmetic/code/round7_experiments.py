"""Reproduce Round 7 tables (no user data or network needed)."""
import argparse
import csv
import json
from fractions import Fraction
from pathlib import Path
from itertools import product
from random import Random
import math
import numpy as np
from pleccative_core import Pl
from pleccative_laws import (exact_counts, exact_moments, float_catalan,
                             approximate_spine, sample_catalan)
from pleccative_transitions import compile_transition, tent_chunk, UnitWalk
from pleccative_spectrum import left_fold, distinguishing_chunk
from pleccative_zero_cases import ordered_equal, verify_zero


def write_csv(path, rows):
    with path.open('w',encoding='utf8',newline='') as f:
        writer = csv.DictWriter(f,fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def run(out, cutoff=512, samples=20_000):
    out.mkdir(parents=True, exist_ok=True)
    exact = []
    for name in ("catalan","comb","balanced","split"):
        for n,row in enumerate(exact_counts(64,name)[1:],1):
            den = sum(row)
            mean, m2 = exact_moments(row)
            exact.append(dict(model=name, n=n, total=den, p_zero=str(Fraction(row[0],den)),
                              mean=str(mean), second_moment=str(m2), counts=json.dumps(row)))
    write_csv(out/"exact_laws.csv",exact)
    print("Exact laws through n=64 complete",flush=True)
    rows = float_catalan(cutoff)
    max_mass_error = max(abs(float(row.sum())-1) for row in rows)
    assert max_mass_error < 1e-10
    exact_c = exact_counts(64)
    err = max(max(abs(float(Fraction(v,sum(exact_c[n])))-rows[n][r])
                  for r,v in enumerate(exact_c[n])) for n in range(1,65))
    assert err < 1e-12
    numeric, p, crit, trunc_mean = [], .5, 0, 0
    for n,row in enumerate(rows[1:],1):
        if n>1:
            p *= (2*n-3)/(2*n)
        r=np.arange(n+1)
        mean, m2 = float(row@r),float(row@(r*r))
        crit += p
        trunc_mean += p*mean
        numeric.append(dict(n=n,p_zero=float(row[0]),p_one=float(row[1]),
                            mean=mean,second_moment=m2,second_over_n=m2/n,
                            crit_size_mass=crit,crit_partial_mean=trunc_mean))
    write_csv(out/"catalan_float.csv",numeric)
    approx = []
    for size in sorted({32,64,128,256,cutoff}):
        if size>cutoff:
            continue
        for cap in (32,64,128,256):
            approx.append(approximate_spine(rows[:size+1],radius=cap))
        print("size",size,"even-zero proxy",approx[-1]["even_zero"],flush=True)
    (out/"stationarity_sensitivity.json").write_text(json.dumps(approx,indent=2)+"\n")
    folds=[]
    for k in range(1,13):
        chunk=tent_chunk(k)
        f=compile_transition(chunk)
        end=1<<k
        assert all(f(Pl(0,j)).mag == j%2 for j in range(end+1))
        assert sum(p.lo<end for p in f.rows[0]) == end
        folds.append(dict(k=k,terms=2*k,input_endpoint=end,plus_legs=end,
                          total_pieces=f.size,walk_bytes=len(UnitWalk.encode(f).payload)))
    write_csv(out/"tent_growth.csv",folds)
    count = yes = 0
    for n in range(11):
        for rays in product(range(3),repeat=n):
            xs=tuple(Pl(r,1) for r in rays)
            c=ordered_equal(xs)
            expected=(n%2==0 and all(rays.count(r)<=n//2 for r in range(3)))
            assert c.possible == expected
            if c.possible:
                assert verify_zero(xs,c.tree,ordered=True)
                yes += 1
            count += 1
    print("Ordered words",count,"certificates",yes,flush=True)
    seed=20261223
    rng=Random(seed)
    sim=[]
    for n in (4,16,64):
        hits=sum(not sample_catalan(n,rng).mag for _ in range(samples))
        target=float(rows[n][0])
        sd=math.sqrt(target*(1-target)/samples)
        sim.append(dict(n=n,draws=samples,zero_hits=hits,rate=hits/samples,exact_probability=target,
                        standard_error=sd,standardized_difference=(hits/samples-target)/sd))
    write_csv(out/"sampling_check.csv",sim)
    summary = dict(catalan_cutoff=cutoff, exact_cutoff=64, max_mass_error=max_mass_error,
                   max_probability_error_through_64=float(err), unit_words=count, unit_zero_witnesses=yes,
                   seed=seed, draws_per_size=samples, tent_depth=12)
    (out/"checks.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(summary)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,default=Path(__file__).resolve().parents[1]/"research"/"round7")
    parser.add_argument("--cutoff",type=int,default=512)
    parser.add_argument("--samples",type=int,default=20_000)
    args=parser.parse_args()
    if args.cutoff<64 or args.samples<1:
        parser.error("cutoff must be at least 64 and sample size at least one")
    run(args.out,args.cutoff,args.samples)
