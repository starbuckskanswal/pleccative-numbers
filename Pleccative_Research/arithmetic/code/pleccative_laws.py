"""Root laws for unit leaves with independent uniform rays.

Integer counts are unconditional over both ray words and the bracketing.
The NumPy path is floating point and never used to assert exact equalities.
"""
from __future__ import annotations

from fractions import Fraction
from math import comb
from random import Random
from pleccative_core import Pl, ZERO, combine


def _size(n, *, allow_zero=False):
    if type(n) is not int or n < int(not allow_zero):
        raise ValueError("invalid leaf count")


def catalan(n):
    _size(n, allow_zero=True)
    return comb(2*n, n) // (n+1)


def critical_size(n):
    """Leaf-count probability for the critical full binary branching process."""
    _size(n)
    return Fraction(catalan(n-1), 2**(2*n-1))


def _join_counts(left, right):
    out = [0] * (len(left)+len(right)-1)
    for i, u in enumerate(left):
        if not u:
            continue
        for j, v in enumerate(right):
            if v:
                pairs = u*v
                if i*j == 0:
                    out[i+j] += pairs
                else:
                    # Conditional on positive radii, each child ray is uniform.
                    same, rem = divmod(pairs, 3)
                    if rem:
                        raise ArithmeticError("nonuniform input row")
                    out[i+j] += same
                    out[abs(i-j)] += 2*same
    return out


def exact_counts(n, model="catalan"):
    """Rows 1..n of exact integer counts by radius. Row zero is the empty word.

    Models: uniform plane Catalan tree, deterministic left comb,
    recursively near-balanced tree, or uniform integer root split at each node.
    For 'split', counts include (n-1)! equally likely rankings of the gaps.
    """
    _size(n, allow_zero=True)
    if model not in ("catalan", "comb", "balanced", "split"):
        raise ValueError("unknown model")
    rows = [(1,)]
    if not n:
        return rows
    rows.append((0, 3))
    for m in range(2, n+1):
        if model in ("comb", "balanced"):
            k = 1 if model == "comb" else m//2
            row = _join_counts(rows[k], rows[m-k])
        else:
            row = [0]*(m+1)
            for k in range(1, m//2+1):
                mult = (2 if 2*k != m else 1)
                if model == "split":
                    mult *= comb(m-2, k-1)
                data = _join_counts(rows[k], rows[m-k])
                for j, x in enumerate(data):
                    row[j] += mult*x
        rows.append(tuple(row))
    return rows


def exact_law(n, model="catalan"):
    row = exact_counts(n, model)[n]
    total = sum(row)
    return {r: Fraction(count,total) for r,count in enumerate(row) if count}


def exact_moments(row):
    den = sum(row)
    return tuple(Fraction(sum(r**k*v for r,v in enumerate(row)), den) for k in (1,2))


def comb_limit(r):
    """Limit mass at r along leaf counts of r's own parity only."""
    _size(r, allow_zero=True)
    return Fraction(1,2) if r == 0 else Fraction(3,2**(r+1))


def float_catalan(n):
    """Float64 radial probabilities indexed by leaf count and radius.

    This direct convolution uses no support cutoff. At large n the very
    smallest positive tail probabilities may underflow. No renormalization.
    """
    import numpy as np
    _size(n)
    p = [0.0, 0.5]
    rows = [np.array([1.0]), np.array([0.,1.])]
    for m in range(2,n+1):
        p.append(p[-1]*(2*m-3)/(2*m))
        row = np.zeros(m+1)
        for k in range(1,m//2+1):
            weight = (0.5 if 2*k == m else 1.)*p[k]*p[m-k]/p[m]
            a, b = rows[k], rows[m-k]
            row += (weight/3)*np.convolve(a,b)
            diff = (2*weight/3)*np.correlate(b,a,"full")
            row[:len(b)] += diff[k:]
            row[1:k+1] += diff[:k][::-1]
        rows.append(row)
    return rows


def sample_catalan(n, rng: Random):
    """Exact uniform plane tree and iid unit colours, using a cyclic shift.

    A uniform word of n leaves (-1) and n-1 internal nodes (+1) has a
    unique rotation with proper partial sums nonnegative. Parsing the
    result in reverse gives a linear-time, stack-safe sample.
    """
    _size(n)
    steps = [-1]*n + [1]*(n-1)
    rng.shuffle(steps)
    level = best = start = 0
    for j, sign in enumerate(steps):
        level += sign
        if level < best:
            best, start = level, j+1
    stack = []
    for j in range(len(steps)-1,-1,-1):
        if steps[(start+j) % len(steps)] == -1:
            stack.append(Pl(rng.randrange(3),1))
        else:
            a, b = stack.pop(), stack.pop()
            stack.append(combine(a,b))
    if len(stack) != 1:
        raise ArithmeticError("invalid tree sample")
    return stack[0]


def approximate_spine(rows, *, radius=128, tolerance=1e-13, max_iter=20000):
    """Numerical proxy for the stationary law. Explicitly approximate.

    Omitted critical-tree size mass is placed at the identity, which has
    the same stationary law as conditioning on retained sizes. Outputs
    above the radius cap are clamped. No error bar for these two biases.
    """
    import numpy as np
    if len(rows) < 3 or type(radius) is not int or radius < 1 or tolerance <= 0 or max_iter < 1:
        raise ValueError("need at least two rows and positive numerical parameters")
    drive = np.zeros(len(rows))
    p = .5
    for n,row in enumerate(rows[1:],1):
        if n > 1:
            p *= (2*n-3)/(2*n)
        drive[:n+1] += p*row
    omitted = 1-float(drive.sum())
    drive[0] += omitted
    # Clamp at the radius cap. Never silently treat a tail as zero mass.
    K = np.zeros((radius+1,radius+1))
    for r in range(radius+1):
        for m, prob in enumerate(drive):
            K[r,min(radius,r+m)] += prob/3
            K[r,min(radius,abs(r-m))] += 2*prob/3
    pi = np.zeros(radius+1)
    pi[0] = 1.
    for step in range(1,max_iter+1):
        new = np.einsum("i,ij->j",pi,K)
        new /= new.sum()
        delta = float(np.abs(new-pi).sum())
        pi = new
        if delta <= tolerance:
            return {"critical_size_cutoff":len(rows)-1, "radius_cap":radius,
                    "missing_drive_probability":omitted, "invariant_residual_l1":float(np.abs(pi@K-pi).sum()),
                    "iterations":step, "boundary_mass":float(pi[-1]), "even_zero":float(pi[0]/pi[::2].sum()),
                    "parity_even":float(pi[::2].sum()), "radial":pi.tolist()}
    raise ArithmeticError("stationarity iteration did not converge")


def fixed_unit_counts(counts, *, max_states=10_000):
    """Free-order tree counts for FIXED unit-ray multiplicities.

    Keys are full Pl values. Leaves remain labelled. Counts (a,b,c) are
    indexed (+,|,-). This polynomial recurrence assumes unit leaves only.
    """
    from itertools import product
    from math import prod
    from pleccative_core import combine
    counts = tuple(counts)
    if len(counts) != 3 or any(type(x) is not int or x<0 for x in counts):
        raise ValueError("expected three nonnegative integer counts")
    if type(max_states) is not int or max_states < 1:
        raise ValueError("max_states must be a positive integer")
    if not sum(counts):
        return {ZERO:1}
    if sum(counts) > 200 or prod(x+1 for x in counts)>max_states:
        raise ValueError("fixed-colour count budget exceeded")
    dp = {}
    for c in product(*(range(x+1) for x in counts)):
        if sum(c) == 0:
            continue
        if sum(c) == 1:
            dp[c] = {Pl(c.index(1),1):1}
            continue
        anchor=next(j for j,x in enumerate(c) if x)
        row={}
        # Left subtree contains one designated occurrence of the anchor ray.
        for a in product(*(range(int(j==anchor),x+1) for j,x in enumerate(c))):
            if a == c:
                continue
            b=tuple(x-y for x,y in zip(c,a))
            ways=prod(comb(x-int(j==anchor),y-int(j==anchor)) for j,(x,y) in enumerate(zip(c,a)))
            for u,cu in dp[a].items():
                for v,cv in dp[b].items():
                    z=combine(u,v)
                    row[z]=row.get(z,0)+ways*cu*cv
        dp[c]=row
    return dp[counts]
