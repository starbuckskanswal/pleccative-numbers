import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "code"))   # find the project modules from anywhere
from fractions import Fraction
from pleccative_core import *

def solutions(a, b, c, bound=12):
    """all x with a*x (+) b = c, by brute force over y = a*x (a != 0 is invertible)"""
    ys = [ZERO] + [Pl(r, m) for r in range(3) for m in range(1, bound + 1)]
    return sorted({repr(div(y, a)) for y in ys if combine(y, b) == c})

def annihilators(b):
    return [Pl(r, b.mag) for r in range(3) if r != b.ray] if b.mag else []

def screenshot_candidates(a, b, c):
    """the screenshot's recipe: x = (c (+) d)/a for d in (sigma-not(b), |b|); returns (candidates, true_subset)"""
    cands = [div(combine(c, d), a) for d in annihilators(b)]
    return cands

a = Pl(1, 2)                                   # any nonzero a: it only rescales/rotates
stats = {"case1_two": 0, "case1_coincide": 0, "case2": 0, "c_zero": 0, "b_zero": 0}
problems = []
for b in [ZERO] + [Pl(r, m) for r in range(3) for m in range(1, 6)]:
    for c in [ZERO] + [Pl(r, m) for r in range(3) for m in range(1, 8)]:
        true = solutions(a, b, c)
        if b.mag == 0 or c.mag == 0:
            stats["b_zero" if b.mag == 0 else "c_zero"] += 1
            cand = sorted({repr(x) for x in screenshot_candidates(a, b, c)})
            if b.mag == 0:
                problems.append(("b=0: sigma(b) undefined, annihilator set empty", repr(b), repr(c), true, cand))
            elif cand != true:
                problems.append(("c=0", repr(b), repr(c), true, cand))
            continue
        cand = [div(combine(c, d), a) for d in annihilators(b)]
        cand_set = sorted({repr(x) for x in cand})
        if b.ray == c.ray:                    # Case 1
            if cand_set != true: problems.append(("case1 mismatch", repr(b), repr(c), true, cand_set))
            if len(true) == 2: stats["case1_two"] += 1
            else: stats["case1_coincide"] += 1
        else:                                 # Case 2
            stats["case2"] += 1
            d_true = Pl(c.ray, b.mag)
            x_true = repr(div(combine(c, d_true), a))
            if true != [x_true]: problems.append(("case2 true solution wrong", repr(b), repr(c), true, x_true))
            extra = [x for x in cand_set if x not in true]
            if len(extra) != 1: problems.append(("case2 extraneous count", repr(b), repr(c), true, cand_set))
print("counts:", stats)
print("Case 1 breakdown: two distinct solutions when |c|<|b|; the two 'solutions' coincide when |c|>=|b| ->", stats["case1_two"], "vs", stats["case1_coincide"])
real = [p for p in problems if not p[0].startswith("b=0")]
print("genuine mismatches with the screenshot's formulas (excluding b=0):", len(real))
for p in real[:5]: print("  ", p)
print("b=0 example (sigma(b) undefined):", [p for p in problems if p[0].startswith("b=0")][0])
# the derivation step  a x = c (+) d  is NOT an equivalence: (ax (+) b) (+) d != ax in general
bad = 0; tot = 0
for b in [Pl(r, m) for r in range(3) for m in range(1, 5)]:
    for y in [Pl(r, m) for r in range(3) for m in range(1, 7)]:
        for d in annihilators(b):
            tot += 1; bad += combine(combine(y, b), d) != y
print(f"(y (+) b) (+) d == y fails for {bad}/{tot} (y,b,d): adding the annihilator to both sides is not a valid inverse step")
# fusion: commutativity/associativity/distributivity over (+) of  (sigma_a+sigma_b, m_a*m_b)
import random
R = random.Random(1); f = 0
for _ in range(20000):
    x, y, z = (mk(R.randrange(3), R.randint(0, 9)) for _ in range(3))
    f += mul(x, y) != mul(y, x) or mul(mul(x, y), z) != mul(x, mul(y, z)) or mul(x, combine(y, z)) != combine(mul(x, y), mul(x, z))
print("fusion = mul: commutative, associative, distributes over (+): failures", f, "/ 20000")
