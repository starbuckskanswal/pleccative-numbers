"""Tests for the structural theorems (lane potentials, spectrum, gap, parity, automorphisms)."""
import functools, itertools, random
from array import array

import pytest

from pleccative_core import *
from pleccative_theory import *
import track2_parallel as t2

RNG = random.Random(2026)


@functools.lru_cache(None)
def unit_spectrum(counts):
    """EXACT set of results over every bracketing of a multiset of unit elements (dynamic programme)."""
    a, b, c = counts
    if a + b + c == 1:
        return frozenset({mk(0, 1) if a else mk(1, 1) if b else mk(2, 1)})
    out = set()
    for a1, b1, c1 in itertools.product(range(a + 1), range(b + 1), range(c + 1)):
        p, q = (a1, b1, c1), (a - a1, b - b1, c - c1)
        if sum(p) == 0 or sum(q) == 0 or p > q:
            continue
        out |= {combine(x, y) for x in unit_spectrum(p) for y in unit_spectrum(q)}
    return frozenset(out)


def all_results(elems):
    """exact set of results over every bracketing AND order of a multiset (subset DP, <= ~9 elements)"""
    memo = {}
    def go(mask):
        if mask in memo: return memo[mask]
        if mask & (mask - 1) == 0:
            r = frozenset({elems[mask.bit_length() - 1]})
        else:
            out, sub = set(), (mask - 1) & mask
            while sub:
                other = mask ^ sub
                if sub < other:
                    out |= {combine(x, y) for x in go(sub) for y in go(other)}
                sub = (sub - 1) & mask
            r = frozenset(out)
        memo[mask] = r
        return r
    return go((1 << len(elems)) - 1)


def rand_pl(lo=1, hi=6):
    return mk(RNG.randrange(3), RNG.randint(lo, hi))


def test_subadditivity_of_lane_potentials():
    for _ in range(30000):
        x, y = rand_pl(0, 9), rand_pl(0, 9)
        z = combine(x, y)
        for j in range(3):
            lhs, rhs = lane_potential(j, z), lane_potential(j, x) + lane_potential(j, y)
            assert lhs <= rhs
            both_off_distinct = x.mag and y.mag and x.ray != j and y.ray != j and x.ray != y.ray
            if not both_off_distinct:
                assert lhs == rhs                      # equality unless the two-different-rays-off-j case


def test_parity_is_a_magma_homomorphism():
    for _ in range(20000):
        x, y = rand_pl(0, 50), rand_pl(0, 50)
        assert parity(combine(x, y)) == (parity(x) + parity(y)) % 2


def test_spectrum_theorem_exact_for_unit_multisets():
    checked = 0
    for a, b, c in itertools.product(range(9), repeat=3):
        if not 1 <= a + b + c <= 12:
            continue
        assert unit_spectrum((a, b, c)) == frozenset(region_points((a, b, c))), (a, b, c)
        checked += 1
    assert checked > 300


def test_gap_theorem_is_sharp_for_unit_multisets():
    for a, b, c in itertools.product(range(9), repeat=3):
        if not 1 <= a + b + c <= 12:
            continue
        t = (a, b, c)
        assert max(distance_to_balance(y, t) for y in unit_spectrum(t)) == gap_bound(t)


def test_containment_and_gap_for_arbitrary_multisets_all_bracketings():
    strictly_smaller = 0
    for _ in range(600):
        X = [rand_pl() for _ in range(RNG.randint(2, 7))]
        t = totals(X)
        sp = all_results(X)
        for y in sp:
            assert in_region(t, y)
            assert distance_to_balance(y, t) <= gap_bound(t)
        strictly_smaller += sp != frozenset(region_points(tuple(t)))
    assert strictly_smaller > 0       # non-unit elements really do shrink the spectrum


def test_two_lane_collapse_is_the_t_min_zero_case():
    for _ in range(300):
        s1, s2 = RNG.sample(range(3), 2)
        X = [mk(RNG.choice((s1, s2)), RNG.randint(1, 8)) for _ in range(RNG.randint(2, 7))]
        t = totals(X)
        assert min(t) == 0 and all_results(X) == frozenset({balance_from_totals(t)})


def test_balance_need_not_be_a_bracketing_result():
    X = [Pl(0, 1), Pl(0, 1), Pl(2, 1), Pl(1, 1)]                 # totals (2,1,1), S = 4
    assert balance(X) == Pl(0, 1) and balance(X) not in all_results(X)
    assert not in_region(totals(X), balance(X))                  # parity: |Bal| = 1, S even
    assert tug(X) == ZERO and ZERO in all_results(X)             # Tug is attained here


def test_tug_is_the_least_magnitude_in_the_dominant_regime():
    for a, b, c in itertools.product(range(1, 9), repeat=3):
        t = sorted((a, b, c), reverse=True)
        if t[0] > t[1] + t[2] and sum(t) <= 12:
            sp = unit_spectrum((a, b, c))
            assert min(y.mag for y in sp) == tug_from_totals((a, b, c)).mag


def test_automorphisms_commute_with_everything():
    perms = list(itertools.permutations(range(3)))
    for _ in range(3000):
        perm, k = RNG.choice(perms), RNG.randint(1, 5)
        X = [rand_pl(0, 6) for _ in range(RNG.randint(1, 6))]
        im = lambda v: apply_automorphism(v, perm, k)
        x, y = X[0], X[-1]
        assert im(combine(x, y)) == combine(im(x), im(y))
        assert im(balance(X)) == balance([im(v) for v in X])
        assert im(tug(X)) == tug([im(v) for v in X])
        t, ti = totals(X), totals([im(v) for v in X])
        for y2 in region_points(tuple(t)) if sum(t) <= 8 else []:
            assert in_region(ti, im(y2)) or k != 1       # region is S3-equivariant (scale 1)


def test_ray_grouped_strategies_are_genuine_bracketings_within_the_gap():
    for _ in range(400):
        X = [rand_pl() for _ in range(RNG.randint(2, 7))]
        t = totals(X)
        sp = all_results(X)
        for order in itertools.permutations(range(3)):
            r = ray_grouped(t, order)
            assert r in sp and in_region(t, r) and distance_to_balance(r, t) <= gap_bound(t)
        r = smallest_two_first(t)
        assert r in sp
        if min(t) and len(set(t)) == 3:
            assert distance_to_balance(r, t) == gap_bound(t)


def test_every_reduction_strategy_lands_in_the_region_but_balance_may_not():
    """The region is a correctness ORACLE for any parallel bracketing, however large the input."""
    for kind in ("uniform", "runs"):
        d = t2.make_data(20_000, 9, 5, kind)
        t = t2.totals_kernel(d, 0, len(d))
        for w in (t2.left_reduce(d), t2.canon_tree(d), t2.chunked_left(d, 3), t2.chunked_left(d, 7),
                  t2.canon_tree_blocked(d, 256)):
            y = unpack(w)
            assert in_region(t, y) and distance_to_balance(y, t) <= gap_bound(t)


def test_center_is_nearest_region_point_and_attainable_for_units():
    for a, b, c in itertools.product(range(10), repeat=3):
        t = (a, b, c)
        if not 1 <= sum(t) <= 12:
            continue
        ctr, bal = spectrum_center(t), balance_from_totals(t)
        pts = region_points(t)
        assert ctr in pts and ctr in unit_spectrum(t)                      # genuine bracketing for units
        assert distance(ctr, bal) == min(distance(y, bal) for y in pts) <= 1
    for _ in range(3000):                                                  # large totals: region + distance
        t = tuple(RNG.randint(0, 10**6) for _ in range(3))
        if sum(t) == 0:
            continue
        c = spectrum_center(t)
        assert in_region(t, c) and distance(c, balance_from_totals(t)) <= 1


def test_center_is_a_genuine_bracketing_whenever_elements_are_units_and_in_region_always():
    for _ in range(300):
        X = [rand_pl() for _ in range(RNG.randint(2, 7))]
        t = totals(X)
        assert in_region(t, spectrum_center(t))


def _bruteforce_region(t):
    S = sum(t)
    pts = [Pl(i, m) for i in range(3) for m in range(1, S + 1) if in_region(t, Pl(i, m))]
    if in_region(t, ZERO):
        pts.append(ZERO)
    return pts


def test_closed_form_region_equals_scan_and_size_is_exact():
    for a, b, c in itertools.product(range(13), repeat=3):
        t = (a, b, c)
        if not 1 <= sum(t) <= 16:
            continue
        pts = region_points(t)
        assert sorted(pts) == sorted(_bruteforce_region(t)), t
        assert region_size(t) == len(pts) == len(set(pts))
    assert region_size((10**12, 10**12 - 7, 10**12 - 20)) > 10**9      # O(1): no enumeration needed
    with pytest.raises(ValueError):
        region_points((Fraction(1, 2), 1, 1))


def test_parity_guard_for_fractional_elements():
    # (a) non-integral ray totals: the default guard skips the parity condition (old code rejected this)
    X = [Pl(0, Fraction(1, 2)), Pl(1, Fraction(1, 2))]
    assert all_results(X) == frozenset({ZERO}) and in_region(totals(X), ZERO)
    # (b) the documented trap: fractional elements whose ray totals are INTEGRAL.  Twelve elements of
    # magnitude 1/2 (four per ray) behave like the unit multiset (4,4,4) scaled by 1/2 (a scaling automorphism).
    attainable = {Pl(y.ray, Fraction(y.mag, 2)) for y in unit_spectrum((4, 4, 4)) if y.mag}
    t, y = (2, 2, 2), Pl(0, 1)
    assert y in attainable                                   # a magnitude-1 result really is attainable
    assert not in_region(t, y)                               # default assumes integer ELEMENTS: parity (S=6) rejects it
    assert in_region(t, y, integer_elements=False)           # the explicit switch is correct
    assert all(in_region(t, z, integer_elements=False) for z in attainable)


def test_center_for_rational_totals_is_balance():
    t = (Fraction(5, 2), Fraction(3, 2), Fraction(1, 3))
    assert spectrum_center(t) == balance_from_totals(t) and in_region(t, spectrum_center(t))
