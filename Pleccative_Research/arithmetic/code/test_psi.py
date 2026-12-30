"""psi[+a, -b, |c]: one magnitude per ray."""
import itertools
import random
from fractions import Fraction

import pytest

from pleccative_core import *
from pleccative_psi import Psi, ZERO_PSI
from pleccative_theory import apply_automorphism

RNG = random.Random(77)


def rand_multiset(n=None):
    return [mk(RNG.randrange(3), RNG.randint(0, 9)) for _ in range(n or RNG.randint(0, 8))]


def test_parse_is_strict_and_order_independent():
    p = Psi.parse("ψ[+3, -4, |5]")
    assert (p.plus, p.minus, p.bar) == (3, 4, 5) and p.totals() == [3, 5, 4]           # code order is (+, |, -)
    assert Psi.parse("[|5,+3,-4]") == Psi.parse("psi[-4, |5, +3]") == p
    assert Psi.parse("[+0.5, -1, |2]") == Psi(Fraction(1, 2), 1, 2)
    for bad in ("[+3,-4]", "[+3,+4,|5]", "[+3,-4,|5,+1]", "+3,-4,|5", "[3,-4,|5]", "[+3,-4,|x]", "[+3,-4,|-5]", ""):
        with pytest.raises(ValueError):
            Psi.parse(bad)


def test_repr_round_trips_and_validation():
    for _ in range(500):
        p = Psi(*(Fraction(RNG.randint(0, 99), RNG.choice((1, 2, 4, 5, 10))) for _ in range(3)))
        assert Psi.parse(repr(p)) == p
    assert repr(Psi(3, 4, 5)) == "ψ[+3, -4, |5]"
    for bad in ((-1, 0, 0), (1.5, 0, 0), (True, 0, 0), ("3", 0, 0)):
        with pytest.raises((ValueError, TypeError)):
            Psi(*bad)
    assert Psi(Fraction(4, 2), 0, 0).plus == 2 and type(Psi(Fraction(4, 2), 0, 0).plus) is int


def test_psi_is_a_monoid_homomorphism_from_multisets():
    for _ in range(2000):
        X, Y = rand_multiset(), rand_multiset()
        assert Psi.of(X + Y) == Psi.of(X) + Psi.of(Y)
        assert Psi.of(X) + ZERO_PSI == Psi.of(X) == ZERO_PSI + Psi.of(X)
    a, b, c = (Psi.of(rand_multiset()) for _ in range(3))
    assert (a + b) + c == a + (b + c) and a + b == b + a                    # associative, unlike (.)
    assert sum([a, b, c]) == a + b + c


def test_balance_and_tug_factor_through_psi():
    for _ in range(3000):
        X = rand_multiset()
        p = Psi.of(X)
        assert p.balance() == balance(X) and p.tug() == tug(X)
        assert p.ray_grouped() == ray_grouped_of(X)


def ray_grouped_of(X):
    from pleccative_theory import ray_grouped
    return ray_grouped(totals(X))


def test_reduce_preserves_balance_but_not_tug_or_region():
    changed_tug = False
    for _ in range(3000):
        p = Psi.of(rand_multiset())
        r = p.reduce()
        assert r.balance() == p.balance() and min(r.totals()) == 0
        changed_tug |= r.tug() != p.tug()
    assert changed_tug                                                       # Tug is NOT invariant under reduction
    assert Psi(5, 4, 4).reduce() == Psi(1, 0, 0) and Psi(2, 2, 2).is_balanced() and Psi(2, 2, 2).reduce() == ZERO_PSI


def test_multiplication_acts_by_cyclic_rotation_and_scaling():
    for _ in range(3000):
        X, c = rand_multiset(), mk(RNG.randrange(3), RNG.randint(0, 6))
        assert Psi.of([mul(c, x) for x in X]) == Psi.of(X).act(c)
    # rotation by |1 sends the + total to the | ray, | to -, - to +
    assert Psi(3, 4, 5).act(Pl(1, 1)) == Psi(plus=4, bar=3, minus=5)
    assert Psi(3, 4, 5).act(ZERO) == ZERO_PSI


def test_ray_permutations_are_automorphisms_of_everything_psi_computes():
    for perm in itertools.permutations(range(3)):
        for _ in range(200):
            X = rand_multiset(6)
            Xp = [apply_automorphism(x, perm) for x in X]
            p, q = Psi.of(X), Psi.of(Xp)
            assert q == p.permute(perm)
            assert q.balance() == apply_automorphism(p.balance(), perm)
            assert q.tug() == apply_automorphism(p.tug(), perm)
            assert q.gap_bound() == p.gap_bound() and q.region_size() == p.region_size()


def test_psi_carries_the_region_gap_and_centre():
    for _ in range(300):
        X = rand_multiset(RNG.randint(2, 7))
        p = Psi.of(X)
        for _ in range(5):
            Y = X[:]
            RNG.shuffle(Y)
            v = Y[0]
            for w in Y[1:]:
                v = combine(v, w)                                        # an arbitrary left fold of the same multiset
            assert p.contains(v) and distance(v, p.balance()) <= p.gap_bound()
        assert p.contains(p.center()) and distance(p.center(), p.balance()) <= 1
    assert Psi(2, 1, 1).region() == [Pl(0, 2), ZERO] or set(Psi(2, 1, 1).region()) == {Pl(0, 2), ZERO}
    assert Psi(2, 1, 1).balance() == Pl(0, 1) and not Psi(2, 1, 1).contains(Pl(0, 1))     # Balance is not a bracketing here
