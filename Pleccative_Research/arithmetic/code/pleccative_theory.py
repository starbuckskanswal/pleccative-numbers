"""
pleccative_theory.py -- executable statements of the structural results about (.) and Balance.

  Lane potentials   phi_j(y) = +|y| if y is NOT on ray j,  -|y| if y IS on ray j   (phi_j(0) = 0)
  Subadditivity     phi_j(x (.) y) <= phi_j(x) + phi_j(y)          (equality unless x, y are on two
                    different rays both different from j)
  Spectrum theorem  for ANY bracketing of ANY multiset X with ray totals t = (t_0,t_1,t_2), S = sum t:
                        phi_j(result) <= S - 2 t_j   for j = 0,1,2          [region R(t)]
                        |result| = S (mod 2)          for integer magnitudes [parity homomorphism]
                    and when every element of X has magnitude 1 (a "unit multiset") the set of
                    attainable results is EXACTLY the integer points of that region.
  Gap theorem       every bracketing is within  min(t)  of Balance (tripod distance), sharp.
  Automorphisms     S_3 (ray permutations) x R_{>0} (scalings) act on (T, (.)); (.), Balance, Tug and the
                    region are equivariant.  Parity is a magma homomorphism onto Z/2.
"""
from __future__ import annotations

from fractions import Fraction
from typing import Iterable, Sequence

from pleccative_core import Pl, ZERO, balance_from_totals, combine, distance, mk


# ----------------------------------------------------------------------------------------------
# Lane potentials, region, parity
# ----------------------------------------------------------------------------------------------
def lane_potential(j: int, y: Pl):
    """Signed height of y relative to ray j: -|y| on ray j, +|y| elsewhere, 0 at the origin."""
    if y.mag == 0:
        return 0
    return -y.mag if y.ray == j else y.mag


def parity(y: Pl) -> int:
    """pi(y) = |y| mod 2 for integer magnitudes.  pi(x (.) y) = pi(x) + pi(y) in Z/2."""
    if isinstance(y.mag, Fraction) and y.mag.denominator != 1:
        raise ValueError("parity is defined for integer magnitudes only")
    return int(y.mag) % 2


def _integral(x) -> bool:
    return type(x) is int or (type(x) is Fraction and x.denominator == 1)


def in_region(t: Sequence, y: Pl, *, integer_elements: bool | None = None) -> bool:
    """Is y inside the lane-potential region R(t)?  Necessary for being ANY bracketing result of a
    multiset with ray totals t; also sufficient when the multiset consists of unit elements.

    The parity condition |y| = S (mod 2) holds only when EVERY ELEMENT has an integer magnitude.
    integer_elements=None (default) applies it iff the totals and |y| are all integral -- right for packed
    words and unit multisets, but it cannot see inside the totals: for fractional elements whose totals
    happen to be integral (e.g. {+1/2, |1/2}: S = 1, result 0) pass integer_elements=False."""
    S = sum(t)
    if integer_elements is None:
        integer_elements = all(_integral(v) for v in (*t, y.mag))
    if integer_elements and (y.mag - S) % 2:
        return False
    return all(lane_potential(j, y) <= S - 2 * t[j] for j in range(3))


def _ray_interval(t: Sequence[int], j: int) -> tuple[int, int]:
    """Smallest/largest admissible magnitude on ray j (closed form of the three inequalities + parity)."""
    S = sum(t)
    lo = max(1, 2 * t[j] - S)
    if (lo - S) % 2:
        lo += 1
    hi = min(S - 2 * t[k] for k in range(3) if k != j)
    return lo, hi


def _check_integer_totals(t) -> None:
    if len(t) != 3 or not all(_integral(v) and v >= 0 for v in t):
        raise ValueError("region enumeration needs three nonnegative integer ray totals")


def zero_in_region(t: Sequence[int]) -> bool:
    return sum(t) % 2 == 0 and 2 * max(t) <= sum(t)


def region_size(t: Sequence[int]) -> int:
    """Number of integer points of R(t) in O(1) (no enumeration)."""
    _check_integer_totals(t)
    t = tuple(map(int, t))
    n = 1 if zero_in_region(t) else 0
    for j in range(3):
        lo, hi = _ray_interval(t, j)
        if hi >= lo:
            n += (hi - lo) // 2 + 1
    return n


def region_points(t: Sequence[int]) -> list[Pl]:
    """All integer points of R(t): exactly the attainable results of a UNIT multiset with totals t.
    Cost O(|R(t)|): the interval on each ray is computed in closed form, not by scanning 1..S."""
    _check_integer_totals(t)
    t = tuple(map(int, t))
    pts = [Pl(j, m) for j in range(3) for m in range(_ray_interval(t, j)[0], _ray_interval(t, j)[1] + 1, 2)]
    if zero_in_region(t):
        pts.append(ZERO)
    return pts


def gap_bound(t: Sequence):
    """Every bracketing result is within min(t) of Balance (sharp for every finite multiset with arbitrary order)."""
    return min(t)


def distance_to_balance(y: Pl, t: Sequence):
    return distance(y, balance_from_totals(t))


# ----------------------------------------------------------------------------------------------
# Strategies that are GENUINE bracketings of the original multiset and depend only on the totals
# ----------------------------------------------------------------------------------------------
def ray_grouped(t: Sequence, order: tuple = (0, 1, 2)) -> Pl:
    """Combine all elements of each ray first (single-ray bracketings are all equal), then combine the
    three ray groups in the fixed order `order`: ((g_a (.) g_b) (.) g_c).  This is a bracketing of the
    original multiset, it depends only on the totals (hence is order/partition independent and parallel
    by the totals homomorphism), and it lies in R(t)."""
    ga, gb, gc = (mk(i, t[i]) for i in order)
    return combine(combine(ga, gb), gc)


def smallest_two_first(t: Sequence) -> Pl:
    """Ray groups combined smallest-total pair first (ties by ray index): symmetric under ray
    relabelling away from ties.  Equals Balance moved OUT by min(t) along the largest ray."""
    order = tuple(sorted(range(3), key=lambda i: (t[i], i)))
    return ray_grouped(t, order)


# ----------------------------------------------------------------------------------------------
# Automorphisms of (T, (.))
# ----------------------------------------------------------------------------------------------
def apply_automorphism(x: Pl, perm: Sequence[int], scale=1) -> Pl:
    """(perm, scale) with perm a permutation of {0,1,2} and scale > 0: send (s, r) -> (perm[s], scale * r)."""
    if x.mag == 0:
        return ZERO
    return Pl(perm[x.ray], x.mag * scale)


def automorphism_images(xs: Iterable[Pl], perm, scale=1) -> list[Pl]:
    return [apply_automorphism(x, perm, scale) for x in xs]


# ----------------------------------------------------------------------------------------------
# The centre of the spectrum
# ----------------------------------------------------------------------------------------------
def spectrum_center(t: Sequence[int]) -> Pl:
    """The point of R(t) nearest to Balance (ties: smaller magnitude, then lower ray index).

    Every point of R(t) has magnitude parity S (mod 2).  If Balance already has that parity it IS the
    centre; otherwise (this forces min(t) >= 1) the nearest admissible points are Balance -/+ 1 on the
    leading ray and we take the smaller.  Depends only on the totals, so it is order- and
    partition-independent and parallel by the totals homomorphism.  For a unit multiset it is a genuine
    bracketing result; for general multisets it satisfies the necessary conditions only."""
    if not all(_integral(v) for v in t):
        return balance_from_totals(t)             # no parity for rational/real magnitudes: Balance is in R(t)
    S = sum(t)
    order = sorted(range(3), key=lambda i: (-t[i], i))
    r1, B = order[0], t[order[0]] - t[order[1]]
    if (B - S) % 2 == 0:
        return mk(r1, B)
    return mk(r1, B - 1) if B >= 1 else mk(r1, 1)
