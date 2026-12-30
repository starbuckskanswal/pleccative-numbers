"""
pleccative_core.py -- shared semantics for the Arms model of Pleccative numbers.
"""
from __future__ import annotations

from fractions import Fraction
from typing import Iterable, NamedTuple, Sequence

POS, PLEC, NEG = 0, 1, 2                      # elements of Z/3
SIGN_CHAR = {POS: "+", PLEC: "|", NEG: "-"}
CHAR_SIGN = {"+": POS, "|": PLEC, "-": NEG}


class Pl(NamedTuple):
    """A pleccative number: ray in {0,1,2}, magnitude >= 0.  Zero is Pl(0, 0)."""
    ray: int
    mag: int | Fraction

    def __repr__(self) -> str:                       # +3, |4, -5, 0
        return "0" if self.mag == 0 else f"{SIGN_CHAR[self.ray]}{self.mag}"

    @property
    def is_zero(self) -> bool:
        return self.mag == 0


ZERO = Pl(0, 0)


def mk(ray: int, mag) -> Pl:
    """Canonicalising constructor: every zero collapses to the single ZERO."""
    if mag < 0:
        raise ValueError("magnitude must be non-negative")
    return ZERO if mag == 0 else Pl(ray % 3, mag)


def parse_literal(text: str) -> Pl:
    """'+3' -> Pl(0,3), '|4' -> Pl(1,4), '-5' -> Pl(2,5), '0' -> ZERO."""
    if text == "0":
        return ZERO
    if len(text) < 2 or text[0] not in CHAR_SIGN or not text[1:].isdigit():
        raise ValueError(f"bad pleccative literal {text!r}")
    return mk(CHAR_SIGN[text[0]], int(text[1:]))


def combine(a: Pl, b: Pl) -> Pl:
    """Binary Arms combination  a (.) b :  commutative, NOT associative, 0 is the identity."""
    if a.mag == 0:
        return b
    if b.mag == 0:
        return a
    if a.ray == b.ray:
        return Pl(a.ray, a.mag + b.mag)
    if a.mag > b.mag:
        return Pl(a.ray, a.mag - b.mag)
    if b.mag > a.mag:
        return Pl(b.ray, b.mag - a.mag)
    return ZERO


def mul(a: Pl, b: Pl) -> Pl:
    """Cyclic multiplication: exponents add mod 3, magnitudes multiply. Associative, commutative."""
    if a.mag == 0 or b.mag == 0:
        return ZERO
    return Pl((a.ray + b.ray) % 3, a.mag * b.mag)


def div(a: Pl, b: Pl) -> Pl:
    """Cyclic division (undefined for b = 0). Magnitudes become Fractions when needed."""
    if b.mag == 0:
        raise ZeroDivisionError("pleccative division by zero")
    if a.mag == 0:
        return ZERO
    q = Fraction(a.mag, 1) / Fraction(b.mag, 1)
    return Pl((a.ray - b.ray) % 3, int(q) if q.denominator == 1 else q)


def distance(a: Pl, b: Pl) -> int | Fraction:
    """Intrinsic tripod metric: |m-n| on one ray, m+n across rays (0 lies on every ray)."""
    if a.mag == 0 or b.mag == 0 or a.ray != b.ray:
        return a.mag + b.mag
    return abs(a.mag - b.mag)


def totals(xs: Iterable[Pl]) -> list:
    t = [0, 0, 0]
    for x in xs:
        if x.mag:
            t[x.ray] += x.mag
    return t


def balance_from_totals(t: Sequence) -> Pl:
    """Balance (= Maxwell's flat Sigma): largest minus second largest, on the largest ray."""
    order = sorted(range(3), key=lambda i: t[i], reverse=True)
    big, mid = t[order[0]], t[order[1]]
    return ZERO if big == mid else Pl(order[0], big - mid)


def tug_from_totals(t: Sequence) -> Pl:
    """Tug (maximum cancellation): max(0, L - M - S) on the largest ray."""
    order = sorted(range(3), key=lambda i: t[i], reverse=True)
    r = t[order[0]] - t[order[1]] - t[order[2]]
    return Pl(order[0], r) if r > 0 else ZERO


def balance(xs: Iterable[Pl]) -> Pl:
    return balance_from_totals(totals(xs))


def tug(xs: Iterable[Pl]) -> Pl:
    return tug_from_totals(totals(xs))


TAG_SHIFT = 30
MAG_MASK = (1 << TAG_SHIFT) - 1               # 0x3FFFFFFF
TAG_MASK = 0xFFFFFFFF ^ MAG_MASK              # 0xC0000000
EMPTY = 0xFFFFFFFF                            # tag 11 -> can never be a number
TOMB = 0xFFFFFFFE                             # tag 11 -> can never be a number


def pack(ray: int, mag: int) -> int:
    if mag == 0:
        return 0                              # canonical zero (kills -0 and |0)
    if ray not in (POS, PLEC, NEG):
        raise ValueError(f"invalid ray {ray!r} (tag 11 is reserved)")
    if not 0 < mag <= MAG_MASK:
        raise OverflowError(f"magnitude {mag} does not fit in 30 bits")
    return (ray << TAG_SHIFT) | mag


def pack_pl(x: Pl) -> int:
    return pack(x.ray, int(x.mag))


def unpack(w: int) -> Pl:
    m = w & MAG_MASK
    return ZERO if m == 0 else Pl(w >> TAG_SHIFT, m)


def combine_packed(a: int, b: int) -> int:
    """Branch-light (.) on packed words.  Raises OverflowError on same-ray magnitude overflow."""
    ma = a & MAG_MASK
    if ma == 0:
        return b
    mb = b & MAG_MASK
    if mb == 0:
        return a
    if (a ^ b) < (1 << TAG_SHIFT):            # identical tags  <=>  XOR has no tag bits
        s = ma + mb
        if s > MAG_MASK:
            raise OverflowError("same-ray overflow in combine_packed")
        return (a & TAG_MASK) | s
    if ma > mb:
        return (a & TAG_MASK) | (ma - mb)
    if mb > ma:
        return (b & TAG_MASK) | (mb - ma)
    return 0


def packed_dist(a: int, b: int) -> int:
    """Tripod distance on packed words."""
    ma, mb = a & MAG_MASK, b & MAG_MASK
    if ma == 0 or mb == 0 or (a ^ b) >= (1 << TAG_SHIFT):
        return ma + mb
    return abs(ma - mb)


if __name__ == "__main__":
    one = lambda s: parse_literal(s)
    assert combine(combine(one("+1"), one("-1")), one("|1")) == one("|1")
    assert combine(one("+1"), combine(one("-1"), one("|1"))) == one("+1")
    assert balance([one("+1"), one("-1"), one("|1")]) == ZERO
    assert tug([one("+2"), one("-3"), one("|7")]) == one("|2")
    assert balance([one("+4"), one("-4"), one("|5")]) == one("|1")
    assert mul(one("-3"), one("-4")) == one("|12")
    assert unpack(combine_packed(pack_pl(one("+3")), pack_pl(one("|4")))) == one("|1")
    print("pleccative_core: OK")
