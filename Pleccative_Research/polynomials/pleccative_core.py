"""
pleccative_core.py -- shared semantics for the Arms model of Pleccative numbers.

NOTE: tag value == ray index (POS=0, PLEC=1, NEG=2) is hard-wired in pack/unpack and in the
batch kernels; changing the tag layout means editing those functions, not just constants.
Ray totals are indexed (+, |, -); Doc 2 writes them (P, N, Q) = (+, -, |).
"""
from __future__ import annotations

import re
from fractions import Fraction
from operator import itemgetter
from typing import Iterable, Sequence

POS, PLEC, NEG = 0, 1, 2                      # elements of Z/3
SIGN_CHAR = {POS: "+", PLEC: "|", NEG: "-"}
CHAR_SIGN = {"+": POS, "|": PLEC, "-": NEG}


class Pl(tuple):
    """A pleccative number (ray, magnitude) with its invariants ENFORCED AT CONSTRUCTION:
    ray in {0,1,2} (an int, not a bool); magnitude an int or Fraction >= 0 (never a float or numpy scalar);
    a Fraction with denominator 1 becomes an int; every zero collapses to ray 0, so Pl(1, 0) == ZERO.
    Still an immutable tuple (hashing, ordering, unpacking, pickling) with .ray / .mag accessors."""
    __slots__ = ()

    def __new__(cls, ray, mag):
        if type(ray) is not int or not 0 <= ray <= 2:
            raise ValueError(f"ray must be the int 0, 1 or 2 (tag 11 / other values are not rays), got {ray!r}")
        tm = type(mag)
        if tm is Fraction:
            if mag.denominator == 1:
                mag = mag.numerator
        elif tm is not int:
            raise TypeError(f"magnitude must be an int or Fraction (exact arithmetic), got {tm.__name__}")
        if mag < 0:
            raise ValueError("magnitude must be non-negative")
        if mag == 0:
            ray, mag = 0, 0
        return tuple.__new__(cls, (ray, mag))

    ray = property(itemgetter(0))
    mag = property(itemgetter(1))

    def __getnewargs__(self):                        # pickle / copy go through __new__(ray, mag)
        return tuple(self)

    def __repr__(self) -> str:                       # +3, |4, -5, +0.5, 0
        return "0" if self.mag == 0 else f"{SIGN_CHAR[self.ray]}{format_mag(self.mag)}"

    @property
    def is_zero(self) -> bool:
        return self.mag == 0


ZERO = Pl(0, 0)


def format_mag(m) -> str:
    """Exact text of a magnitude: integers as is, terminating fractions as decimals (0.5, 3.25 --
    re-parseable by parse_literal), other fractions as 'p/q' (NOT a literal)."""
    if isinstance(m, Fraction) and m.denominator != 1:
        d, a, b = m.denominator, 0, 0
        while d % 2 == 0:
            d //= 2; a += 1
        while d % 5 == 0:
            d //= 5; b += 1
        if d == 1:
            k = max(a, b)
            digits = str(m.numerator * 10 ** k // m.denominator).rjust(k + 1, "0")
            return f"{digits[:-k]}.{digits[-k:]}"
        return f"{m.numerator}/{m.denominator}"
    return str(m)


def mk(ray: int, mag) -> Pl:
    """Canonicalising constructor: every zero collapses to the single ZERO."""
    if mag < 0:
        raise ValueError("magnitude must be non-negative")
    return ZERO if mag == 0 else Pl(ray % 3, mag)


_DECIMAL = re.compile(r"[0-9]+(?:\.[0-9]+)?\Z")


def parse_literal(text: str) -> Pl:
    """'+3' -> Pl(0,3), '|4' -> Pl(1,4), '-5' -> Pl(2,5), '|0.5' -> Pl(1,1/2), '0' -> ZERO.
    Exact (Fraction) for decimals; ASCII digits only; no exponent notation."""
    if text == "0":
        return ZERO
    digits = text[1:]
    if len(text) < 2 or text[0] not in CHAR_SIGN or not (digits.isascii() and _DECIMAL.match(digits)):
        raise ValueError(f"bad pleccative literal {text!r}")
    f = Fraction(digits)
    return mk(CHAR_SIGN[text[0]], f.numerator if f.denominator == 1 else f)


def combine(a: Pl, b: Pl) -> Pl:
    """Binary Arms combination  a (.) b :  commutative, NOT associative, 0 is the identity."""
    if a.mag == 0:
        return b if b.mag else ZERO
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


def power(a: Pl, n: int) -> Pl:
    """Integer power in the cyclic group: ray * n (mod 3), magnitude ** n.  a**0 = +1 for a != 0;
    0**n = 0 for n > 0; 0**0 and 0**(-n) are undefined (ZeroDivisionError)."""
    if type(n) is not int:
        raise TypeError(f"exponent must be an int, got {type(n).__name__}")
    if a.mag == 0:
        if n > 0:
            return ZERO
        raise ZeroDivisionError(f"0 ** {n} is undefined")
    if n >= 0:
        return Pl((a.ray * n) % 3, a.mag ** n)
    q = Fraction(1, 1) / (Fraction(a.mag) ** (-n))
    return Pl((a.ray * n) % 3, int(q) if q.denominator == 1 else q)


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
    if type(ray) is not int or ray not in (POS, PLEC, NEG):
        raise ValueError(f"invalid ray {ray!r} (tag 11 is reserved)")
    mag = _int_mag(mag)
    if mag < 0:
        raise ValueError("magnitude must be non-negative")
    if mag == 0:
        return 0                              # canonical zero (kills -0 and |0)
    if mag > MAG_MASK:
        raise OverflowError(f"magnitude {mag} does not fit in 30 bits")
    return (ray << TAG_SHIFT) | mag


def _int_mag(m) -> int:
    """Exact integer magnitude or ValueError -- never silently truncate (int(Fraction) would)."""
    if isinstance(m, int) and not isinstance(m, bool):
        return m
    if isinstance(m, Fraction) and m.denominator == 1:
        return m.numerator
    raise ValueError(f"magnitude {m!r} is not an integer and cannot be packed")


def pack_pl(x: Pl) -> int:
    return pack(x.ray, _int_mag(x.mag))


def is_valid_word(w: int) -> bool:
    """True for a canonical number word (tag != 11, 32 bits)."""
    return type(w) is int and 0 <= w <= 0xFFFFFFFF and (w >> TAG_SHIFT) != 3 and (w == 0 or (w & MAG_MASK) != 0)


def unpack(w: int) -> Pl:
    if type(w) is not int or not 0 <= w <= 0xFFFFFFFF or (w >> TAG_SHIFT) == 3:
        raise ValueError(f"not a packed pleccative number: {w!r}")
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


def combine_packed_checked(a: int, b: int) -> int:
    """combine_packed with input validation (tag 11 / non-canonical words raise ValueError).  The unchecked
    kernel is the hot loop; validate whole arrays once with track2_parallel.assert_no_overflow instead."""
    for w in (a, b):
        if not is_valid_word(w):
            raise ValueError(f"not a canonical packed word: {w!r}")
    return combine_packed(a, b)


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
