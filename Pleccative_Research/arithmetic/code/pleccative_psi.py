"""
pleccative_psi.py -- the psi object:  psi[+a, -b, |c]  = exactly ONE magnitude for each of the three rays.

Notation and convention
  Written order is [+, -, |] (Doc 2's (P, N, Q) and the proposal's [+a, -b, |c]); the rest of this code base
  indexes rays (+, |, -) = (0, 1, 2).  Psi stores NAMED fields (plus, minus, bar) so the two orders are never mixed;
  `from_totals` / `totals` convert to and from the code's index order.

What it is mathematically
  psi(X) = the ray totals of a multiset X of pleccative numbers.  psi(X + Y) = psi(X) + psi(Y) (componentwise), so psi is a
  monoid homomorphism from multisets to (N^3, +) -- associative and commutative even though (.) is not.  The following functions of ray totals factor through psi (not every order-independent multiset statistic):
        Balance, Tug, ray-grouped bracketing, the spectrum centre ...  are functions  psi -> T.
  psi is also the natural input type for any proposed combination rule that takes strictly one value per ray.
"""
from __future__ import annotations

import re
from dataclasses import dataclass
from fractions import Fraction
from typing import Iterable

from pleccative_core import NEG, PLEC, POS, Pl, balance_from_totals, format_mag, tug_from_totals, totals
from pleccative_theory import (gap_bound, in_region, ray_grouped, region_points, region_size, smallest_two_first,
                               spectrum_center)

_ENTRY = re.compile(r"\s*([+\-|])\s*([0-9]+(?:\.[0-9]+)?)\s*\Z")


def _clean(m, name: str):
    tm = type(m)
    if tm is Fraction:
        if m.denominator == 1:
            m = m.numerator
    elif tm is not int:
        raise TypeError(f"psi magnitude {name} must be an int or Fraction, got {tm.__name__}")
    if m < 0:
        raise ValueError(f"psi magnitude {name} must be non-negative")
    return m


@dataclass(frozen=True, slots=True)
class Psi:
    plus: int | Fraction = 0       # total on the + ray
    minus: int | Fraction = 0      # total on the - ray
    bar: int | Fraction = 0        # total on the | ray

    def __post_init__(self) -> None:
        for name in ("plus", "minus", "bar"):
            object.__setattr__(self, name, _clean(getattr(self, name), name))

    # ---------------- construction / conversion ----------------
    @classmethod
    def from_totals(cls, t) -> "Psi":
        """t in the CODE's index order (+, |, -)."""
        if len(t) != 3:
            raise ValueError("expected exactly three ray totals")
        return cls(plus=t[POS], bar=t[PLEC], minus=t[NEG])

    @classmethod
    def of(cls, numbers: Iterable[Pl]) -> "Psi":
        """psi of a multiset of pleccative numbers (their ray totals)."""
        return cls.from_totals(totals(numbers))

    @classmethod
    def parse(cls, text: str) -> "Psi":
        """'psi[+3, -4, |5]' / 'ψ[|5,+3,-4]' / '[+3,-4,|5]': STRICT -- each of the three signs exactly once, any order."""
        body = text.strip()
        for prefix in ("ψ", "psi", "Psi"):
            if body.startswith(prefix):
                body = body[len(prefix):].lstrip()
                break
        if not (body.startswith("[") and body.endswith("]")):
            raise ValueError(f"psi must be written [+a, -b, |c], got {text!r}")
        parts = body[1:-1].split(",")
        vals: dict[str, Fraction | int] = {}
        for p in parts:
            m = _ENTRY.match(p)
            if not m:
                raise ValueError(f"bad psi entry {p.strip()!r} in {text!r}")
            sign, digits = m.groups()
            if sign in vals:
                raise ValueError(f"psi has two entries for the {sign!r} ray: {text!r}")
            f = Fraction(digits)
            vals[sign] = f.numerator if f.denominator == 1 else f
        if set(vals) != {"+", "-", "|"}:
            missing = sorted({"+", "-", "|"} - set(vals))
            raise ValueError(f"psi needs exactly one value per ray; missing {missing}: {text!r}")
        return cls(plus=vals["+"], minus=vals["-"], bar=vals["|"])

    def totals(self) -> list:
        """[t_+, t_|, t_-]: the code's index order."""
        return [self.plus, self.bar, self.minus]

    def __repr__(self) -> str:
        return f"ψ[+{format_mag(self.plus)}, -{format_mag(self.minus)}, |{format_mag(self.bar)}]"

    # ---------------- the monoid structure ----------------
    def __add__(self, other: "Psi") -> "Psi":
        if not isinstance(other, Psi):
            return NotImplemented
        return Psi(self.plus + other.plus, self.minus + other.minus, self.bar + other.bar)

    def __radd__(self, other):                    # lets sum(psis) start from 0
        return self if other == 0 else NotImplemented

    def mass(self):
        return self.plus + self.minus + self.bar

    def act(self, c: Pl) -> "Psi":
        """c . psi: multiplication by a pleccative number permutes the rays cyclically and scales magnitudes:
        psi(c . X) = c . psi(X).  (c = 0 gives the zero psi.)"""
        if c.mag == 0:
            return ZERO_PSI
        t = self.totals()
        out = [0, 0, 0]
        for ray in range(3):
            out[(ray + c.ray) % 3] = t[ray] * c.mag
        return Psi.from_totals(out)

    def permute(self, perm) -> "Psi":
        """Apply a ray permutation (an automorphism of (T, (.))): ray s of the input becomes ray perm[s]."""
        perm = tuple(perm)
        if len(perm) != 3 or any(type(r) is not int for r in perm) or set(perm) != {0, 1, 2}:
            raise ValueError("perm must be a permutation of (0,1,2)")
        t, out = self.totals(), [0, 0, 0]
        for s in range(3):
            out[perm[s]] = t[s]
        return Psi.from_totals(out)

    def reduce(self) -> "Psi":
        """Subtract the smallest component from all three.  Balance is unchanged (balanced-triple invariance);
        Tug is NOT (each balanced triple removed raises max(0, L-M-S) by one unit), and neither is the region."""
        k = min(self.totals())
        return Psi.from_totals([x - k for x in self.totals()])

    def is_balanced(self) -> bool:
        return self.plus == self.minus == self.bar

    # ---------------- functions psi -> T ----------------
    def balance(self) -> Pl:
        return balance_from_totals(self.totals())

    def tug(self) -> Pl:
        return tug_from_totals(self.totals())

    def ray_grouped(self, order=(0, 1, 2)) -> Pl:
        return ray_grouped(self.totals(), order)

    def smallest_first(self) -> Pl:
        return smallest_two_first(self.totals())

    def center(self) -> Pl:
        return spectrum_center(self.totals())

    # ---------------- what psi says about ALL bracketings of any multiset with this psi ----------------
    def gap_bound(self):
        """Every bracketing is within this tripod distance of Balance (the smallest ray total)."""
        return gap_bound(self.totals())

    def contains(self, y: Pl, *, integer_elements: bool | None = None) -> bool:
        """Can y be the value of some bracketing?  (necessary; sufficient for unit-magnitude elements)"""
        return in_region(self.totals(), y, integer_elements=integer_elements)

    def region(self) -> list[Pl]:
        return region_points(self.totals())

    def region_size(self) -> int:
        return region_size(self.totals())


ZERO_PSI = Psi()
