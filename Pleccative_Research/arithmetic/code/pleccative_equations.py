"""Exact inverse equations, without illicit associative 'subtraction'."""
from dataclasses import dataclass
from pleccative_core import Pl, ZERO, div


def combine_preimages(b: Pl, c: Pl) -> tuple[Pl, ...]:
    """All z satisfying z ⊙ b = c, by exhaustive ray comparison."""
    if not b.mag:
        return (c,)
    if not c.mag:
        return tuple(Pl(r, b.mag) for r in range(3) if r != b.ray)
    if c.ray != b.ray:
        return (Pl(c.ray, b.mag + c.mag),)
    if c.mag >= b.mag:
        return (Pl(b.ray, c.mag - b.mag),)
    return tuple(Pl(r, b.mag - c.mag) for r in range(3) if r != b.ray)


@dataclass(frozen=True)
class Solutions:
    values: tuple[Pl, ...] = ()
    universal: bool = False


def solve_linear(a: Pl, b: Pl, c: Pl) -> Solutions:
    """Solve (a*x) ⊙ b = c over exact rational Arms numbers.

    a=0 yields every x or no x. Otherwise multiplication by a is a bijection.
    """
    if not a.mag:
        return Solutions(universal=b == c)
    return Solutions(tuple(div(z, a) for z in combine_preimages(b, c)))
