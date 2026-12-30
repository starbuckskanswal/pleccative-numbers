"""Exact attainable results for finite Arms sums, with counts and certificates.

"ordered": all parenthesizations preserving input order (Catalan many).
"free": all unordered rooted full binary trees on LABELLED input occurrences
((2n-3)!! many). Duplicate values are distinct occurrences. Counts refer to
uniform distributions over these trees, not random reduction schedules.
The empty sum has one tree, value zero. No partial answers on budget failure.
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from math import gcd, lcm
from typing import Iterable

from pleccative_core import Pl, ZERO, balance, combine, distance, totals
from pleccative_theory import in_region, region_size, region_points

# A certificate is an input index or a pair of certificates; None is empty.
Tree = int | tuple | None


class SpectrumBudgetExceeded(RuntimeError):
    """The exact enumeration has exceeded an explicit resource budget."""


@dataclass(frozen=True)
class Entry:
    count: int
    witness: Tree


@dataclass(frozen=True)
class Spectrum:
    inputs: tuple[Pl, ...]
    mode: str
    entries: dict[Pl, Entry]
    subproblems: int
    pair_evaluations: int

    @property
    def values(self):
        return frozenset(self.entries)

    @property
    def tree_count(self):
        return sum(entry.count for entry in self.entries.values())

    def nearest_balance(self) -> Pl:
        b = balance(self.inputs)
        return min(self.entries, key=lambda y: (distance(y, b), y.mag, y.ray))

    def probability(self, y: Pl) -> Fraction:
        return Fraction(self.entries[y].count, self.tree_count) if y in self.entries else Fraction(0)

    def certificate(self, y: Pl) -> str:
        return render_witness(self.entries[y].witness, self.inputs)


def evaluate_witness(tree: Tree, inputs: tuple[Pl, ...]) -> tuple[Pl, tuple[int, ...]]:
    """Return the value and used input indices, in leaf order."""
    if tree is None:
        return ZERO, ()
    if isinstance(tree, int):
        if not 0 <= tree < len(inputs):
            raise ValueError("certificate leaf out of range")
        return inputs[tree], (tree,)
    a, ia = evaluate_witness(tree[0], inputs)
    b, ib = evaluate_witness(tree[1], inputs)
    return combine(a, b), ia + ib


def render_witness(tree: Tree, inputs: tuple[Pl, ...]) -> str:
    if tree is None:
        return "0"
    if isinstance(tree, int):
        return repr(inputs[tree])
    return f"({render_witness(tree[0], inputs)} ⊙ {render_witness(tree[1], inputs)})"


def exact_spectrum(values: Iterable[Pl], *, mode="free", max_pairs=2_000_000,
                   max_states=300_000) -> Spectrum:
    """Exact DP with one witness and number of trees per distinct value.

    Free mode partitions occurrence bitmasks; ordered mode partitions intervals.
    Counts are arbitrary precision. Inputs are deliberately capped (18 free,
    80 ordered) because exact search is not a large-array reduction algorithm.
    """
    xs = tuple(values)
    if any(not isinstance(x, Pl) for x in xs):
        raise TypeError("spectrum inputs must be Pl values")
    if mode not in ("free", "ordered"):
        raise ValueError("mode must be free or ordered")
    if type(max_pairs) is not int or type(max_states) is not int or min(max_pairs, max_states) < 1:
        raise ValueError("budgets must be positive integers")
    n = len(xs)
    if n > (18 if mode == "free" else 80):
        raise SpectrumBudgetExceeded(f"{n} inputs exceed the {mode} mode limit")
    if not n:
        return Spectrum(xs, mode, {ZERO: Entry(1, None)}, 1, 0)

    states = pairs = 0
    dp = {}

    def save(key, row):
        nonlocal states
        states += len(row)
        if states > max_states:
            raise SpectrumBudgetExceeded(f"value-state budget exceeded ({max_states})")
        dp[key] = row

    def merge(row, left, right):
        nonlocal pairs
        for a, ea in left.items():
            for b, eb in right.items():
                pairs += 1
                if pairs > max_pairs:
                    raise SpectrumBudgetExceeded(f"pair-evaluation budget exceeded ({max_pairs})")
                y = combine(a, b)
                count = ea.count * eb.count
                if y in row:
                    old = row[y]
                    row[y] = Entry(old.count + count, old.witness)
                else:
                    if states + len(row) + 1 > max_states:
                        raise SpectrumBudgetExceeded(f"value-state budget exceeded ({max_states})")
                    row[y] = Entry(count, (ea.witness, eb.witness))

    if mode == "free":
        full = (1 << n) - 1
        for mask in range(1, full + 1):
            anchor = mask & -mask
            if mask == anchor:
                i = mask.bit_length() - 1
                save(mask, {xs[i]: Entry(1, i)})
                continue
            row = {}
            rest = mask ^ anchor
            # Choose a nonempty right subset of the bits other than anchor.
            right = rest
            while right:
                merge(row, dp[mask ^ right], dp[right])
                right = (right - 1) & rest
            save(mask, row)
        final = dp[full]
    else:
        for i, x in enumerate(xs):
            save((i, i + 1), {x: Entry(1, i)})
        for length in range(2, n + 1):
            for lo in range(n - length + 1):
                hi = lo + length
                row = {}
                for k in range(lo + 1, hi):
                    merge(row, dp[lo, k], dp[k, hi])
                save((lo, hi), row)
        final = dp[0, n]
    return Spectrum(xs, mode, final, len(dp), pairs)


def magnitude_quantum(values: Iterable[Pl]) -> Fraction:
    """Greatest common rational unit q of input magnitudes; q=1 for all zeros."""
    ms = [Fraction(x.mag) for x in values if x.mag]
    if not ms:
        return Fraction(1)
    denom = lcm(*(m.denominator for m in ms))
    return Fraction(gcd(*(int(m * denom) for m in ms)), denom)


def lattice_totals(values: Iterable[Pl]):
    xs = tuple(values)
    q = magnitude_quantum(xs)
    return q, tuple(int(Fraction(t) / q) for t in totals(xs))


def in_lattice_region(values: Iterable[Pl], y: Pl) -> bool:
    """Stronger necessary condition than raw rational ray inequalities.

    Scale by the gcd q, then use the integer region and parity. Exact for
    equal nonzero magnitudes (zeros may be ignored).
    """
    q, t = lattice_totals(values)
    m = Fraction(y.mag) / q
    return m.denominator == 1 and in_region(t, Pl(y.ray, m.numerator), integer_elements=True)


def lattice_region(values: Iterable[Pl], *, max_points=100_000):
    q, t = lattice_totals(values)
    if region_size(t) > max_points:
        raise SpectrumBudgetExceeded("lattice region too large to enumerate")
    return frozenset(Pl(y.ray, q * y.mag) for y in region_points(t))


def left_fold(values: Iterable[Pl], initial=ZERO) -> Pl:
    for x in values:
        initial = combine(initial, x)
    return initial


def distinguishing_chunk(bits: Iterable[int]) -> tuple[Pl, ...]:
    """Each bit chooses the final ray of a two-element unit block.

    Probe + (2*j+1) (j zero-based) recovers bit j from the output ray.
    Every chunk has identical ray totals for a given length.
    """
    out = []
    for bit in bits:
        if type(bit) is not int or bit not in (0, 1):
            raise ValueError("bits must be 0 or 1")
        out.extend((Pl(2 - bit, 1), Pl(1 + bit, 1)))
    return tuple(out)


def decode_chunk_probe(chunk: tuple[Pl, ...], index: int) -> int:
    if not 0 <= index < len(chunk) // 2:
        raise IndexError(index)
    result = left_fold(chunk, Pl(0, 2 * index + 1))
    if result.mag != 1 or result.ray not in (1, 2):
        raise ValueError("not a valid distinguishing chunk")
    return result.ray - 1


def partition_instance(weights: Iterable[int]) -> tuple[Pl, ...]:
    """Reduction from PARTITION to zero attainability (free order).
    
    For positive integer weights w_i summing to W, append |W and -W
    to the +w_i inputs. Zero is attainable iff some subset sums to W/2.
    """
    weights = tuple(weights)
    if not weights or any(type(w) is not int or w <= 0 for w in weights):
        raise ValueError("PARTITION requires nonempty positive integer weights")
    total = sum(weights)
    return tuple(Pl(0, w) for w in weights) + (Pl(1, total), Pl(2, total))
