"""Exact tripod transitions. No rounding or sampling on the query domain.

An affine piece maps input radius u to (ray, slope*u + intercept).
Each piece starts at 'lo' and ends at the next start, or infinity.
Adjacent formulas agree at their common endpoint as tripod points.
"""
from __future__ import annotations

from bisect import bisect_right
from dataclasses import dataclass, field
from fractions import Fraction
from pleccative_core import Pl, ZERO


class PieceLimit(RuntimeError):
    pass


@dataclass(frozen=True, slots=True)
class Piece:
    lo: int | Fraction
    ray: int
    slope: int
    intercept: int | Fraction

    def at(self, r):
        return Pl(self.ray, self.slope*r + self.intercept)


def _append(row, piece, limit):
    if row:
        last = row[-1]
        if (last.ray, last.slope, last.intercept) == (piece.ray, piece.slope, piece.intercept):
            return
    if len(row) >= limit:
        raise PieceLimit("piece budget per input ray exceeded")
    row.append(piece)


def _limit(limit):
    if type(limit) is not int or limit < 1:
        raise ValueError("piece budget must be positive")


@dataclass(frozen=True, slots=True)
class Transition:
    rows: tuple
    starts: tuple = field(init=False, repr=False, compare=False)

    def __post_init__(self):
        if len(self.rows) != 3:
            raise ValueError("a tripod map has three input rays")
        keys = []
        for r, row in enumerate(self.rows):
            if not row or row[0].lo != 0 or row[-1].slope != 1 or row[-1].ray != r:
                raise ValueError("invalid branch endpoints or tail")
            for i, p in enumerate(row):
                if p.slope not in (-1,1) or type(p.lo) not in (int,Fraction):
                    raise ValueError("invalid affine piece")
                val = p.at(p.lo)
                if i and (p.lo <= row[i-1].lo or row[i-1].at(p.lo) != val):
                    raise ValueError("unordered or discontinuous branch")
                if not i and val != self.rows[0][0].at(0):
                    raise ValueError("branches disagree at the origin")
            keys.append(tuple(p.lo for p in row))
        object.__setattr__(self, "starts", tuple(keys))

    @classmethod
    def identity(cls):
        return cls(tuple((Piece(0,r,1,0),) for r in range(3)))

    @classmethod
    def atom(cls, x):
        if not isinstance(x, Pl):
            raise TypeError("expected Pl")
        if not x.mag:
            return cls.identity()
        return cls(tuple((Piece(0,r,1,x.mag),) if r == x.ray else
                         (Piece(0,x.ray,-1,x.mag),Piece(x.mag,r,1,-x.mag)) for r in range(3)))

    def __call__(self, x):
        if not isinstance(x, Pl):
            raise TypeError("expected Pl")
        r, m = x
        return self.rows[r][bisect_right(self.starts[r],m)-1].at(m)

    @property
    def size(self):
        return sum(map(len, self.rows))

    def then(self, other, *, max_pieces=100_000):
        """Apply this transition first, then other. Equivalent to concatenating chunks."""
        _limit(max_pieces)
        result = []
        for row in self.rows:
            dst = []
            for i, a in enumerate(row):
                upper = row[i+1].lo if i+1 < len(row) else None
                line, starts = other.rows[a.ray], other.starts[a.ray]
                # Right-hand image at a lower endpoint of a decreasing piece
                # belongs to the interval BELOW its value at that endpoint.
                start_value = a.slope*a.lo + a.intercept
                j = bisect_right(starts, start_value)-1
                if a.slope == -1 and starts[j] == start_value:
                    j -= 1
                lower = a.lo
                while True:
                    b = line[j]
                    _append(dst, Piece(lower, b.ray, a.slope*b.slope,
                                       b.slope*a.intercept+b.intercept), max_pieces)
                    if a.slope == 1:
                        if j+1 == len(line):
                            break
                        cut = starts[j+1]-a.intercept
                    else:
                        if not j:
                            break
                        cut = a.intercept-starts[j]
                    if upper is not None and cut >= upper:
                        break
                    lower, j = cut, j+a.slope
            result.append(tuple(dst))
        return Transition(tuple(result))


def compile_transition(values, *, max_pieces=100_000):
    """Balanced composition, merging maximal consecutive equal-ray runs first.

    This groups transition functions, never the nonassociative input values.
    A guard applies to intermediate as well as final rows.
    """
    _limit(max_pieces)
    runs = []
    for x in values:
        if not isinstance(x, Pl):
            raise TypeError("expected Pl")
        if not x.mag:
            continue
        if runs and runs[-1].ray == x.ray:
            runs[-1] = Pl(x.ray, runs[-1].mag+x.mag)
        else:
            runs.append(x)
    if max_pieces == 1 and runs:
        raise PieceLimit("single-step map needs two pieces on an opposite ray")
    def build(lo,hi):
        if lo == hi:
            return Transition.identity()
        if hi == lo+1:
            return Transition.atom(runs[lo])
        mid = (hi+lo)//2
        return build(lo,mid).then(build(mid,hi),max_pieces=max_pieces)
    return build(0,len(runs))


def prefix_deficits(values):
    """D_r = max over prefixes of (prefix mass - 2 * prefix ray-r total)."""
    drift = [0,0,0]
    past = [0,0,0]
    for x in values:
        for r in range(3):
            drift[r] += x.mag if x.ray == r else -x.mag
            past[r] = max(past[r],-drift[r])
    return tuple(past),tuple(drift)


def tent_chunk(k):
    """2k leaves with 2^k affine legs on the plus-input interval [0,2^k]."""
    if type(k) is not int or k < 0:
        raise ValueError("invalid depth")
    return tuple(x for j in range(k) for x in
                 (Pl(1,1<<(k-1-j)), Pl(2 if j%2==0 else 0,1<<(k-1-j))))


@dataclass(frozen=True, slots=True)
class UnitWalk:
    """A 3-bit code per unit edge, plus a common origin and three edge counts.

    The code records the output ray (0,1,2) and a direction (outward/inward).
    Decoding restores the coalesced map for repeated logarithmic-time queries.
    """
    origin: Pl
    lengths: tuple
    payload: bytes

    @classmethod
    def encode(cls, transition, *, max_edges=10_000_000):
        if type(max_edges) is not int or max_edges < 1:
            raise ValueError("edge budget must be positive")
        lengths = tuple(row[-1].lo for row in transition.rows)
        if any(type(n) is not int for n in lengths):
            raise ValueError("integer-grid map required")
        edge_count = sum(lengths)
        if edge_count > max_edges:
            raise PieceLimit("unit-walk edge budget exceeded")
        out = bytearray()
        buf = bits = 0
        for row in transition.rows:
            for a,b in zip(row,row[1:]):
                if type(a.lo) is not int or type(a.intercept) is not int:
                    raise ValueError("integer-grid map required")
                code = 2*a.ray + int(a.slope == -1)
                for _ in range(b.lo-a.lo):
                    buf |= code << bits
                    bits += 3
                    if bits >= 8:
                        out.append(buf & 255)
                        bits -= 8
                        buf >>= 8
        if bits:
            out.append(buf)
        return cls(transition(ZERO),lengths,bytes(out))

    def decode(self):
        if len(self.lengths) != 3 or any(type(n) is not int or n < 0 for n in self.lengths):
            raise ValueError("invalid edge counts")
        if len(self.payload) != (3*sum(self.lengths)+7)//8:
            raise ValueError("payload length mismatch")
        source = iter(self.payload)
        buf = bits = 0
        rows = []
        for r,n in enumerate(self.lengths):
            point, row = self.origin, []
            for i in range(n):
                if bits < 3:
                    buf |= next(source) << bits
                    bits += 8
                code, buf, bits = buf & 7, buf >> 3, bits-3
                ray, slope = code//2, 1-2*(code%2)
                if ray > 2 or (point.mag and point.ray != ray):
                    raise ValueError("invalid walk edge")
                p = Piece(i,ray,slope,point.mag-slope*i)
                point = p.at(i+1)
                _append(row,p,n+1)
            if point.mag and point.ray != r:
                raise ValueError("wrong tail ray")
            _append(row,Piece(n,r,1,point.mag-n),n+1)
            rows.append(tuple(row))
        if buf:
            raise ValueError("nonzero padding")
        return Transition(tuple(rows))
