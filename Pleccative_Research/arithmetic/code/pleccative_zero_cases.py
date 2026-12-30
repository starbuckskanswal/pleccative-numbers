"""Explicit witnesses for homogeneous and consecutive-ray special cases.

The returned certificates use the original leaf indices. A False answer is
definitive in the advertised family. Outside it we raise UnsupportedFamily.
"""
from dataclasses import dataclass
from fractions import Fraction
from pleccative_core import Pl, ZERO, combine, totals


class UnsupportedFamily(ValueError):
    pass


@dataclass(frozen=True)
class ZeroCertificate:
    possible: bool
    tree: int | tuple | None
    explanation: str


def verify_zero(xs, tree, *, ordered=False):
    """Stack-safe check of the leaf set, order if requested, and final value."""
    xs = tuple(xs)
    if tree is None:
        return not xs
    seen = set()
    work, results = [(tree, False)], []
    while work:
        node, ready = work.pop()
        if type(node) is int:
            if not 0 <= node < len(xs) or node in seen or (ordered and node != len(seen)):
                return False
            seen.add(node)
            results.append(xs[node])
        elif type(node) is not tuple or len(node) != 2:
            return False
        elif ready:
            b, a = results.pop(), results.pop()
            results.append(combine(a, b))
        else:
            work.extend([(node, True), (node[1], False), (node[0], False)])
    return len(seen) == len(xs) and results == [ZERO]


def _join(items):
    group = None
    for item in items:
        if item is not None:
            group = item if group is None else (group, item)
    return group


def _checked(values):
    xs = tuple(values)
    if any(not isinstance(x, Pl) for x in xs):
        raise TypeError("expected Pl values")
    return xs


def ordered_equal(values):
    """Linear-time zero certificate for any ordered equal-magnitude word.

    Cancel adjacent unequal letters, switching to two-colour cancellation
    as soon as a ray holds half the remaining letters. Zeros are retained.
    """
    xs = _checked(values)
    if len({x.mag for x in xs if x.mag}) > 1:
        raise UnsupportedFamily("requires equal nonzero magnitudes")
    counts = [0, 0, 0]
    leaves, zeros = [], None
    for i, x in enumerate(xs):
        if not x.mag:
            zeros = _join((zeros, i))
        else:
            leaves.append((x.ray, _join((zeros, i))))
            counts[x.ray] += 1
            zeros = None
    if not leaves:
        return ZeroCertificate(True, zeros, "only zero leaves")
    if zeros is not None:
        r, t = leaves[-1]
        leaves[-1] = r, (t, zeros)
    n = len(leaves)
    if n % 2 or 2 * max(counts) > n:
        return ZeroCertificate(False, None, "parity or majority obstruction")
    stack, pending = [], None
    for r, tree in leaves:
        tree, pending = _join((pending, tree)), None
        major = counts.index(max(counts)) if 2 * max(counts) == n else None
        match = bool(stack) and (stack[-1][0] != r if major is None
                                 else (stack[-1][0] == major) != (r == major))
        if match:
            s, left = stack.pop()
            pending = (left, tree)
            counts[r] -= 1
            counts[s] -= 1
            n -= 2
        else:
            stack.append((r, tree))
    if stack or n:
        raise ArithmeticError("cancellation invariant failed")
    return ZeroCertificate(True, pending, "adjacent cancellations in original order")


def free_fine_ray(values):
    """Free order with a whole ray of identical fine units.

    All other magnitudes must be integer multiples of that unit. Two rays,
    an empty multiset, and exact equality of the largest and the remaining
    totals are handled directly. No unrestricted search is performed.
    """
    xs = _checked(values)
    groups = [[i for i,x in enumerate(xs) if x.mag and x.ray == r] for r in range(3)]
    zeros = _join(i for i,x in enumerate(xs) if not x.mag)
    t = totals(xs)
    if 2 * max(t) == sum(t):
        a, b, c = sorted(range(3), key=lambda r: -t[r])
        tree = _join((_join(groups[a]), _join(groups[b]), _join(groups[c]), zeros))
        return ZeroCertificate(True, tree, "largest total equals the two others combined")
    if min(t) == 0:
        return ZeroCertificate(False, None, "unequal two-ray totals")
    q = min(x.mag for x in xs if x.mag)
    fine = next((r for r in range(3) if all(xs[i].mag == q for i in groups[r])), None)
    if fine is None or any(x.mag % q for x in xs):
        raise UnsupportedFamily("requires one entire ray of common fine units")
    a = fine
    b, c = (j for j in range(3) if j != a)
    A, B, C = (int(Fraction(t[j]) / q) for j in (a, b, c))
    if (A+B+C) % 2 or 2 * max(A,B,C) > A+B+C:
        return ZeroCertificate(False, None, "scaled parity or triangle obstruction")
    m = (A+B-C)//2
    left = _join((_join(groups[b]), _join(groups[a][:m])))
    right = _join((_join(groups[c]), _join(groups[a][m:])))
    return ZeroCertificate(True, _join((left, right, zeros)), "split the fine ray to equalize the two residuals")
