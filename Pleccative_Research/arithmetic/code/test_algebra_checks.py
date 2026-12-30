"""Machine checks of finite algebraic / combinatorial claims from Doc 1, and of the automorphism theorem."""
import itertools

import networkx as nx
import pytest

from pleccative_core import *

SIGNS = (0, 1, 2)            # + , | , -


# ---------------------------------------------------------------- Doc 1, Theorem 3.1(2)
def tables_with_identity_and_classical_neg():
    """Commutative sign tables with  + . s = s  and  - . - = +  : the free entries are  - . |  and  | . | ."""
    for nb, bb in itertools.product(SIGNS, repeat=2):
        t = {}
        for s in SIGNS:
            t[(0, s)] = t[(s, 0)] = s
        t[(2, 2)] = 0
        t[(2, 1)] = t[(1, 2)] = nb
        t[(1, 1)] = bb
        yield (nb, bb), t


def is_associative(t):
    return all(t[(t[(a, b)], c)] == t[(a, t[(b, c)])] for a, b, c in itertools.product(SIGNS, repeat=3))


def test_nine_classical_tables_only_one_is_associative_and_it_is_degenerate():
    tabs = list(tables_with_identity_and_classical_neg())
    assert len(tabs) == 9
    assoc = [(k, t) for k, t in tabs if is_associative(t)]
    assert [k for k, _ in assoc] == [(1, 1)]              # only  - . | = |  and  | . | = |  (every s . | = |)
    t = assoc[0][1]
    assert all(t[(s, 1)] == 1 for s in SIGNS)
    # that survivor has no unique division (| . | = | . - = | . + = |) and breaks distributivity over (.)
    assert len({t[(1, s)] for s in SIGNS}) == 1
    lhs = mul_via(t, Pl(1, 1), combine(Pl(0, 2), Pl(2, 1)))                       # |1 . (+2 (.) -1)
    rhs = combine(mul_via(t, Pl(1, 1), Pl(0, 2)), mul_via(t, Pl(1, 1), Pl(2, 1)))
    assert lhs == Pl(1, 1) and rhs == Pl(1, 3) and lhs != rhs                      # the |1 vs |3 example of Doc 1


def mul_via(table, a, b):
    return ZERO if a.mag == 0 or b.mag == 0 else Pl(table[(a.ray, b.ray)], a.mag * b.mag)


def test_cyclic_z3_table_is_the_unique_group_with_identity_plus():
    groups = []
    for entries in itertools.product(SIGNS, repeat=3):          # free entries of a commutative table: (|,|), (|,-), (-,-)
        t = {(0, s): s for s in SIGNS} | {(s, 0): s for s in SIGNS}
        t[(1, 1)], t[(1, 2)], t[(2, 1)], t[(2, 2)] = entries[0], entries[1], entries[1], entries[2]
        if not is_associative(t):
            continue
        if all(len({t[(a, s)] for s in SIGNS}) == 3 for a in SIGNS):      # every row a permutation: unique division
            groups.append(t)
    assert len(groups) == 1 and groups[0][(1, 1)] == 2 and groups[0][(2, 2)] == 1 and groups[0][(1, 2)] == 0


# ---------------------------------------------------------------- Doc 1, Theorem 3.1(3)
def test_link_of_the_origin_in_T_times_T_is_K33_and_nonplanar():
    # near (0,0) the product of two tripods is the cone over the join of two 3-point sets
    g = nx.Graph()
    g.add_edges_from((("a", i), ("b", j)) for i in range(3) for j in range(3))      # one edge per nonant
    assert g.number_of_nodes() == 6 and g.number_of_edges() == 9
    assert nx.is_isomorphic(g, nx.complete_bipartite_graph(3, 3))
    planar, _ = nx.check_planarity(g)
    assert planar is False                           # so no tame embedding of T x T in R^3 (link must embed in S^2)
    g.remove_edge(("a", 0), ("b", 0))
    assert nx.check_planarity(g)[0] is True          # K33 minus an edge IS planar: the obstruction is exactly K33


# ---------------------------------------------------------------- Automorphism theorem
def partial_automorphism_count(N):
    """Count bijections f of T_N = {0} u {(s,m): m <= N} with f(x (.) y) = f(x) (.) f(y) whenever x (.) y in T_N."""
    elems = [ZERO] + [Pl(s, m) for m in range(1, N + 1) for s in range(3)]
    idx = {e: i for i, e in enumerate(elems)}
    prod = {}
    for x in elems:
        for y in elems:
            z = combine(x, y)
            if z.mag <= N:
                prod[(idx[x], idx[y])] = idx[z]
    f, used, count = [None] * len(elems), set(), [0]

    def ok(i):
        for j in range(len(elems)):
            if f[j] is None:
                continue
            for a, b in ((i, j), (j, i)):
                z = prod.get((a, b))
                if z is not None and f[z] is not None:
                    if combine(elems[f[a]], elems[f[b]]) != elems[f[z]]:
                        return False
        return True

    def go(i):
        if i == len(elems):
            count[0] += 1
            return
        for c in range(len(elems)):
            if c in used:
                continue
            f[i] = c; used.add(c)
            if ok(i):
                go(i + 1)
            f[i] = None; used.discard(c)

    go(0)
    return count[0]


@pytest.mark.parametrize("N", [2, 3, 4])
def test_automorphisms_of_truncations_are_exactly_the_six_ray_permutations(N):
    # on the integer truncation the scale factors are not available (they leave T_N), leaving S_3
    assert partial_automorphism_count(N) == 6
