"""Requirement tests (G1-G5, R-core, R-c, R-p, R-h, maths acceptance).  Run: pytest -q test_requirements.py"""
import itertools, math, multiprocessing as mp, random
from array import array
from fractions import Fraction

import pytest

from pleccative_core import *
import pleccative_core as core
import track1_compiler as c
import track2_parallel as t2
import track3_hashtable as h

L = parse_literal
RNG = random.Random(11)


def rand_pl(lo=0, hi=9):
    return mk(RNG.randrange(3), RNG.randint(lo, hi))


# ------------------------------------------------------------------ core
def test_pack_rejects_fractions():                                    # R-core-1 / C1
    with pytest.raises(ValueError):
        pack_pl(Pl(0, Fraction(1, 2)))
    assert pack_pl(Pl(1, Fraction(6, 2))) == pack(1, 3)


@pytest.mark.parametrize("w", [EMPTY, TOMB, 0xC0000005, -1, 1 << 32])
def test_unpack_rejects_bad_words(w):                                 # R-core-2 / C3
    with pytest.raises(ValueError):
        unpack(w)


def test_no_noncanonical_zero():                                      # R-core-3
    assert combine(Pl(1, 0), Pl(2, 0)) == ZERO
    assert combine(Pl(1, 0), ZERO) == ZERO


def test_packed_matches_reference():                                  # R-core-4
    for _ in range(20000):
        a, b = rand_pl(), rand_pl()
        assert unpack(combine_packed(pack_pl(a), pack_pl(b))) == combine(a, b)
        assert packed_dist(pack_pl(a), pack_pl(b)) == distance(a, b)


def test_parse_literal_ascii_only():                                  # R-core-5
    for bad in ("+٣", "+²", "+", "3", "+-3", "+3.5.1", "+3e2"):
        with pytest.raises(ValueError):
            parse_literal(bad)


# ------------------------------------------------------------------ algebra (G1) + maths acceptance
def test_nonassociative_witness_and_identity():
    a, b, d = L("+1"), L("-1"), L("|1")
    assert combine(combine(a, b), d) != combine(a, combine(b, d))
    for _ in range(5000):
        x, y = rand_pl(), rand_pl()
        assert combine(x, y) == combine(y, x) and combine(x, ZERO) == x


def test_distributivity_and_balance_laws():
    for _ in range(20000):
        k = mk(RNG.randrange(3), RNG.randint(0, 6))
        xs = [rand_pl(0, 6) for _ in range(RNG.randint(1, 5))]
        assert mul(k, balance(xs)) == balance([mul(k, x) for x in xs])
        t = [RNG.randint(0, 20) for _ in range(3)]
        m = RNG.randint(0, min(t))
        assert balance_from_totals(t) == balance_from_totals([v - m for v in t])   # balanced triple invariance
        s = sorted(t, reverse=True)
        tg, bl = tug_from_totals(t), balance_from_totals(t)
        assert tg.mag <= bl.mag and (s[2] != 0 or tg == bl)                       # Tug <= Balance, equal if S = 0


def test_bracket_gap_theorem_3_4():
    for _ in range(20000):
        xs = [rand_pl(1, 9) for _ in range(3)]
        flat = balance(xs)
        for p in itertools.permutations(xs):
            d = distance(combine(combine(p[0], p[1]), p[2]), flat)
            assert d <= min(x.mag for x in xs)
            if len({x.ray for x in xs}) == 3:
                assert d == min(x.mag for x in xs)                 # Doc 2: "exactly C"


def test_doc_examples():
    assert tug([L("+2"), L("-3"), L("|7")]) == L("|2")
    assert balance([L("+3"), L("-4"), L("|5")]) == L("|1") and tug([L("+3"), L("-4"), L("|5")]) == ZERO
    assert balance([L("+4"), L("-4"), L("|5")]) == L("|1")
    assert combine(L("+3"), L("|4")) == L("|1")


# ------------------------------------------------------------------ compiler
def test_parse_expr_consumes_all_input():                             # R-c-1
    for bad in ("+1; +2", "+1;", "+1 +2"):
        with pytest.raises(c.PlecError):
            c.parse_expr(bad)


def test_vm_malformed_bytecode():                                     # R-c-2
    for code in ([("PUSH", L("+3")), ("PUSH", L("|5")), ("FOO", 2)],
                 [("PUSH", L("+3")), ("BALANCE", 0)],
                 [("PUSH", L("+3")), ("BALANCE", 2)],
                 [("COMBINE",)], [], [("PUSH", L("+3")), ("PUSH", L("+3"))]):
        with pytest.raises(c.PlecError):
            c.vm(code)


def test_error_contract_identical_across_evaluators():                # R-c-3
    for src in ("q;", "+1 / 0;"):
        t = c.parse_expr(src.rstrip(";"))
        for ev in (c.eval_rec, c.eval_iter, lambda n: c.vm(c.compile_bc(n))):
            with pytest.raises(c.PlecError):
                ev(t)


def test_canonicalize_idempotent_and_op_sensitive():                  # R-c-4
    bal = c.NAry("balance", (c.Var("a"), c.Var("b")))
    tg = c.NAry("tug", (c.Var("a"), c.Var("b")))
    assert c.canonicalize(c.Combine(bal, tg)) == c.canonicalize(c.Combine(tg, bal))
    for _ in range(300):
        t = c.random_tree(RNG, 4)
        assert c.canonicalize(c.canonicalize(t)) == c.canonicalize(t)


def test_unparse_parse_roundtrip_with_div_var_fraction():             # R-c-5
    t = c.constant_fold(c.parse_expr("(+1 / +2) * -3"))
    assert isinstance(t, c.Lit)
    assert c.eval_rec(c.parse_expr(c.unparse(t))) == t.value
    t2 = c.parse_expr("(a <+> (b / |3)) * balance(a, b, +1)")
    assert c.parse_expr(c.unparse(t2)) == t2


def test_deep_nesting():                                              # R-c-6
    deep = c.Lit(Pl(0, 1))
    for i in range(50_000):
        deep = c.Combine(deep, c.Lit(Pl(i % 3, 1)))
    assert c.vm(c.compile_bc(deep)) == c.eval_iter(deep)
    assert c.eval_iter(c.parse_expr("(" * 5000 + "+1" + ")" * 5000)) == L("+1")
    with pytest.raises(c.PlecError):
        c.parse_expr("(" * 5000 + "+1" + ")" * 4999)


@pytest.mark.parametrize("pol", list(c.Assoc))
def test_policies_and_fuzz(pol):
    t = c.parse_expr("+1 <+> -1 <+> |1", pol) if pol is not c.Assoc.STRICT else None
    if t is None:
        with pytest.raises(c.PlecError):
            c.parse_expr("+1 <+> -1 <+> |1", pol)
    else:
        assert c.eval_rec(t) == c.eval_iter(t) == c.vm(c.compile_bc(t))


def test_fuzz_all_evaluators_agree():
    for _ in range(1500):
        t = c.random_tree(RNG, 5)
        v = c.eval_rec(t)
        assert c.eval_iter(t) == v == c.vm(c.compile_bc(t))
        assert c.eval_rec(c.constant_fold(t)) == v == c.eval_rec(c.canonicalize(t))
        assert c.parse_expr(c.unparse(t)) == t


# ------------------------------------------------------------------ parallel
def test_block_must_be_power_of_two():                                # R-p-1
    d = t2.make_data(100, 9, 1)
    for b in (0, 3, 100, -4):
        with pytest.raises(ValueError):
            t2.canon_tree_blocked(d, b)
    with mp.Pool(2, initializer=t2._init, initargs=(d,)) as pool:
        with pytest.raises(ValueError):
            t2.par_canon_tree(pool, len(d), 2, 100)


def test_p_and_b_invariance_through_real_pools():                     # R-p-2
    d = t2.make_data(5000, 9, 3, "runs")
    canon, bal = t2.canon_tree(d), t2.flat_balance(d)
    for p in (1, 2, 5, 16):
        with mp.Pool(2, initializer=t2._init, initargs=(d,)) as pool:
            for b in (1, 16, 1024, 8192):
                assert t2.par_canon_tree(pool, len(d), p, b)[0] == canon
            assert t2.par_balance(pool, len(d), p)[0] == bal


def test_overflow_preflight():                                        # R-p-3
    big = array("I", [pack(0, MAG_MASK // 2 + 1)] * 2 + [pack(1, MAG_MASK // 2 + 1)])
    with pytest.raises(OverflowError):
        t2.assert_no_overflow(big)
    with pytest.raises(OverflowError):
        t2.make_pool(2, big)                 # parallel entry point refuses before any worker starts
    ok = t2.make_data(2000, 255, 1)
    t2.assert_no_overflow(ok)
    for _ in range(50):                      # lemma: no bracketing overflows when S <= MAG_MASK
        xs = [pack(RNG.randrange(3), RNG.randint(1, 10**5)) for _ in range(100)]
        t2.assert_no_overflow(xs)
        RNG.shuffle(xs)
        t2.left_reduce(array("I", xs)); t2.tree_reduce(xs)


@pytest.mark.parametrize("n", [0, 1, 2, 3])
def test_edge_sizes(n):                                               # R-p-4
    d = t2.make_data(n, 9, 1)
    with mp.Pool(2, initializer=t2._init, initargs=(d,)) as pool:
        for p in (1, 2, 7):
            assert t2.par_canon_tree(pool, n, p, 64)[0] == t2.canon_tree(d)
            assert t2.par_balance(pool, n, p)[0] == t2.flat_balance(d)
            assert t2.par_chunked_left(pool, n, p)[0] == t2.chunked_left(d, p)


def test_chunked_left_depends_on_p_but_tree_does_not():
    d = t2.make_data(10_000, 9, 2026)
    assert len({t2.chunked_left(d, p) for p in (1, 2, 3, 4, 5, 8)}) > 1
    assert len({t2.canon_tree_blocked(d, b) for b in (1, 16, 256, 4096)}) == 1


def test_reserved_tag_rejected_in_totals():
    with pytest.raises(ValueError):
        t2.totals_kernel(array("I", [0xC0000005]), 0, 1)


# ------------------------------------------------------------------ hash table
def test_constructor_validation():                                    # R-h-1
    for kw in ({"max_load": 1.0}, {"max_load": 0.0}, {"max_load": 2}, {"hash_name": "bogus"},
               {"capacity": 3}, {"capacity": 6}, {"probing": "quad"}):
        with pytest.raises(ValueError):
            h.PleccativeHashTable(**kw)


def test_probe_loops_terminate_on_pathological_state():               # R-h-2
    t = h.PleccativeHashTable(capacity=8)
    t._keys = list(range(1, 9))                 # corrupt: no EMPTY slot at all
    assert t._find(pack(0, 99))[0] == -1        # returns instead of spinning


def test_bad_keys_rejected_identically():                             # R-h-3
    for T in (h.PleccativeHashTable, h.OrbitHashTable):
        t = T()
        for bad in (Pl(0, Fraction(1, 2)), Pl(0, 2**31), 0xC0000005, 1.5, True):
            with pytest.raises(ValueError):
                t.put(bad, 1)
    o = h.OrbitHashTable()
    o.put(Pl(1, 0), "z")
    assert ZERO in o and o.get(Pl(2, 0)) == "z" and len(o) == 1


@pytest.mark.parametrize("probing", ["linear", "triangular"])
@pytest.mark.parametrize("hn", list(h.HASHES))
def test_table_vs_dict_oracle_incl_iteration(hn, probing):            # R-h-4
    t, oracle = h.PleccativeHashTable(capacity=4, hash_name=hn, probing=probing), {}
    for _ in range(8000):
        w = pack(RNG.randrange(3), RNG.randint(0, 120))
        k = w if w & MAG_MASK else 0
        r = RNG.random()
        if r < .5:
            t[w] = r; oracle[k] = r
        elif r < .8:
            assert t.get(w, "x") == oracle.get(k, "x")
        else:
            assert t.delete(w) == (k in oracle); oracle.pop(k, None)
    assert {pack_pl(k) for k in t} == set(oracle)
    assert dict((pack_pl(k), v) for k, v in t.items()) == oracle
    assert sorted(t.values()) == sorted(oracle.values()) and len(list(t)) == len(t)


def test_orbit_vs_dict_oracle():                                      # R-h-5
    o, oracle = h.OrbitHashTable(), {}
    for _ in range(8000):
        x = mk(RNG.randrange(3), RNG.randint(0, 40))
        r = RNG.random()
        if r < .5:
            o.put(x, r); oracle[x] = r
        elif r < .8:
            assert o.get(x, "x") == oracle.get(x, "x") and ((x in o) == (x in oracle))
        else:
            assert o.delete(x) == (x in oracle); oracle.pop(x, None)
        assert len(o) == len(oracle)
    assert dict(o.items()) == oracle
    z = h.OrbitHashTable(); z.put(ZERO, 1)
    assert z.annihilators(ZERO) == [ZERO]
    s = h.OrbitHashTable()
    for x in (L("+5"), L("|5"), L("-5"), L("+7")):
        s.put(x, 1)
    assert sorted(map(repr, s.annihilators(L("+5")))) == ["-5", "|5"] and s.annihilators(L("+7")) == []


def test_strided_family_bounds():
    with pytest.raises(ValueError):
        h.key_family("strided", 2**20)


# ------------------------------------------------------------------ Pl invariants are enforced at construction
@pytest.mark.parametrize("args,exc", [((4, 3), ValueError), ((-1, 3), ValueError), ((3, 3), ValueError),
                                      ((True, 3), ValueError), ((1.0, 3), ValueError),
                                      ((0, 1.5), TypeError), ((0, True), TypeError), ((0, "3"), TypeError),
                                      ((0, -1), ValueError), ((0, Fraction(-1, 2)), ValueError)])
def test_pl_rejects_invalid_construction(args, exc):
    with pytest.raises(exc):
        Pl(*args)


def test_pl_canonicalises_on_construction():
    assert Pl(1, 0) == Pl(2, 0) == ZERO and Pl(2, Fraction(0)) == ZERO
    assert Pl(0, Fraction(6, 2)) == Pl(0, 3) and type(Pl(0, Fraction(6, 2)).mag) is int
    assert repr(Pl(1, Fraction(1, 2))) == "|0.5"


def test_pl_is_still_a_tuple_and_pickles():
    import copy, pickle
    x = Pl(2, Fraction(3, 7))
    ray, mag = x
    assert (ray, mag) == (2, Fraction(3, 7)) and hash(x) == hash(Pl(2, Fraction(3, 7)))
    assert pickle.loads(pickle.dumps(x)) == x and copy.deepcopy(x) == x
    assert sorted([Pl(2, 1), Pl(0, 5), Pl(1, 2)]) == [Pl(0, 5), Pl(1, 2), Pl(2, 1)]


def test_power_rejects_non_integer_exponents():
    for bad in (1.5, True, Fraction(1, 2), "2"):
        with pytest.raises(TypeError):
            power(Pl(0, 2), bad)


def test_combine_packed_checked_rejects_sentinels():
    for bad in (EMPTY, TOMB, 0xC0000005, 0x40000000):
        with pytest.raises(ValueError):
            combine_packed_checked(bad, 5)
        with pytest.raises(ValueError):
            combine_packed_checked(5, bad)
    assert combine_packed_checked(pack(0, 3), pack(1, 4)) == pack(1, 1)
