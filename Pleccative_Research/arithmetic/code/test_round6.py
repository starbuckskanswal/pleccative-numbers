"""Independent checks for the new mathematical and engineering extensions."""
from array import array
from collections import Counter
from fractions import Fraction
from itertools import permutations, product
from math import comb, prod
import random

import pytest
from pleccative_core import *
from pleccative_spectrum import *
from pleccative_equations import *
from packed_widths import PackedLayout
from pleccative_theory import smallest_two_first
from pleccative_psi import Psi
import track1_compiler as c
import track2_parallel as p
import track2_native as native


def test_large_compiler_pipeline():
    n = 100_000
    ast = c.parse_expr(" <+> ".join(["x"]*n), c.Assoc.LEFT)
    env = {"x": Pl(1, 1)}
    canon = c.canonicalize(ast)
    assert c.eval_iter(c.constant_fold(ast), env) == c.vm(c.compile_bc(canon), env) == Pl(1, n)
    assert c.sort_key(canon) == c.sort_key(c.canonicalize(canon))
    assert c.eval_iter(c.parse_expr(c.unparse(ast)), env) == Pl(1, n)
    literals = c.parse_expr(" <+> ".join(["+1"]*n), c.Assoc.LEFT)
    assert c.constant_fold(literals) == c.Lit(Pl(0, n))


def test_program_and_deep_unary():
    prog = c.parse("let x = (+1 <+> +2); x * +1;")
    assert c.run(c.constant_fold(prog)) == c.run(c.canonicalize(prog)) == [Pl(0, 3)]
    ast = c.parse_expr("-"*10000+"x")
    assert c.eval_iter(ast, {"x": Pl(0, 1)}) == Pl(2, 1)
    assert c.eval_iter(c.parse_expr("+1 # comment")) == Pl(0, 1)


@pytest.mark.parametrize("bad", ["+1;" , "("*5000+"+1"+")"*4999, "tug()", "x^"+"9"*5000, "+"+"9"*5000])
def test_parser_errors(bad):
    with pytest.raises(c.PlecError):
        c.parse_expr(bad)


def test_parser_fuzz():
    rng = random.Random(61223)
    alphabet = "+-<>|⊙()*,/;=^0abc1234#\n\x00α😀 "
    for i in range(8000):
        src = "".join(rng.choices(alphabet, k=rng.randrange(0, 100)))
        policy = rng.choice(list(c.Assoc))
        try:
            ast = c.parse_expr(src, policy)
        except c.PlecError:
            continue
        # No invalid AST, and all valid serializations round-trip semantically.
        assert c.sort_key(c.parse_expr(c.unparse(ast))) == c.sort_key(ast)


def brute_ordered(xs):
    if not xs:
        return [ZERO]
    if len(xs) == 1:
        return list(xs)
    return [combine(x, y) for k in range(1, len(xs))
            for x in brute_ordered(xs[:k]) for y in brute_ordered(xs[k:])]


@pytest.mark.parametrize("mode", ["ordered", "free"])
def test_spectrum_counts_witnesses_and_region(mode):
    rng = random.Random(52)
    for n in range(0, 8):
        for _ in range(8):
            xs = tuple(Pl(rng.randrange(3), Fraction(rng.randrange(8), 3)) for i in range(n))
            out = exact_spectrum(xs, mode=mode)
            if n < 2:
                expected = 1
            elif mode == "ordered":
                expected = comb(2*(n-1), n-1)//n
            else:
                expected = prod(range(1, 2*n-2, 2))
            assert out.tree_count == expected
            assert sum(out.probability(y) for y in out.values) == 1
            for y, entry in out.entries.items():
                val, indices = evaluate_witness(entry.witness, xs)
                assert val == y and sorted(indices) == list(range(n))
                if mode == "ordered":
                    assert indices == tuple(range(n))
                assert in_lattice_region(xs, y)
            assert out.nearest_balance() in out.values
            if mode == "ordered":
                assert Counter(brute_ordered(xs)) == {y:e.count for y,e in out.entries.items()}
            elif n <= 5:
                # Each unordered labelled tree is counted 2^(n-1) times
                # among all ordered permutations and parenthesizations.
                cnt = Counter(y for order in permutations(xs) for y in brute_ordered(order))
                assert cnt == {y:e.count*2**max(0,n-1) for y,e in out.entries.items()}


def test_scaled_equal_magnitude_region_exact():
    for counts in product(range(4), repeat=3):
        xs = tuple(Pl(r, Fraction(2,5)) for r,count in enumerate(counts) for _ in range(count))
        assert exact_spectrum(xs).values == lattice_region(xs)
    xs = [Pl(i, 2) for i in range(3)]
    assert ZERO not in lattice_region(xs)
    assert region_size((Fraction(2),Fraction(3),Fraction(4))) == len(region_points((2,3,4)))


def test_spectrum_budget_failure():
    with pytest.raises(SpectrumBudgetExceeded):
        exact_spectrum([Pl(0,1)]*19)
    with pytest.raises(SpectrumBudgetExceeded):
        exact_spectrum([Pl(i%3,1) for i in range(8)], max_pairs=10)
    with pytest.raises(SpectrumBudgetExceeded):
        exact_spectrum([Pl(i%3,1) for i in range(8)], max_states=10)


def test_general_spectrum_not_totals_or_left_folds():
    xs = tuple(map(parse_literal, ["+10","-16","-1","|12","|2"]))
    assert Pl(0,5) in exact_spectrum(xs).values
    assert all(left_fold(order) != Pl(0,5) for order in permutations(xs))
    a = [Pl(i,2) for i in range(3)]
    b = [Pl(i,1) for i in range(3)]*2
    assert totals(a) == totals(b)
    assert exact_spectrum(a).values != exact_spectrum(b).values
    # Both totals and gcd can agree, but the spectra still differ.
    c1 = [Pl(0,3), Pl(1,3), Pl(2,2)]
    c2 = [Pl(0,1), Pl(0,2), Pl(1,3), Pl(2,2)]
    assert totals(c1) == totals(c2) and magnitude_quantum(c1)==magnitude_quantum(c2)
    assert exact_spectrum(c1).values != exact_spectrum(c2).values


def test_partition_reduction_exhaustive():
    for n in range(1,6):
        for ws in product(range(1,4), repeat=n):
            sums = {0}
            for w in ws:
                sums |= {s+w for s in sums}
            expected = sum(ws)%2 == 0 and sum(ws)//2 in sums
            assert (ZERO in exact_spectrum(partition_instance(ws)).values) == expected


def test_left_fold_information_lower_bound():
    for k in range(1,9):
        seen = set()
        for bits in product(range(2), repeat=k):
            chunk = distinguishing_chunk(bits)
            assert totals(chunk) == [0,k,k]
            signature = tuple(decode_chunk_probe(chunk, j) for j in range(k))
            assert signature == bits
            seen.add(signature)
        assert len(seen) == 2**k


def test_gap_is_sharp_for_all_multisets_and_dominant_tug():
    rng = random.Random(7)
    for _ in range(2000):
        xs = [Pl(rng.randrange(3), Fraction(rng.randrange(1,10), 5)) for i in range(rng.randrange(1,10))]
        t = totals(xs)
        assert distance(smallest_two_first(t), balance(xs)) == min(t)
        if 2*max(t) >= sum(t):
            order = tuple(sorted(range(3), key=lambda r: -t[r]))
            from pleccative_theory import ray_grouped
            assert ray_grouped(t, order) == tug(xs)


def test_inverse_equations_exhaustive():
    domain = [ZERO] + [Pl(r, Fraction(m,2)) for r in range(3) for m in range(1,13)]
    targets = [ZERO]+[Pl(r, Fraction(m,2)) for r in range(3) for m in range(1,7)]
    for b,cx in product(targets, repeat=2):
        got = set(combine_preimages(b,cx))
        assert got == {x for x in domain if combine(x,b)==cx}
        for a in [ZERO, Pl(0,2), Pl(1,Fraction(2,3)), Pl(2,1)]:
            res = solve_linear(a,b,cx)
            assert res.universal == (a==ZERO and b==cx)
            assert all(combine(mul(a,x),b)==cx for x in res.values)
            for z in got:
                if a.mag:
                    assert div(z,a) in res.values


@pytest.mark.parametrize("bits",[8,16,32,64])
def test_packed_layout_reference(bits):
    codec = PackedLayout(bits)
    rng = random.Random(bits)
    words = [0]+[codec.pack(Pl(r,m)) for r in range(3) for m in (1,2,codec.mask//2,codec.mask-1,codec.mask)]
    for _ in range(1000):
        words.append(codec.pack(Pl(rng.randrange(3),rng.randint(0,codec.mask))))
    for a,b in zip(words, reversed(words)):
        x,y=codec.unpack(a),codec.unpack(b)
        result=combine(x,y)
        if result.mag > codec.mask:
            with pytest.raises(OverflowError):
                codec.combine(a,b)
            if native.available():
                with pytest.raises(OverflowError):
                    native.combine_native(bits,a,b)
        else:
            assert codec.unpack(codec.combine(a,b))==result
            if native.available():
                assert native.combine_native(bits,a,b)==codec.combine(a,b)
    for invalid in (-1, codec.empty, codec.tomb, 1<<codec.shift, 1<<bits, True, 3.0):
        assert not codec.valid(invalid)
        with pytest.raises(ValueError):codec.unpack(invalid)


def test_invalid_inputs_and_public_contracts():
    for word in [EMPTY, 1<<TAG_SHIFT, 2<<TAG_SHIFT]:
        with pytest.raises(ValueError):p.assert_no_overflow(array("I",[word]))
    with pytest.raises(TypeError):p.assert_no_overflow(array("d",[1]))
    for ray in (3,False,1.0):
        with pytest.raises(ValueError):pack(ray,0)
    with pytest.raises(ValueError):Psi.from_totals((1,2,3,4))
    with pytest.raises(ValueError):Psi(1,2,3).permute((0,0,2))
    with p.make_pool(1,[pack(0,1)],shared=True,method="spawn") as pool:
        assert p.par_balance(pool,1,1)[0]==1


@pytest.mark.skipif(not native.available(),reason="optional native library not built")
def test_native_exhaustive_8_bit():
    codec = PackedLayout(8)
    words = [x for x in range(256) if codec.valid(x)]
    for a,b in product(words,repeat=2):
        try:
            result=codec.combine(a,b)
        except OverflowError:
            with pytest.raises(OverflowError):native.combine_native(8,a,b)
        else:
            assert native.combine_native(8,a,b)==result


@pytest.mark.skipif(not native.available(),reason="optional native library not built")
@pytest.mark.parametrize("executor,method,shared",[("thread",None,False),("process","spawn",True),("process",None,False)])
def test_native_reduction_pools(executor,method,shared):
    for n in (0,1,2,3,17,4097):
        d=p.make_data(n,11,2026)
        assert native.left_reduce_native(d)==p.left_reduce(d)
        assert native.totals_native(d)==p.totals_kernel(d,0,n)
        assert native.tree_reduce_native(d)==p.tree_reduce(d)
        with p.make_pool(2,d,backend="native",executor=executor,method=method,shared=shared) as pool:
            for block in (1,8,256,8192):
                assert p.par_canon_tree(pool,n,2,block)[0]==p.canon_tree(d)
            assert p.par_balance(pool,n,2)[0]==p.flat_balance(d)
            assert p.par_chunked_left(pool,n,2)[0]==p.chunked_left(d,2)


@pytest.mark.skipif(not native.available(),reason="optional native library not built")
def test_native_rejects_bad_words_and_overflows():
    for w in (EMPTY,1<<TAG_SHIFT):
        for fn in (native.left_reduce_native,native.tree_reduce_native,native.totals_native):
            with pytest.raises(ValueError):fn(array("I",[w]))
    d=array("I",[MAG_MASK,MAG_MASK])
    for fn in (native.left_reduce_native,native.tree_reduce_native):
        with pytest.raises(OverflowError):fn(d)
