"""Compiler extensions: decimal literals, integer powers, program bytecode (STORE/EMIT)."""
import random
from fractions import Fraction

import pytest

import track1_compiler as c
from pleccative_core import *

RNG = random.Random(99)
L = parse_literal


def test_decimal_literals_are_exact():
    assert L("|0.5") == Pl(1, Fraction(1, 2)) and L("+3.50") == Pl(0, Fraction(7, 2)) and L("-2.0") == Pl(2, 2)
    assert L("+0.0") == ZERO and L("+007") == Pl(0, 7)
    for bad in ("0.5", "+.5", "+1.", "+1.2.3", "+1e3", "+0,5"):
        with pytest.raises(ValueError):
            L(bad)
    with pytest.raises(c.PlecError):
        c.parse_expr("0.5")                         # unsigned literal rejected by the lexer
    for _ in range(2000):                           # repr <-> parse round trip for terminating decimals
        den = RNG.choice((1, 2, 4, 5, 8, 10, 20, 25, 125))
        x = mk(RNG.randrange(3), Fraction(RNG.randint(1, 500), den))
        assert L(repr(x)) == x
    assert format_mag(Fraction(1, 3)) == "1/3"      # non-terminating: not a literal


def test_unparse_handles_decimal_and_nonterminating_fractions():
    t = c.parse_expr("(|0.5 <+> -1.25) * +3")
    assert c.parse_expr(c.unparse(t)) == t
    third = c.constant_fold(c.parse_expr("+1 / +3"))
    assert c.eval_rec(c.parse_expr(c.unparse(third))) == third.value


@pytest.mark.parametrize("src,expect", [("(|2)^3", "+8"), ("(-3)^2", "|9"), ("(|2)^-1", "-0.5"),
                                         ("(|2)^-2", "|0.25"), ("(-1)^0", "+1"), ("+2^10", "+1024"),
                                         ("(+3 <+> |1)^1", "+2"), ("(|2) ^ 3", "+8")])
def test_power_examples(src, expect):
    t = c.parse_expr(src)
    assert repr(c.eval_rec(t)) == expect == repr(c.eval_iter(t)) == repr(c.vm(c.compile_bc(t)))


def test_power_is_a_group_homomorphism():
    for _ in range(5000):
        a, b = mk(RNG.randrange(3), RNG.randint(1, 9)), mk(RNG.randrange(3), RNG.randint(1, 9))
        m, n = RNG.randint(-6, 6), RNG.randint(-6, 6)
        assert power(a, m + n) == mul(power(a, m), power(a, n))
        assert power(mul(a, b), n) == mul(power(a, n), power(b, n))
        assert mul(power(a, n), power(a, -n)) == Pl(0, 1)
        assert power(a, 3).ray == 0 and power(a, 1) == a


def test_power_errors_and_limits():
    for src in ("0^0", "0^-1"):
        t = c.parse_expr(src)
        for ev in (c.eval_rec, c.eval_iter, lambda n: c.vm(c.compile_bc(n))):
            with pytest.raises(c.PlecError):
                ev(t)
    assert c.eval_rec(c.parse_expr("0^3")) == ZERO
    for bad in ("+2^2^3", "+2^", "+2^+3", "+2^99999"):
        with pytest.raises(c.PlecError):
            c.parse_expr(bad)


def test_power_binds_tighter_than_mul_and_does_not_reassociate():
    t = c.parse_expr("+2 * +3^2")
    assert t == c.Mul(c.Lit(Pl(0, 2)), c.Pow(c.Lit(Pl(0, 3)), 2)) and c.eval_rec(t) == Pl(0, 18)
    t = c.parse_expr("(+1 <+> -1) <+> |1")           # parentheses still decide the bracketing
    assert c.eval_rec(t) == Pl(1, 1)


def test_fuzz_with_powers_all_evaluators_and_optimisers_agree():
    for _ in range(1500):
        t = c.random_tree(RNG, 5, powers=True)
        v = c.eval_rec(t)
        assert c.eval_iter(t) == v == c.vm(c.compile_bc(t))
        assert c.eval_rec(c.constant_fold(t)) == v == c.eval_rec(c.canonicalize(t))
        assert c.parse_expr(c.unparse(t)) == t


def test_canonicalize_distinguishes_exponents():
    a = c.Pow(c.Var("x"), 2)
    b = c.Pow(c.Var("x"), 3)
    assert c.canonicalize(c.Combine(a, b)) == c.canonicalize(c.Combine(b, a))
    assert c.sort_key(a) != c.sort_key(b)


SRC = """
let a = +3;  let b = (|4 <+> -1);   # b = |3
a <+> b;                            # 0
balance(a, b, +3);                  # +3
let a = a * a;                      # rebinding allowed
a ^ 2;
"""


def test_program_bytecode_matches_tree_evaluation():
    prog = c.parse(SRC)
    code = c.compile_program(prog)
    assert c.vm_program(code) == c.run(prog)
    assert [repr(x) for x in c.run(prog)] == ["0", "+3", "+81"]
    assert ("STORE", "a") in code and ("EMIT",) in code


def test_program_bytecode_errors():
    with pytest.raises(c.PlecError):
        c.vm_program(c.compile_program(c.parse("x;")))               # undefined variable
    with pytest.raises(c.PlecError):
        c.vm_program([("PUSH", L("+1"))])                            # leftover stack
    with pytest.raises(c.PlecError):
        c.vm_program([("STORE", "a")])                               # underflow
    with pytest.raises(c.PlecError):
        c.vm([("PUSH", L("+1")), ("STORE", "a")])                    # expression VM needs depth 1


def test_random_programs_tree_vs_bytecode():
    for _ in range(300):
        stmts, names = [], []
        for i in range(RNG.randint(1, 5)):
            e = c.random_tree(RNG, 3, powers=True)
            if names and RNG.random() < .5:
                e = c.Combine(c.Var(RNG.choice(names)), e)
            if RNG.random() < .5:
                stmts.append(c.Let(f"v{i}", e)); names.append(f"v{i}")
            else:
                stmts.append(e)
        prog = c.Program(tuple(stmts))
        assert c.vm_program(c.compile_program(prog)) == c.run(prog)
        assert c.parse(c.unparse(prog)) == prog
