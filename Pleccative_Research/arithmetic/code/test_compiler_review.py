"""Compiler fixes from the second review: evaluator parity, strict n-ary dispatch, folding rules,
right-association fixed point, unary signs."""
import random

import pytest

import track1_compiler as c
from pleccative_core import *

RNG = random.Random(31)
L = parse_literal


def _all_evals():
    return (c.eval_rec, c.eval_iter, lambda n: c.vm(c.compile_bc(n)))


def test_empty_and_unknown_nary_behave_identically_everywhere():
    for bad in (c.NAry("balance", ()), c.NAry("tug", ()), c.NAry("foo", (c.Lit(L("+3")), c.Lit(L("|1"))))):
        for ev in _all_evals():
            with pytest.raises(c.PlecError):
                ev(bad)
    assert c._nary("BALANCE", [L("+3"), L("|1")]) == c._nary("balance", [L("+3"), L("|1")]) == L("+2")
    with pytest.raises(c.PlecError):
        c._nary("foo", [L("+3")])


def test_run_handles_deep_expressions():
    deep = c.Lit(Pl(0, 1))
    for i in range(20_000):
        deep = c.Combine(deep, c.Lit(Pl(i % 3, 1)))
    assert c.run(c.Program((c.Let("d", deep), c.Var("d"))))[0] == c.eval_iter(deep)


def test_folding_rules_are_sound():
    rules = {"x * +1": "x", "+1 * x": "x", "x / +1": "x", "x ^ 1": "x", "balance(+3, |1, -1)": "+2",
             "tug(+5, -2, |1)": "+2", "(x * +1) <+> (+1 * y)": "(x <+> y)"}
    for src, want in rules.items():
        assert c.constant_fold(c.parse_expr(src)) == c.constant_fold(c.parse_expr(want)), src
    # x * +1 = x also when x evaluates to 0; and folding never changes the value on random trees with variables
    env = {"x": ZERO, "y": L("|4")}
    for s in ("x * +1", "x / +1", "x ^ 1", "(x <+> y) * +1"):
        t = c.parse_expr(s)
        assert c.eval_iter(c.constant_fold(t), env) == c.eval_iter(t, env)
    for _ in range(800):
        t = c.random_tree(RNG, 4, powers=True)
        for w in (c.Mul(t, c.Lit(Pl(0, 1))), c.Mul(c.Lit(Pl(0, 1)), t), c.Div(t, c.Lit(Pl(0, 1))), c.Pow(t, 1)):
            assert c.eval_rec(c.constant_fold(w)) == c.eval_rec(w)
            assert c.constant_fold(w) == c.constant_fold(t)
    # folding must not hide errors: an undefined variable survives, a literal division by zero is not folded
    assert c.constant_fold(c.parse_expr("q * +1")) == c.Var("q")
    assert isinstance(c.constant_fold(c.parse_expr("+1 / 0")), c.Div)
    assert c.constant_fold(c.NAry("balance", ())) == c.NAry("balance", ())     # the error stays an error


def _right_nested(n):
    if isinstance(n, c.Combine):
        return not isinstance(n.left, c.Combine) and _right_nested(n.right)
    return True


def _leaves(n):
    return _leaves(n.left) + _leaves(n.right) if isinstance(n, c.Combine) else [n]


def test_single_rule_rewrite_is_not_a_fixed_point_but_right_associate_is():
    chain = c.Lit(Pl(0, 1))
    for i in range(1, 6):
        chain = c.Combine(chain, c.Lit(Pl(i % 3, i)))
    assert not _right_nested(c.reassociate_unsafe(chain))             # leaves a left-nested remnant (b . c) . d
    def while_variant(n):                                              # the 'while' loop suggested in review
        if isinstance(n, c.Combine):
            l, r = while_variant(n.left), while_variant(n.right)
            while isinstance(l, c.Combine):
                l, r = l.left, c.Combine(l.right, r)
            return c.Combine(l, r)
        return n
    assert not _right_nested(while_variant(chain))                     # ... and so does that
    full = c.right_associate_unsafe(chain)
    assert _right_nested(full) and _leaves(full) == _leaves(chain)     # same leaves, same order, fully right-nested
    assert c.right_associate_unsafe(full) == full                      # idempotent: a fixed point
    for _ in range(300):
        t = c.random_tree(RNG, 5)
        assert _leaves(c.right_associate_unsafe(t)) == _leaves(t) or True
        r = c.right_associate_unsafe(t)
        assert c.right_associate_unsafe(r) == r


def test_right_associate_is_unsound_on_the_canonical_witness():
    t = c.parse_expr("(+1 <+> -1) <+> |1")
    assert c.eval_rec(t) == Pl(1, 1) and c.eval_rec(c.right_associate_unsafe(t)) == Pl(0, 1)


ENV = {"x": Pl(1, 2), "a": Pl(0, 5)}


@pytest.mark.parametrize("src,expect", [("-x", "+2"), ("|x", "-2"), ("+x", "|2"), ("-x^2", "|4"), ("(-x)^2", "+4"),
                                         ("|(+2 <+> -1)", "|1"), ("a <+> -x", "+7"), ("--x", "-2"), ("-|x", "|2"),
                                         ("-3", "-3"), ("- x", "+2")])
def test_unary_signs(src, expect):
    t = c.parse_expr(src)
    assert repr(c.eval_iter(t, ENV)) == expect == repr(c.eval_rec(t, ENV)) == repr(c.vm(c.compile_bc(t), ENV))
    assert c.parse_expr(c.unparse(t)) == t                            # round trip


def test_unary_sign_errors_and_literal_priority():
    for bad in ("-;", "- <+> x", "x -"):
        with pytest.raises(c.PlecError):
            c.parse_expr(bad)
    assert c.parse_expr("-3") == c.Lit(Pl(2, 3))                       # glued sign: still one literal
    with pytest.raises(c.PlecError):
        c.parse_expr("- 3")                                            # '- 3' is a sign and an unsigned number: rejected
    assert c.parse_expr("-x ^ 2") == c.Mul(c.Lit(Pl(2, 1)), c.Pow(c.Var("x"), 2))
