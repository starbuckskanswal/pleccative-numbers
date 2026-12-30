"""
track1_compiler.py -- Lexer, Parser, AST, evaluators and bytecode VM for "PLEC",
a mini-language over Arms-model Pleccative numbers.

Language sketch
---------------
    program := stmt*
    stmt    := 'let' IDENT '=' expr ';'  |  expr ';'
    expr    := term ( COMBINE term )*          -- COMBINE is  (.)  written  <+>  or  the unicode circled-dot
    term    := factor ( ('*' | '/') factor )*  -- cyclic multiplication / division, bind tighter than (.)
    factor  := LITERAL | IDENT | '(' expr ')' | ('balance'|'tug') '(' expr (',' expr)* ')'

Lexical rule that removes the "sign vs operator" ambiguity:
    a sign character is part of a LITERAL only when it is glued to digits (+3, -3, |3);
    the only literal without a sign is 0.  There is NO binary minus.

The one genuinely new compiler problem: COMBINE is commutative but NOT associative, so
`a <+> b <+> c` has no canonical meaning.  The parser therefore takes an explicit policy:

    Assoc.LEFT    ((a . b) . c)
    Assoc.RIGHT   (a . (b . c))
    Assoc.STRICT  a chain of two or more unparenthesised (.) is a *syntax error*
    Assoc.FLAT    a chain becomes ONE n-ary Balance node (Maxwell's flat Sigma)
"""
from __future__ import annotations

import enum
import random
import re
import sys
from dataclasses import dataclass

from pleccative_core import (Pl, ZERO, balance, combine, div, mul,
                             parse_literal, tug)

# ============================================================================
# 1. LEXER
# ============================================================================
TOKEN_SPEC = [
    ("WS",      r"[ \t\r\n]+"),
    ("COMMENT", r"#[^\n]*"),
    ("COMBINE", r"<\+>|\u2299"),            # <+>  or  circled dot
    ("LIT",     r"[+\-|][0-9]+|0(?![0-9])"),  # sign glued to digits, or the bare zero
    ("BADNUM",  r"[0-9]+"),                 # unsigned non-zero number -> explicit error
    ("IDENT",   r"[A-Za-z_][A-Za-z_0-9]*"),
    ("STAR",    r"\*"), ("SLASH", r"/"),
    ("LPAREN",  r"\("), ("RPAREN", r"\)"), ("COMMA", r","),
    ("EQ",      r"="),  ("SEMI", r";"),
]
MASTER = re.compile("|".join(f"(?P<{n}>{p})" for n, p in TOKEN_SPEC))
KEYWORDS = {"let", "balance", "tug"}


@dataclass(frozen=True)
class Token:
    kind: str
    text: str
    pos: int


class PlecError(Exception):
    def __init__(self, msg: str, pos: int | None = None):
        super().__init__(msg if pos is None else f"{msg} (at offset {pos})")
        self.pos = pos


def lex(src: str) -> list[Token]:
    out, i = [], 0
    while i < len(src):
        m = MASTER.match(src, i)
        if not m:
            raise PlecError(f"illegal character {src[i]!r} (signs must be glued to digits: +3, |3, -3)", i)
        kind, text = m.lastgroup, m.group()
        if kind == "BADNUM":
            raise PlecError(f"unsigned literal {text!r}: write +{text}, |{text} or -{text}", i)
        if kind not in ("WS", "COMMENT"):
            out.append(Token("KW" if kind == "IDENT" and text in KEYWORDS else kind, text, i))
        i = m.end()
    out.append(Token("EOF", "", len(src)))
    return out


# ============================================================================
# 2. AST  (immutable: parentheses are encoded by tree SHAPE, never by flags)
# ============================================================================
class Node:
    pass


@dataclass(frozen=True)
class Lit(Node):
    value: Pl


@dataclass(frozen=True)
class Var(Node):
    name: str


@dataclass(frozen=True)
class Combine(Node):          # binary, commutative, non-associative
    left: Node
    right: Node


@dataclass(frozen=True)
class Mul(Node):
    left: Node
    right: Node


@dataclass(frozen=True)
class Div(Node):
    left: Node
    right: Node


@dataclass(frozen=True)
class NAry(Node):             # balance(...) / tug(...)  : symmetric & associative-by-construction
    op: str
    args: tuple


@dataclass(frozen=True)
class Let(Node):
    name: str
    expr: Node


@dataclass(frozen=True)
class Program(Node):
    stmts: tuple


# ============================================================================
# 3. PARSER  (recursive descent, one function per precedence level)
# ============================================================================
class Assoc(enum.Enum):
    LEFT = "left"
    RIGHT = "right"
    STRICT = "strict"
    FLAT = "flat"


class Parser:
    def __init__(self, tokens: list[Token], policy: Assoc = Assoc.STRICT):
        self.toks, self.i, self.policy = tokens, 0, policy

    # -- helpers --
    def peek(self) -> Token:
        return self.toks[self.i]

    def next(self) -> Token:
        t = self.toks[self.i]
        self.i += 1
        return t

    def expect(self, kind: str) -> Token:
        t = self.next()
        if t.kind != kind:
            raise PlecError(f"expected {kind}, found {t.kind} {t.text!r}", t.pos)
        return t

    # -- grammar --
    def program(self) -> Program:
        stmts = []
        while self.peek().kind != "EOF":
            stmts.append(self.stmt())
        return Program(tuple(stmts))

    def stmt(self) -> Node:
        if self.peek().kind == "KW" and self.peek().text == "let":
            self.next()
            name = self.expect("IDENT").text
            self.expect("EQ")
            e = self.expr()
            self.expect("SEMI")
            return Let(name, e)
        e = self.expr()
        self.expect("SEMI")
        return e

    def expr(self) -> Node:
        operands = [self.term()]
        while self.peek().kind == "COMBINE":
            op = self.next()
            if self.policy is Assoc.STRICT and len(operands) == 2:
                raise PlecError("ambiguous chain of non-associative (.): add parentheses, "
                                "e.g. (a <+> b) <+> c  or  a <+> (b <+> c)", op.pos)
            operands.append(self.term())
        return self._assemble(operands)

    def _assemble(self, ops: list[Node]) -> Node:
        if len(ops) == 1:
            return ops[0]
        if self.policy is Assoc.FLAT and len(ops) > 2:
            return NAry("balance", tuple(ops))
        if self.policy is Assoc.RIGHT:
            acc = ops[-1]
            for o in reversed(ops[:-1]):
                acc = Combine(o, acc)
            return acc
        acc = ops[0]                                    # LEFT, STRICT (len==2) and FLAT (len==2)
        for o in ops[1:]:
            acc = Combine(acc, o)
        return acc

    def term(self) -> Node:
        acc = self.factor()
        while self.peek().kind in ("STAR", "SLASH"):
            op = self.next()
            rhs = self.factor()
            acc = Mul(acc, rhs) if op.kind == "STAR" else Div(acc, rhs)
        return acc

    def factor(self) -> Node:
        t = self.next()
        if t.kind == "LIT":
            return Lit(parse_literal(t.text))
        if t.kind == "IDENT":
            return Var(t.text)
        if t.kind == "LPAREN":
            e = self.expr()                              # fresh expr(): parens reset the chain
            self.expect("RPAREN")
            return e
        if t.kind == "KW" and t.text in ("balance", "tug"):
            self.expect("LPAREN")
            args = [self.expr()]
            while self.peek().kind == "COMMA":
                self.next()
                args.append(self.expr())
            self.expect("RPAREN")
            return NAry(t.text, tuple(args))
        raise PlecError(f"unexpected {t.kind} {t.text!r}", t.pos)


def parse(src: str, policy: Assoc = Assoc.STRICT) -> Program:
    return Parser(lex(src), policy).program()


def parse_expr(src: str, policy: Assoc = Assoc.STRICT) -> Node:
    p = Parser(lex(src + ";"), policy)
    e = p.expr()
    p.expect("SEMI")
    return e


# ============================================================================
# 4. PRINTERS  (the AST is what distinguishes the policies -- make it visible)
# ============================================================================
def unparse(n: Node) -> str:
    """Fully parenthesised, so unparse(parse(s)) re-parses to the SAME tree under STRICT."""
    if isinstance(n, Lit):
        return repr(n.value)
    if isinstance(n, Var):
        return n.name
    if isinstance(n, Combine):
        return f"({unparse(n.left)} <+> {unparse(n.right)})"
    if isinstance(n, Mul):
        return f"({unparse(n.left)} * {unparse(n.right)})"
    if isinstance(n, Div):
        return f"({unparse(n.left)} / {unparse(n.right)})"
    if isinstance(n, NAry):
        return f"{n.op}({', '.join(unparse(a) for a in n.args)})"
    if isinstance(n, Let):
        return f"let {n.name} = {unparse(n.expr)};"
    if isinstance(n, Program):
        return "\n".join(unparse(s) for s in n.stmts)
    raise TypeError(n)


def _label(n: Node) -> str:
    return {Lit: lambda: repr(n.value), Var: lambda: n.name, Combine: lambda: "(.)",
            Mul: lambda: "*", Div: lambda: "/", NAry: lambda: n.op,
            Let: lambda: f"let {n.name}"}[type(n)]()


def _children(n: Node) -> tuple:
    if isinstance(n, (Combine, Mul, Div)):
        return (n.left, n.right)
    if isinstance(n, NAry):
        return n.args
    if isinstance(n, Let):
        return (n.expr,)
    return ()


def render_tree(n: Node, prefix: str = "", last: bool = True, root: bool = True) -> str:
    line = _label(n) if root else prefix + ("`-- " if last else "|-- ") + _label(n)
    kids = _children(n)
    sub = "" if root else prefix + ("    " if last else "|   ")
    return "\n".join([line] + [render_tree(k, sub, i == len(kids) - 1, False) for i, k in enumerate(kids)])


# ============================================================================
# 5. EVALUATORS
# ============================================================================
def eval_rec(n: Node, env: dict | None = None) -> Pl:
    """Reference evaluator: post-order, children evaluated FIRST, then the operator is applied
    to the two child VALUES.  It never looks through a Combine node into its grandchildren,
    so it cannot re-associate."""
    env = env or {}
    if isinstance(n, Lit):
        return n.value
    if isinstance(n, Var):
        if n.name not in env:
            raise PlecError(f"undefined variable {n.name!r}")
        return env[n.name]
    if isinstance(n, Combine):
        return combine(eval_rec(n.left, env), eval_rec(n.right, env))
    if isinstance(n, Mul):
        return mul(eval_rec(n.left, env), eval_rec(n.right, env))
    if isinstance(n, Div):
        return div(eval_rec(n.left, env), eval_rec(n.right, env))
    if isinstance(n, NAry):
        vals = [eval_rec(a, env) for a in n.args]
        return balance(vals) if n.op == "balance" else tug(vals)
    raise TypeError(n)


def eval_iter(root: Node, env: dict | None = None) -> Pl:
    """Same semantics with an explicit stack: no Python recursion limit on 100k-deep chains."""
    env = env or {}
    work, vals = [(root, False)], []
    while work:
        n, ready = work.pop()
        if isinstance(n, Lit):
            vals.append(n.value)
        elif isinstance(n, Var):
            vals.append(env[n.name])
        elif not ready:
            work.append((n, True))
            for k in reversed(_children(n)):             # left child ends up evaluated first
                work.append((k, False))
        elif isinstance(n, (Combine, Mul, Div)):
            r, l = vals.pop(), vals.pop()
            vals.append({Combine: combine, Mul: mul, Div: div}[type(n)](l, r))
        elif isinstance(n, NAry):
            k = len(n.args)
            xs = vals[-k:]
            del vals[-k:]
            vals.append(balance(xs) if n.op == "balance" else tug(xs))
    return vals[0]


def run(prog: Program, env: dict | None = None) -> list[Pl]:
    env = dict(env or {})
    out = []
    for s in prog.stmts:
        if isinstance(s, Let):
            env[s.name] = eval_rec(s.expr, env)
        else:
            out.append(eval_rec(s, env))
    return out


# ---- the classic BUG: flatten every (.)-subtree into one list and fold --------------
def eval_unsafe_flatten(n: Node, env: dict | None = None) -> Pl:
    """DELIBERATELY WRONG.  Treats (.) as if it were associative: collects all leaves under a
    maximal (.)-subtree and folds them left-to-right, discarding the tree shape."""
    env = env or {}
    if isinstance(n, Combine):
        leaves: list[Pl] = []

        def walk(m: Node):
            if isinstance(m, Combine):
                walk(m.left)
                walk(m.right)
            else:
                leaves.append(eval_unsafe_flatten(m, env))
        walk(n)
        acc = ZERO
        for x in leaves:
            acc = combine(acc, x)
        return acc
    if isinstance(n, Mul):
        return mul(eval_unsafe_flatten(n.left, env), eval_unsafe_flatten(n.right, env))
    if isinstance(n, Div):
        return div(eval_unsafe_flatten(n.left, env), eval_unsafe_flatten(n.right, env))
    if isinstance(n, NAry):
        v = [eval_unsafe_flatten(a, env) for a in n.args]
        return balance(v) if n.op == "balance" else tug(v)
    return eval_rec(n, env)


# ============================================================================
# 6. BYTECODE COMPILER + STACK VM  (postfix order encodes the tree uniquely)
# ============================================================================
def compile_bc(n: Node) -> list[tuple]:
    code: list[tuple] = []

    def go(m: Node):
        if isinstance(m, Lit):
            code.append(("PUSH", m.value))
        elif isinstance(m, Var):
            code.append(("LOAD", m.name))
        elif isinstance(m, (Combine, Mul, Div)):
            go(m.left)
            go(m.right)
            code.append({Combine: ("COMBINE",), Mul: ("MUL",), Div: ("DIV",)}[type(m)])
        elif isinstance(m, NAry):
            for a in m.args:
                go(a)
            code.append(("BALANCE" if m.op == "balance" else "TUG", len(m.args)))
        else:
            raise TypeError(m)
    go(n)
    return code


def vm(code: list[tuple], env: dict | None = None) -> Pl:
    env, st = env or {}, []
    for ins in code:
        op = ins[0]
        if op == "PUSH":
            st.append(ins[1])
        elif op == "LOAD":
            st.append(env[ins[1]])
        elif op == "COMBINE":
            b, a = st.pop(), st.pop()
            st.append(combine(a, b))
        elif op == "MUL":
            b, a = st.pop(), st.pop()
            st.append(mul(a, b))
        elif op == "DIV":
            b, a = st.pop(), st.pop()
            st.append(div(a, b))
        else:                                              # BALANCE k / TUG k
            k = ins[1]
            xs = st[-k:]
            del st[-k:]
            st.append(balance(xs) if op == "BALANCE" else tug(xs))
    return st[0]


# ============================================================================
# 7. OPTIMISER:  what IS and what is NOT a legal rewrite
# ============================================================================
def constant_fold(n: Node) -> Node:
    """SAFE.  Folds a (.) node only when BOTH children are literals, and removes the
    two-sided identity 0.  Never moves a literal across a (.) boundary."""
    if isinstance(n, Combine):
        l, r = constant_fold(n.left), constant_fold(n.right)
        if isinstance(l, Lit) and isinstance(r, Lit):
            return Lit(combine(l.value, r.value))
        if isinstance(l, Lit) and l.value.is_zero:
            return r
        if isinstance(r, Lit) and r.value.is_zero:
            return l
        return Combine(l, r)
    if isinstance(n, (Mul, Div)):
        l, r = constant_fold(n.left), constant_fold(n.right)
        if isinstance(l, Lit) and isinstance(r, Lit) and not (isinstance(n, Div) and r.value.is_zero):
            return Lit((mul if isinstance(n, Mul) else div)(l.value, r.value))
        return type(n)(l, r)
    if isinstance(n, NAry):
        return NAry(n.op, tuple(constant_fold(a) for a in n.args))
    return n


def sort_key(n: Node):
    if isinstance(n, Lit):
        return (0, n.value.ray, n.value.mag)
    if isinstance(n, Var):
        return (1, n.name)
    return (2, type(n).__name__, tuple(sort_key(c) for c in _children(n)))


def canonicalize(n: Node) -> Node:
    """SAFE.  (.) and * are commutative and balance/tug are symmetric, so children may be
    sorted.  Two trees that are equal modulo commutativity get identical canonical forms
    (useful for common-subexpression elimination).  Associativity is NOT used."""
    if isinstance(n, (Combine, Mul)):
        a, b = sorted((canonicalize(n.left), canonicalize(n.right)), key=sort_key)
        return type(n)(a, b)
    if isinstance(n, Div):
        return Div(canonicalize(n.left), canonicalize(n.right))
    if isinstance(n, NAry):
        return NAry(n.op, tuple(sorted((canonicalize(a) for a in n.args), key=sort_key)))
    return n


def reassociate_unsafe(n: Node) -> Node:
    """UNSOUND.  ((a . b) . c)  ->  (a . (b . c)): the rewrite every arithmetic compiler
    applies to + without thinking.  Exists only so the fuzzer can measure how wrong it is."""
    if isinstance(n, Combine):
        l, r = reassociate_unsafe(n.left), reassociate_unsafe(n.right)
        if isinstance(l, Combine):
            return Combine(l.left, Combine(l.right, r))
        return Combine(l, r)
    if isinstance(n, (Mul, Div)):
        return type(n)(reassociate_unsafe(n.left), reassociate_unsafe(n.right))
    if isinstance(n, NAry):
        return NAry(n.op, tuple(reassociate_unsafe(a) for a in n.args))
    return n


# ============================================================================
# 8. FUZZER / SELF-TEST
# ============================================================================
def random_tree(rng: random.Random, depth: int, maxmag: int = 9) -> Node:
    if depth == 0 or rng.random() < 0.25:
        return Lit(Pl(rng.randrange(3), rng.randint(1, maxmag)) if rng.random() > 0.05 else ZERO)
    k = rng.random()
    if k < 0.75:
        return Combine(random_tree(rng, depth - 1, maxmag), random_tree(rng, depth - 1, maxmag))
    if k < 0.9:
        return Mul(random_tree(rng, depth - 1, maxmag), random_tree(rng, depth - 1, maxmag))
    return NAry(rng.choice(["balance", "tug"]),
                tuple(random_tree(rng, depth - 1, maxmag) for _ in range(rng.randint(2, 4))))


def selftest(trials: int = 5000, seed: int = 7) -> None:
    rng = random.Random(seed)
    unsafe_flat_diff = reassoc_diff = n_with_combine = 0
    for _ in range(trials):
        t = random_tree(rng, 5)
        v = eval_rec(t)
        assert eval_iter(t) == v, "iterative != recursive"
        assert vm(compile_bc(t)) == v, "VM != recursive"
        assert eval_rec(constant_fold(t)) == v, "constant_fold unsound"
        assert eval_rec(canonicalize(t)) == v, "canonicalize unsound"
        assert parse_expr(unparse(t), Assoc.STRICT) == t, "unparse/parse round-trip broke tree shape"
        if "(.)" in render_tree(t):
            n_with_combine += 1
            unsafe_flat_diff += eval_unsafe_flatten(t) != v
            reassoc_diff += eval_rec(reassociate_unsafe(t)) != v
    print(f"  {trials} random trees: recursive == iterative == bytecode VM == const-fold == canonical  [OK]")
    print(f"  trees containing (.): {n_with_combine}")
    print(f"    flatten-then-fold evaluator wrong on {unsafe_flat_diff} ({100*unsafe_flat_diff/n_with_combine:.1f}%)")
    print(f"    unsafe re-association wrong on      {reassoc_diff} ({100*reassoc_diff/n_with_combine:.1f}%)")

    # Monte-Carlo: three DISTINCT rays, uniform magnitudes.  Reference text predicts
    # P[(x.y).z == x.(y.z)] = 1/6  (equality iff middle operand exceeds the sum of the other two).
    eq, N = 0, 200_000
    for _ in range(N):
        a, b, c = (rng.random() for _ in range(3))
        x, y, z = Pl(0, a), Pl(1, b), Pl(2, c)
        eq += combine(combine(x, y), z) == combine(x, combine(y, z))
    print(f"  Monte-Carlo P[(x.y).z == x.(y.z)] on 3 distinct rays = {eq/N:.4f}   (theory 1/6 = 0.1667)")
    print("  unparse -> parse (STRICT) round-trips the exact tree shape on every random tree  [OK]")
    print("  selftest passed")


# ============================================================================
# 9. DEMO
# ============================================================================
def demo() -> None:
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    src = "+1 <+> -1 <+> |1"
    print("=" * 74)
    print(f"source: {src}\n")
    for pol in Assoc:
        try:
            t = parse_expr(src, pol)
            print(f"[{pol.value.upper():6}] {unparse(t)}   =>  {eval_rec(t)}")
            print("\n".join("          " + ln for ln in render_tree(t).splitlines()))
        except PlecError as e:
            print(f"[{pol.value.upper():6}] SyntaxError: {e}")
        print()
    print("-" * 74)
    print("explicit parentheses are honoured by EVERY policy (even FLAT):")
    for s in ("(+1 <+> -1) <+> |1", "+1 <+> (-1 <+> |1)"):
        for pol in (Assoc.STRICT, Assoc.FLAT):
            t = parse_expr(s, pol)
            print(f"  {pol.value:6} {s:22} => {unparse(t):26} = {eval_rec(t)}")
    print("\nthe flatten-then-fold BUG:")
    t = parse_expr("+1 <+> (-1 <+> |1)")
    print(f"  correct   {eval_rec(t)}     unsafe-flatten   {eval_unsafe_flatten(t)}")
    print("\nbytecode (postfix encodes the tree):")
    for s in ("(+1 <+> -1) <+> |1", "+1 <+> (-1 <+> |1)"):
        print(f"  {s:22} -> {[ins[0] if ins[0]!='PUSH' else repr(ins[1]) for ins in compile_bc(parse_expr(s))]}")
    print("\nprogram with variables:")
    prog = parse("let a = +4; let b = -4; let c = |5;\n(a <+> b) <+> c;\na <+> (b <+> c);\nbalance(a, b, c);\ntug(a, b, c);\n-3 * -4;")
    print("  results:", run(prog))
    print("\ndeep chain (50 000 nested (.)) via the iterative evaluator:")
    deep = Lit(Pl(0, 1))
    for i in range(50_000):
        deep = Combine(deep, Lit(Pl(i % 3, 1)))
    print("  value:", eval_iter(deep))
    print("\nself-test / fuzz:")
    selftest()


if __name__ == "__main__":
    demo()
