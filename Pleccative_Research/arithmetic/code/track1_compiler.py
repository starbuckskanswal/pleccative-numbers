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
from functools import cmp_to_key
import random
import re
import sys
from dataclasses import dataclass

from pleccative_core import (SIGN_CHAR, Pl, ZERO, balance, combine, div, mul,
                             parse_literal, power, tug)

# ============================================================================
# 1. LEXER
# ============================================================================
TOKEN_SPEC = [
    ("WS",      r"[ \t\r\n]+"),
    ("COMMENT", r"#[^\n]*"),
    ("COMBINE", r"<\+>|\u2299"),            # <+>  or  circled dot
    ("POW",     r"\^[ \t]*-?[0-9]+"),          # integer power: x^3, x ^ 3, (a <+> b)^-2
    ("LIT",     r"[+\-|][0-9]+(?:\.[0-9]+)?|0(?![0-9.])"),  # sign glued to digits (decimals ok), or bare zero
    ("BADNUM",  r"[0-9]+(?:\.[0-9]+)?"),    # unsigned non-zero number -> explicit error
    ("SIGN",    r"[+\-|]"),                    # unary ray rotation before a name / '(' / power:  -x  |(a <+> b)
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


MAX_LITERAL_DIGITS = 4096
MAX_EXP = 10_000                              # |n| bound for x^n (guards against bignum blow-up)


class PlecError(ValueError):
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
class Pow(Node):              # base ^ exp, exp a plain integer (may be negative): cyclic group power
    base: Node
    exp: int


@dataclass(frozen=True)
class NAry(Node):             # balance(...) / tug(...): symmetric, but NOT associative under nesting
                              # (balance(balance(a,b),c) != balance(a,b,c)); never flatten nested NAry nodes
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
        """Drive the recursive grammar with an explicit generator stack.

        Each production yields its child production instead of calling it.
        This keeps the original precedence and error messages while supporting
        deeply nested parentheses and unary rotations without Python recursion.
        """
        stack = [self._expr()]
        value = None
        while stack:
            try:
                child = stack[-1].send(value)
            except StopIteration as done:
                stack.pop()
                value = done.value
            else:
                stack.append(child)
                value = None
        return value

    def _expr(self):
        operands = [(yield self._term())]
        while self.peek().kind == "COMBINE":
            op = self.next()
            if self.policy is Assoc.STRICT and len(operands) == 2:
                raise PlecError("ambiguous chain of non-associative (.): add parentheses, "
                                "e.g. (a <+> b) <+> c  or  a <+> (b <+> c)", op.pos)
            operands.append((yield self._term()))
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

    def _term(self):
        acc = yield self._power()
        while self.peek().kind in ("STAR", "SLASH"):
            op = self.next()
            rhs = yield self._power()
            acc = Mul(acc, rhs) if op.kind == "STAR" else Div(acc, rhs)
        return acc

    def _power(self):                         # binds tighter than * and /; not chained (x^2^3 is an error)
        base = yield self._factor()
        if self.peek().kind == "POW":
            t = self.next()
            if sum(ch.isdigit() for ch in t.text) > MAX_LITERAL_DIGITS:
                raise PlecError("exponent too large", t.pos)
            try:
                n = int(t.text[1:].replace(" ", "").replace("\t", ""))
            except ValueError:
                raise PlecError("exponent too large", t.pos) from None
            if abs(n) > MAX_EXP:
                raise PlecError(f"exponent {n} out of range (|n| <= {MAX_EXP})", t.pos)
            return Pow(base, n)
        return base

    def _factor(self):
        t = self.next()
        if t.kind == "LIT":
            if sum(ch.isdigit() for ch in t.text) > MAX_LITERAL_DIGITS:
                raise PlecError("literal exceeds digit limit", t.pos)
            try:
                return Lit(parse_literal(t.text))
            except ValueError as exc:
                raise PlecError("invalid or excessively large literal", t.pos) from exc
        if t.kind == "IDENT":
            return Var(t.text)
        if t.kind == "SIGN":                             # unary: sugar for (+1|1|-1) * operand, binds like ^'s base
            return Mul(Lit(Pl({"+": 0, "|": 1, "-": 2}[t.text], 1)), (yield self._power()))
        if t.kind == "LPAREN":
            e = yield self._expr()                        # fresh expr(): parens reset the chain
            self.expect("RPAREN")
            return e
        if t.kind == "KW" and t.text in ("balance", "tug"):
            self.expect("LPAREN")
            args = [(yield self._expr())]
            while self.peek().kind == "COMMA":
                self.next()
                args.append((yield self._expr()))
            self.expect("RPAREN")
            return NAry(t.text, tuple(args))
        raise PlecError(f"unexpected {t.kind} {t.text!r}", t.pos)


def parse(src: str, policy: Assoc = Assoc.STRICT) -> Program:
    try:
        return Parser(lex(src), policy).program()
    except RecursionError:
        raise PlecError("expression nested too deeply") from None


def parse_expr(src: str, policy: Assoc = Assoc.STRICT) -> Node:
    """Parse exactly ONE expression; trailing input (including a second ';') is an error."""
    try:
        p = Parser(lex(src), policy)
        e = p.expr()
        p.expect("EOF")
        return e
    except RecursionError:
        raise PlecError("expression nested too deeply") from None


# ============================================================================
# 4. PRINTERS  (the AST is what distinguishes the policies -- make it visible)
# ============================================================================
def unparse(n: Node) -> str:
    """Fully parenthesised serialization in O(nodes + output length).
    
    Non-terminating fractions serialize as exact divisions, not literal nodes.
    """
    out, work = [], [n]
    while work:
        node = work.pop()
        if isinstance(node, str):
            out.append(node)
            continue
        if isinstance(node, Lit):
            v = node.value
            value = repr(v)
            out.append(f"({SIGN_CHAR[v.ray]}{v.mag.numerator} / +{v.mag.denominator})" if "/" in value else value)
            continue
        if isinstance(node, Var):
            out.append(node.name)
            continue
        if isinstance(node, (Combine, Mul, Div)):
            op = {Combine: " <+> ", Mul: " * ", Div: " / "}[type(node)]
            pieces = ["(", node.left, op, node.right, ")"]
        elif isinstance(node, Pow):
            pieces = ["(", node.base, f")^{node.exp}"]
        elif isinstance(node, NAry):
            pieces = [node.op, "("]
            for i, arg in enumerate(node.args):
                if i:
                    pieces.append(", ")
                pieces.append(arg)
            pieces.append(")")
        elif isinstance(node, Let):
            pieces = [f"let {node.name} = ", node.expr, ";"]
        elif isinstance(node, Program):
            pieces = []
            for i, stmt in enumerate(node.stmts):
                if i:
                    pieces.append("\n")
                pieces.append(stmt)
                if not isinstance(stmt, Let):
                    pieces.append(";")
        else:
            raise TypeError(type(node))
        work.extend(reversed(pieces))
    return "".join(out)


def _label(n: Node) -> str:
    return {Lit: lambda: repr(n.value), Var: lambda: n.name, Combine: lambda: "(.)",
            Mul: lambda: "*", Div: lambda: "/", NAry: lambda: n.op, Pow: lambda: f"^{n.exp}",
            Let: lambda: f"let {n.name}", Program: lambda: "program"}[type(n)]()


def _children(n: Node) -> tuple:
    if isinstance(n, (Combine, Mul, Div)):
        return (n.left, n.right)
    if isinstance(n, NAry):
        return n.args
    if isinstance(n, Pow):
        return (n.base,)
    if isinstance(n, Let):
        return (n.expr,)
    if isinstance(n, Program):
        return n.stmts
    return ()


def render_tree(n: Node, prefix: str = "", last: bool = True, root: bool = True,
                *, max_chars: int = 1_000_000) -> str:
    """Diagnostic tree printer, iterative and bounded (indentation can be quadratic)."""
    work, lines, size = [(n, prefix, last, root)], [], 0
    while work:
        node, pre, final, top = work.pop()
        line = _label(node) if top else pre + ("`-- " if final else "|-- ") + _label(node)
        if size + len(line) + 1 > max_chars:
            lines.append("... (tree display truncated; use unparse for full source)")
            break
        lines.append(line)
        size += len(line) + 1
        kids = _children(node)
        sub = "" if top else pre + ("    " if final else "|   ")
        work.extend((k, sub, i == len(kids)-1, False) for i,k in reversed(list(enumerate(kids))))
    return "\n".join(lines)


# ============================================================================
# 5. EVALUATORS
# ============================================================================
def _div(a: Pl, b: Pl) -> Pl:
    try:
        return div(a, b)
    except ZeroDivisionError:
        raise PlecError("division by zero") from None


def _pow(a: Pl, n: int) -> Pl:
    try:
        return power(a, n)
    except ZeroDivisionError as e:
        raise PlecError(str(e)) from None


def _lookup(env: dict, name: str) -> Pl:
    try:
        return env[name]
    except KeyError:
        raise PlecError(f"undefined variable {name!r}") from None


def _nary(op: str, xs: list) -> Pl:
    """The ONE place balance/tug are dispatched (tree evaluators, VM, optimiser): unknown operator names and
    empty argument lists are errors everywhere, never a silent fallback to Tug / a silent 0."""
    name = op.lower()
    if name not in ("balance", "tug"):
        raise PlecError(f"unknown n-ary operator {op!r}")
    if not xs:
        raise PlecError(f"{name}() needs at least one argument")
    return balance(xs) if name == "balance" else tug(xs)


def eval_rec(n: Node, env: dict | None = None) -> Pl:
    """Reference evaluator: post-order, children evaluated FIRST, then the operator is applied
    to the two child VALUES.  It never looks through a Combine node into its grandchildren,
    so it cannot re-associate."""
    if env is None:
        env = {}
    if isinstance(n, Lit):
        return n.value
    if isinstance(n, Var):
        return _lookup(env, n.name)
    if isinstance(n, Combine):
        return combine(eval_rec(n.left, env), eval_rec(n.right, env))
    if isinstance(n, Mul):
        return mul(eval_rec(n.left, env), eval_rec(n.right, env))
    if isinstance(n, Div):
        return _div(eval_rec(n.left, env), eval_rec(n.right, env))
    if isinstance(n, Pow):
        return _pow(eval_rec(n.base, env), n.exp)
    if isinstance(n, NAry):
        return _nary(n.op, [eval_rec(a, env) for a in n.args])
    raise TypeError(n)


def eval_iter(root: Node, env: dict | None = None) -> Pl:
    """Same semantics with an explicit stack: no Python recursion limit on 100k-deep chains."""
    if env is None:
        env = {}
    work, vals = [(root, False)], []
    while work:
        n, ready = work.pop()
        if isinstance(n, Lit):
            vals.append(n.value)
        elif isinstance(n, Var):
            vals.append(_lookup(env, n.name))
        elif isinstance(n, (Let, Program)):
            raise TypeError(n)                           # same contract as eval_rec
        elif not ready:
            work.append((n, True))
            for k in reversed(_children(n)):             # left child ends up evaluated first
                work.append((k, False))
        elif isinstance(n, (Combine, Mul, Div)):
            r, l = vals.pop(), vals.pop()
            vals.append({Combine: combine, Mul: mul, Div: _div}[type(n)](l, r))
        elif isinstance(n, Pow):
            vals.append(_pow(vals.pop(), n.exp))
        elif isinstance(n, NAry):
            k = len(n.args)
            if k < 1:
                raise PlecError(f"{n.op}() needs at least one argument")
            xs = vals[len(vals) - k:]
            del vals[len(vals) - k:]
            vals.append(_nary(n.op, xs))
    return vals[0]


def run(prog: Program, env: dict | None = None) -> list[Pl]:
    env = dict(env or {})
    out = []
    for s in prog.stmts:
        if isinstance(s, Let):
            env[s.name] = eval_iter(s.expr, env)         # iterative: deep expressions do not hit the recursion limit
        else:
            out.append(eval_iter(s, env))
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
    if isinstance(n, Pow):
        return _pow(eval_unsafe_flatten(n.base, env), n.exp)
    if isinstance(n, NAry):
        return _nary(n.op, [eval_unsafe_flatten(a, env) for a in n.args])
    return eval_rec(n, env)


# ============================================================================
# 6. BYTECODE COMPILER + STACK VM  (postfix order encodes the tree uniquely)
# ============================================================================
def compile_bc(n: Node) -> list[tuple]:
    """Iterative post-order (no recursion limit): postfix order encodes the tree uniquely."""
    code: list[tuple] = []
    todo = [(n, False)]
    while todo:
        m, done = todo.pop()
        if isinstance(m, Lit):
            code.append(("PUSH", m.value))
        elif isinstance(m, Var):
            code.append(("LOAD", m.name))
        elif not done:
            if not isinstance(m, (Combine, Mul, Div, NAry, Pow)):
                raise TypeError(m)
            todo.append((m, True))
            todo.extend((k, False) for k in reversed(_children(m)))
        elif isinstance(m, (Combine, Mul, Div)):
            code.append({Combine: ("COMBINE",), Mul: ("MUL",), Div: ("DIV",)}[type(m)])
        elif isinstance(m, Pow):
            code.append(("POW", m.exp))
        else:
            code.append((m.op.upper(), len(m.args)))
    return code


def compile_program(prog: Program) -> list[tuple]:
    """let x = e;  ->  code(e) STORE x      e;  ->  code(e) EMIT   (outputs are collected in order)."""
    code: list[tuple] = []
    for s in prog.stmts:
        if isinstance(s, Let):
            code += compile_bc(s.expr) + [("STORE", s.name)]
        else:
            code += compile_bc(s) + [("EMIT",)]
    return code


def _exec(code: list[tuple], env: dict) -> tuple[list[Pl], list[Pl]]:
    st: list[Pl] = []
    out: list[Pl] = []
    try:
        for ins in code:
            op = ins[0]
            if op == "PUSH":
                st.append(ins[1])
            elif op == "LOAD":
                st.append(_lookup(env, ins[1]))
            elif op in ("COMBINE", "MUL", "DIV"):
                b, a = st.pop(), st.pop()
                st.append({"COMBINE": combine, "MUL": mul, "DIV": _div}[op](a, b))
            elif op == "POW":
                st.append(_pow(st.pop(), ins[1]))
            elif op in ("BALANCE", "TUG"):
                k = ins[1]
                if not 1 <= k <= len(st):
                    raise PlecError(f"{op}: bad arity {k} for stack depth {len(st)}")
                xs = st[len(st) - k:]
                del st[len(st) - k:]
                st.append(_nary(op, xs))
            elif op == "STORE":
                env[ins[1]] = st.pop()
            elif op == "EMIT":
                out.append(st.pop())
            else:
                raise PlecError(f"unknown opcode {op!r}")
    except IndexError:
        raise PlecError("malformed bytecode: stack underflow") from None
    return st, out


def vm(code: list[tuple], env: dict | None = None) -> Pl:
    """Run EXPRESSION bytecode: must leave exactly one value."""
    st, _ = _exec(code, {} if env is None else env)
    if len(st) != 1:
        raise PlecError(f"malformed bytecode: final stack depth {len(st)}")
    return st[0]


def vm_program(code: list[tuple], env: dict | None = None) -> list[Pl]:
    """Run PROGRAM bytecode (STORE / EMIT): returns the emitted values, stack must end empty."""
    st, out = _exec(code, dict(env or {}))
    if st:
        raise PlecError(f"malformed bytecode: final stack depth {len(st)}")
    return out


# ============================================================================
# 7. OPTIMISER:  what IS and what is NOT a legal rewrite
# ============================================================================
_ONE = Pl(0, 1)                                    # the multiplicative identity (+1)


def _rewrite(root: Node, transform) -> Node:
    """Postorder traversal; never hashes or recursively compares AST nodes."""
    work, values = [(root, False)], []
    while work:
        node, ready = work.pop()
        kids = _children(node)
        if kids and not ready:
            work.append((node, True))
            work.extend((child, False) for child in reversed(kids))
        else:
            n = len(kids)
            children = tuple(values[-n:]) if n else ()
            if n:
                del values[-n:]
            values.append(transform(node, children))
    return values[0]


def _rebuild(n, kids):
    if isinstance(n, (Combine, Mul, Div)):
        return type(n)(*kids)
    if isinstance(n, Pow):
        return Pow(kids[0], n.exp)
    if isinstance(n, NAry):
        return NAry(n.op, kids)
    if isinstance(n, Let):
        return Let(n.name, kids[0])
    if isinstance(n, Program):
        return Program(kids)
    return n


def constant_fold(n: Node) -> Node:
    """Fold literals and identities without regrouping; stack-safe."""
    def fold(node, kids):
        if isinstance(node, Combine):
            l, r = kids
            if isinstance(l, Lit) and isinstance(r, Lit):
                return Lit(combine(l.value, r.value))
            if isinstance(l, Lit) and l.value.is_zero:
                return r
            if isinstance(r, Lit) and r.value.is_zero:
                return l
        elif isinstance(node, (Mul, Div)):
            l, r = kids
            if isinstance(l, Lit) and isinstance(r, Lit) and not (isinstance(node, Div) and r.value.is_zero):
                return Lit((mul if isinstance(node, Mul) else div)(l.value, r.value))
            if isinstance(r, Lit) and r.value == _ONE:
                return l
            if isinstance(node, Mul) and isinstance(l, Lit) and l.value == _ONE:
                return r
        elif isinstance(node, Pow):
            b, = kids
            if isinstance(b, Lit) and not (b.value.is_zero and node.exp <= 0):
                return Lit(power(b.value, node.exp))
            if node.exp == 1:
                return b
        elif isinstance(node, NAry):
            if kids and all(isinstance(a, Lit) for a in kids):
                # Invalid manually constructed nodes still fail at evaluation.
                if node.op.lower() in ("balance", "tug"):
                    return Lit(_nary(node.op, [a.value for a in kids]))
        return _rebuild(node, kids)
    return _rewrite(n, fold)


def _key_tokens(n: Node):
    """Prefix encoding, with arity, is injective for the supported AST types."""
    stack = [n]
    while stack:
        node = stack.pop()
        kids = _children(node)
        if isinstance(node, Lit):
            yield (0, node.value.ray, node.value.mag)
        elif isinstance(node, Var):
            yield (1, node.name)
        else:
            yield (2, type(node).__name__, getattr(node, "op", ""),
                   getattr(node, "exp", 0), getattr(node, "name", ""), len(kids))
        stack.extend(reversed(kids))


def sort_key(n: Node):
    """Flat structural key: no nested Python tuples or recursion."""
    return tuple(_key_tokens(n))


def _compare(left, right):
    # Stream until the first difference: avoid creating a complete key at every
    # node in a long chain (quadratic copying). Arity makes proper-prefix keys impossible.
    for a, b in zip(_key_tokens(left), _key_tokens(right)):
        if a != b:
            return -1 if a < b else 1
    return 0


def canonicalize(n: Node) -> Node:
    """Canonicalize modulo commutativity, never associativity.

    Preserves successful expression values. As before, sorting may change
    which error is observed first when multiple operands fail.
    """
    key = cmp_to_key(_compare)
    def canon(node, kids):
        if isinstance(node, (Combine, Mul, NAry)):
            kids = tuple(sorted(kids, key=key))
        return _rebuild(node, kids)
    return _rewrite(n, canon)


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
    if isinstance(n, Pow):
        return Pow(reassociate_unsafe(n.base), n.exp)
    if isinstance(n, NAry):
        return NAry(n.op, tuple(reassociate_unsafe(a) for a in n.args))
    return n


def right_associate_unsafe(n: Node) -> Node:
    """UNSOUND.  Fully right-associates every maximal (.)-subtree: flatten its leaves left to right and
    fold from the right, (a . (b . (c . d))).  This is the FIXED POINT of the single rewrite rule that
    reassociate_unsafe applies once per node (that function leaves left-nested remnants such as
    (b . c) . d, and so does the obvious 'while the left child is a Combine' loop)."""
    if isinstance(n, Combine):
        leaves: list[Node] = []

        def walk(m: Node) -> None:
            if isinstance(m, Combine):
                walk(m.left)
                walk(m.right)
            else:
                leaves.append(right_associate_unsafe(m))

        walk(n)
        acc = leaves[-1]
        for x in reversed(leaves[:-1]):
            acc = Combine(x, acc)
        return acc
    if isinstance(n, (Mul, Div)):
        return type(n)(right_associate_unsafe(n.left), right_associate_unsafe(n.right))
    if isinstance(n, Pow):
        return Pow(right_associate_unsafe(n.base), n.exp)
    if isinstance(n, NAry):
        return NAry(n.op, tuple(right_associate_unsafe(a) for a in n.args))
    return n


# ============================================================================
# 8. FUZZER / SELF-TEST
# ============================================================================
def random_tree(rng: random.Random, depth: int, maxmag: int = 9, powers: bool = False) -> Node:
    """powers=False keeps the original distribution (and RNG stream) used by the published statistics."""
    if depth == 0 or rng.random() < 0.25:
        return Lit(Pl(rng.randrange(3), rng.randint(1, maxmag)) if rng.random() > 0.05 else ZERO)
    if powers and rng.random() < 0.15:
        return Pow(random_tree(rng, depth - 1, maxmag, powers), rng.choice((1, 2, 3)))
    k = rng.random()
    if k < 0.75:
        return Combine(random_tree(rng, depth - 1, maxmag, powers), random_tree(rng, depth - 1, maxmag, powers))
    if k < 0.9:
        return Mul(random_tree(rng, depth - 1, maxmag, powers), random_tree(rng, depth - 1, maxmag, powers))
    return NAry(rng.choice(["balance", "tug"]),
                tuple(random_tree(rng, depth - 1, maxmag, powers) for _ in range(rng.randint(2, 4))))


def selftest(trials: int = 5000, seed: int = 7) -> None:
    rng = random.Random(seed)
    unsafe_flat_diff = reassoc_diff = rassoc_diff = n_with_combine = 0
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
            rassoc_diff += eval_rec(right_associate_unsafe(t)) != v
    print(f"  {trials} random trees: recursive == iterative == bytecode VM == const-fold == canonical  [OK]")
    print(f"  trees containing (.): {n_with_combine}")
    print(f"    flatten-then-fold evaluator wrong on {unsafe_flat_diff} ({100*unsafe_flat_diff/max(n_with_combine,1):.1f}%)")
    print(f"    unsafe re-association wrong on      {reassoc_diff} ({100*reassoc_diff/max(n_with_combine,1):.1f}%)")
    print(f"    full right-association wrong on     {rassoc_diff} ({100*rassoc_diff/max(n_with_combine,1):.1f}%)")

    # Monte-Carlo: three DISTINCT rays, uniform magnitudes.  Reference text predicts
    # P[(x.y).z == x.(y.z)] = 1/6  (equality iff middle operand exceeds the sum of the other two).
    eq, N = 0, 200_000
    for _ in range(N):
        # random() is a multiple of 2^-53: scale to integers, so the comparison is exact (no floats in Pl)
        a, b, c = (int(rng.random() * (1 << 53)) or 1 for _ in range(3))
        x, y, z = Pl(0, a), Pl(1, b), Pl(2, c)
        eq += combine(combine(x, y), z) == combine(x, combine(y, z))
    print(f"  Monte-Carlo P[(x.y).z == x.(y.z)] on 3 distinct rays = {eq/N:.4f}   (theory 1/6 = 0.1667)")
    assert abs(eq / N - 1 / 6) < 4 * (1 / 6 * 5 / 6 / N) ** 0.5, "Monte-Carlo estimate outside 4 sigma of 1/6"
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
