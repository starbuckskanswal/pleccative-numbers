"""User-facing command line for exact evaluation, spectrum analysis and equations.

Run from code/: python plec_cli.py --help
Use -- before arguments starting with '-' (negative-ray literals).
Each value argument may also be an exact PLEC expression, e.g. '+1 / +3'.
"""
import argparse
import json
import sys

import track1_compiler as compiler
from pleccative_core import balance, tug, totals, distance
from pleccative_spectrum import exact_spectrum, lattice_totals, region_size, SpectrumBudgetExceeded
from pleccative_equations import solve_linear


def value(text):
    try:
        return compiler.eval_iter(compiler.parse_expr(text))
    except compiler.PlecError as exc:
        raise argparse.ArgumentTypeError(str(exc)) from None


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="command", required=True)
    ev = sub.add_parser("eval", help="evaluate an expression or program")
    ev.add_argument("--assoc", choices=[a.value for a in compiler.Assoc], default="strict")
    ev.add_argument("--program", action="store_true", help="parse semicolon-ended statements")
    ev.add_argument("--optimize", action="store_true")
    ev.add_argument("source")
    sp = sub.add_parser("spectrum", help="exact attainable values, tree counts, witnesses")
    sp.add_argument("--mode", choices=["free","ordered"], default="free")
    sp.add_argument("--json", action="store_true", help="machine-readable output")
    sp.add_argument("--max-pairs", type=int, default=2_000_000)
    sp.add_argument("--max-states", type=int, default=300_000)
    sp.add_argument("values", nargs="+", type=value)
    eq = sub.add_parser("solve", help="solve (a*x) ⊙ b = c")
    eq.add_argument("a", type=value)
    eq.add_argument("b", type=value)
    eq.add_argument("c", type=value)
    args = p.parse_args(argv)
    try:
        if args.command == "eval":
            policy = compiler.Assoc(args.assoc)
            ast = (compiler.parse if args.program else compiler.parse_expr)(args.source, policy)
            if args.optimize:
                ast = compiler.constant_fold(ast)
            result = (compiler.vm_program(compiler.compile_program(ast)) if args.program
                      else [compiler.vm(compiler.compile_bc(ast))])
            for y in result:
                print(y)
        elif args.command == "solve":
            result = solve_linear(args.a, args.b, args.c)
            if result.universal:
                print("Every Arms number is a solution.")
            elif not result.values:
                print("No solution.")
            else:
                for x in result.values:
                    print(x)
        else:
            xs = args.values
            s = exact_spectrum(xs, mode=args.mode, max_pairs=args.max_pairs, max_states=args.max_states)
            q, t = lattice_totals(xs)
            b = balance(xs)
            rows = [{"value": repr(y), "count": e.count, "probability": str(s.probability(y)),
                     "distance_to_balance": str(distance(y,b)), "witness": s.certificate(y)}
                    for y,e in sorted(s.entries.items())]
            report = {"mode":s.mode,"input":[repr(x) for x in xs], "ray_totals":[str(x) for x in totals(xs)],
                      "balance":repr(b), "tug":repr(tug(xs)), "nearest_attainable":repr(s.nearest_balance()),
                      "lattice_quantum":str(q), "lattice_outer_size":region_size(t),
                      "tree_count":s.tree_count,"pair_evaluations":s.pair_evaluations,"results":rows}
            if args.json:
                print(json.dumps(report, indent=2, ensure_ascii=True))
            else:
                print(f"{s.mode}: {len(rows)} distinct outcomes, {s.tree_count} trees")
                print(f"Balance={b}, Tug={tug(xs)}, nearest attainable={s.nearest_balance()}")
                print(f"Quantum={q}, lattice outer region size={region_size(t)}")
                for row in rows:
                    print(f"{row['value']:>10}  {row['count']:>10} trees ({row['probability']})  {row['witness']}")
    except (compiler.PlecError, SpectrumBudgetExceeded, ValueError, OverflowError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__=="__main__":
    if hasattr(sys.stdout,"reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    raise SystemExit(main())
