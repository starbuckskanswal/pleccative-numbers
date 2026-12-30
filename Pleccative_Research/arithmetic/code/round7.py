"""Convenience CLI for the Round 7 research tools. Run python round7.py -h."""
import argparse
from fractions import Fraction
from pathlib import Path
import sys

from pleccative_core import parse_literal, ZERO, Pl
from pleccative_laws import exact_law, fixed_unit_counts
from pleccative_transitions import compile_transition, PieceLimit
from pleccative_zero_cases import ordered_equal, free_fine_ray, verify_zero, UnsupportedFamily
from pleccative_bounds import verify_certificate


def show(tree, xs):
    work, text = [tree], []
    while work:
        item=work.pop()
        if isinstance(item,str):
            text.append(item)
        elif item is None:
            text.append("0")
        elif type(item) is int:
            text.append(str(xs[item]))
        else:
            work.extend((")",item[1]," ⊙ ",item[0],"("))
    return "".join(text)


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="op",required=True)
    a=sub.add_parser("zero",help="ordered equal-magnitude or free fine-ray case")
    a.add_argument("--family",choices=["equal","fine"],default="equal")
    a.add_argument("xs",type=parse_literal,nargs="+")
    a=sub.add_parser("law",help="exact iid uniform-ray root probabilities")
    a.add_argument("n",type=int,choices=range(1,101),metavar="N (1-100)")
    a.add_argument("--model",choices=["catalan","comb","balanced","split"],default="catalan")
    a=sub.add_parser("counts",help="fixed unit counts for plus, bar, minus")
    a.add_argument("counts",type=int,nargs=3)
    a=sub.add_parser("fold",help="print a chunk transition and query it")
    a.add_argument("--initial",type=parse_literal,default=ZERO)
    a.add_argument("xs",type=parse_literal,nargs="+")
    sub.add_parser("limit",help="verify the supplied even-limit certificate")
    args=p.parse_args(argv)
    try:
        if args.op=="zero":
            case=ordered_equal if args.family=="equal" else free_fine_ray
            result=case(args.xs)
            print(("YES" if result.possible else "NO"),result.explanation)
            if result.possible:
                if not verify_zero(args.xs,result.tree,ordered=args.family=="equal"):
                    raise ArithmeticError("certificate did not verify")
                print(show(result.tree,args.xs))
        elif args.op=="law":
            for r,prob in exact_law(args.n,args.model).items():
                print(f"radius {r:3d}   {float(prob):.9f}   {prob}")
        elif args.op=="counts":
            cnt=fixed_unit_counts(args.counts)
            total=sum(cnt.values())
            for x,m in sorted(cnt.items()):
                print(f"{x!r:>6}    {m} / {total}    {float(Fraction(m,total)):.9f}")
        elif args.op=="fold":
            f=compile_transition(args.xs)
            print("Output",f(args.initial),"   Pieces",f.size)
            for r,row in enumerate(f.rows):
                print("input ray",str(Pl(r,1))[0])
                for pce in row:
                    print(f"  from {pce.lo}, ray {str(Pl(pce.ray,1))[0]}, radius ({pce.slope})r + ({pce.intercept})")
        else:
            path=Path(__file__).resolve().parents[1]/"research"/"round7"/"limit_certificate.json"
            lo,hi,_=verify_certificate(path)
            if not Fraction("0.2674346277")<lo<=hi<Fraction("0.2674346281"):
                raise ArithmeticError("advertised bounds failed")
            print("Verified 0.2674346277 < even Catalan limit < 0.2674346281")
    except (ValueError,PieceLimit,UnsupportedFamily) as e:
        p.error(str(e))


if __name__=="__main__":
    if hasattr(sys.stdout,"reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    main()
