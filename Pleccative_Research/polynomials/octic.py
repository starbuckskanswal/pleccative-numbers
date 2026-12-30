"""An exact feasibility test for a proposed 13-root flat octic.

The note (p. 13) reduces that endpoint to one colour and winner order.
Run without arguments to print all constraints. A proposed solution can
be supplied as JSON with two arrays named weights and probes. Entries
may be integers or quoted rationals, including decimal strings.
"""
from fractions import Fraction
import argparse
import json
from pathlib import Path

import flat

WINNERS = 'ABABACACACBCBC'
COLOURS = 'ABCABCABC'

def conditions():
    yield 'Find positive weights w0,...,w8 and radii as follows.'
    yield '0 < ' + ' < '.join('r'+str(i) for i in range(1,15))
    yield 'A(t) = w0 + w3 t^3 + w6 t^6'
    yield 'B(t) = w1 t + w4 t^4 + w7 t^7'
    yield 'C(t) = w2 t^2 + w5 t^5 + w8 t^8'
    for i,c in enumerate(WINNERS,1):
        for other in 'ABC':
            if c!=other:
                yield f'{c}(r{i}) > {other}(r{i})'
    yield 'For real feasibility one may fix w0 = w8 = 1 by scaling.'
    yield 'Divide all weights by w0 and substitute t = (w0/w8)^(1/8) u.'
    yield 'The check accepts unscaled rational solutions as well.'

def check_proposal(weights,probes):
    if len(weights)!=len(COLOURS) or len(probes)!=len(WINNERS):
        raise ValueError('expected 9 weights and 14 probes')
    if not all(type(a) in (int,str,Fraction) for a in (*weights,*probes)):
        raise ValueError('use integers or exact rational strings')
    weights=list(map(Fraction,weights))
    if min(weights)<=0:
        raise ValueError('each weight must be positive')
    rows=flat.witnesses(weights,probes)
    if ''.join(r[1] for r in rows)!=WINNERS:
        raise ValueError('incorrect winner order')
    return rows

if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('proposal',type=Path,nargs='?')
    args=cli.parse_args()
    if args.proposal is None:
        print('\n'.join(conditions()))
    else:
        data=json.loads(args.proposal.read_text(encoding='utf8'),parse_float=str)
        rows=check_proposal(data['weights'],data['probes'])
        for t,win,gap,*_ in rows:
            print(t,win,gap)
        print('This certificate forces 13 distinct positive flat roots.')
