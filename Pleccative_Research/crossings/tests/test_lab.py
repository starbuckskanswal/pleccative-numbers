import copy
from fractions import Fraction as Q
from pathlib import Path
import json
import unittest
from itertools import combinations
from math import comb

import audit
import crossings as cr
import degree9 as n
import flat
import rebuild
import search

DATA=Path(__file__).resolve().parents[1]/'data'


class OcticTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.d=json.loads((DATA/'octic.json').read_text())
        cls.W=cls.d['weights']

    def test_reconstruct(self):
        self.assertIsNone(search.reconstruct(limit=576))
        self.assertEqual(search.reconstruct(limit=577)['weights'],self.W)
        self.assertEqual(audit.audit_example(self.d),12)

    def test_exact_tie(self):
        self.assertEqual(flat.totals(self.W,1),(13309,13308,13309))

    def test_reject_mutations(self):
        for name,change in [('colours','BBBBBBBBB'),('weights',[1]*9),
                            ('probes',['.4']*13),('winners','A'*13)]:
            with self.assertRaises(AssertionError):
                audit.audit_example(dict(self.d,**{name:change}))

    def test_signed_matrix(self):
        rows=search.matrix(self.d['colours'],self.d['winners'],self.d['probes'])
        self.assertEqual(len(rows),26)
        self.assertTrue(search.accept(rows,self.W))
        self.assertFalse(search.accept(rows,[1]*9))
        with self.assertRaises(ValueError):
            search.matrix('AB','AB',[1,1])

    def test_filter_lower_ties(self):
        rows=rebuild.isolate(self.W)
        self.assertEqual([i+1 for i,r in enumerate(rows) if r[1]=='lower'],[3,8,12])
        self.assertEqual(len(flat.sturm_roots(self.W)),12)
        self.assertEqual(''.join(next(iter(set('ABC')-set(r[0]))) for r in rows),
                         'CCABBBBACCCBAAA')

    def test_contact_and_triple(self):
        self.assertEqual(flat.sturm_roots([1,2,1],[0,1,0]),[(1,1,'AB')])
        self.assertEqual(flat.sturm_roots([1,1,1]),[(1,1,'ABC')])


class OrdersTest(unittest.TestCase):
    def test_chain(self):
        rows=cr.trace('ABCABCABC','CCCCABBBBBCAAAA',(0,2,3))
        self.assertEqual([r['count'] for r in rows],[5,1,0])
        self.assertEqual(rows[1]['words'],['ACCCBBBAAA'])

    def test_incomplete_coverage(self):
        data=cr.scan(8)
        with self.assertRaises(AssertionError):
            audit.audit_order(8,data[:-1])

    def test_tampered_successor(self):
        data=copy.deepcopy(cr.scan(8))
        data[0]['exclusion'][0]['words'].pop()
        with self.assertRaises(AssertionError):
            audit.audit_order(8,data)

    def test_independent_enumerator(self):
        for d in range(8,19):
            rows=cr.scan(d)
            n,s,u=audit.audit_order(d,rows)
            self.assertEqual(s,2 if d<10 else 0)
            self.assertEqual(u,2*d-4 if d<10 else 2*d-5)
            self.assertEqual(rows,json.loads((DATA/f'orders_{d}.json').read_text()))

    def test_reversal_symmetry(self):
        for d in (8,9):
            p,q=[r for r in cr.scan(d) if 'exclusion' not in r]
            mirror=p['colours'][::-1]
            rename=str.maketrans(''.join(dict.fromkeys(mirror)),'ABC')
            for name in ('colours','winners','events'):
                self.assertEqual(p[name][::-1].translate(rename),q[name])


class GridTest(unittest.TestCase):
    def test_algebra(self):
        right=(101,125,180,230)
        rows,den=n.interpolation(right)
        for r in combinations([38,52,60,65,75,80],4):
            vals=n.bc_weights(r+(100,))
            B=vals[::2]
            C=vals[1::2]
            A=[sum(u*v for u,v in zip(row,C)) for row in rows]
            def ev(coeffs,t,shift):
                return sum(k*t**(3*i+shift) for i,k in enumerate(coeffs))
            for t in r+(100,):
                self.assertEqual(ev(B,t,1),ev(C,t,2))
            for t in right:
                self.assertEqual(ev(A,t,0),ev(C,t,2)*den)

    def test_mobius(self):
        p=[1]
        for root in [-5,-1,1,2,4,8]:
            p=n.multiply_linear(p,-root,1)
        self.assertEqual(n.variations(p,0,5),3)
        self.assertEqual(n.variations(p,1,4),1)
        self.assertEqual(n.variations(p,4,9),1)

    def test_mobius_symbolic(self):
        import sympy as sp
        x=sp.Symbol('x')
        for p in ([7,-3,1,-5,0,1],[2,0,1,-50,4,-2,0,12,0,1]):
            for l,r in [(0,3),(1,7),(10,12)]:
                f=sum(v*(l+r*x)**j*(1+x)**(len(p)-1-j) for j,v in enumerate(p))
                a=[int(y) for y in sp.Poly(f,x).all_coeffs() if y!=0]
                self.assertEqual(n.variations(p,l,r),sum(u*v<0 for u,v in zip(a,a[1:])))

    def test_small_grid(self):
        r=n.sweep(n.LEFT[::2],n.RIGHT[::2])
        self.assertEqual(r['tested'],comb(8,4)**2)
        self.assertEqual(r['counts'],{'nonpositive':2254,'wrong_early_BC_order':2646})

    def test_nonic_lower(self):
        w=json.loads((DATA/'nonic_lower.json').read_text())
        cert=flat.witnesses(list(map(Q,w['weights'])),w['probes'])
        self.assertEqual(''.join(r[1] for r in cert),w['winners'])
        self.assertEqual(len(cert),14)


if __name__=='__main__':
    unittest.main()
