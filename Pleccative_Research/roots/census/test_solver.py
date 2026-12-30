"""Small exact tests independent of the octic. Run with python -m unittest -v."""
import unittest
from fractions import Fraction as F
from solver import (join,evaltree,ordered,unrank,size,candidates,tree_ids,tags,
                    spectrum,C,W)
from census import run

class TestRoots(unittest.TestCase):
    def test_visualizer_quadratic(self):
        # x^2 combined with x. For t>0 the radii tie at 1 off the positive ray.
        for s in range(3):
            for t in [F(1,2),1,F(3,2)]:
                x=join((2*s%3,t*t),(s,t))
                self.assertEqual(x[1],t*t+t if s==0 else abs(t*t-t))
                if x[1]:self.assertEqual(x[0],s if t<1 else 2*s%3)

    def test_spurious_candidate(self):
        self.assertEqual(run((1,1),(0,0))['stats']['distinct'],0)
        self.assertEqual(run((1,1),(0,1))['stats']['distinct'],1)

    def test_repeated_root(self):
        d=run((1,2,1),(0,2,0))
        self.assertEqual(d['stats']['free'],[(1,3)])
        self.assertEqual([r['L'] for r in d['candidates'] if r['free']],['1'])
        self.assertTrue(any(m==2 for r in d['candidates'] for i,m in r['forms']))

    def test_shared_signed_candidate(self):
        d=run((1,1,1,1),(0,1,0,1))
        row=next(r for r in d['candidates'] if r['L']=='1')
        self.assertEqual(len(row['forms']),3)
        self.assertEqual(row['free'],15)

    def test_indexing(self):
        for k in range(2,7):
            mask=2**k-1
            ts=[unrank(mask,i) for i in range(size(mask))]
            self.assertEqual(len(set(ts)),size(mask))
            w=W[:k]
            for _,_,_,lo,hi,E,_ in candidates(w,10):
                low=tuple(zip(C,lo))
                high=tuple(zip(C,hi))
                ids=list(tree_ids((low,E)))
                self.assertEqual(sorted(ids),[j for j,t in enumerate(ts) if evaltree(t,high)[1]<=E])

    def test_input_rays(self):
        self.assertEqual(tags(C,2),(0,)*9)
        self.assertEqual(tags(C,1),tuple(-i%3 for i in C))
        self.assertEqual(min(r for i,r in spectrum(tuple(zip(C,W)))),18)
        self.assertEqual(min(evaltree(t,tuple(zip(C,W)))[1] for t in ordered(0,9)),90)

if __name__=='__main__':unittest.main()
