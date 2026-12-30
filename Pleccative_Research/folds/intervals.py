"""First returns on a three-ray unit word. Public ranges [l,r) are zero-based.
Run this module in the supplement to compare it with the exact Arms arithmetic.
"""
from bisect import bisect_right
from fractions import Fraction
from itertools import product
from pathlib import Path
from random import Random
import sys

ZERO = (0, 0)

class FoldIndex:
    """Static unit-step query index, with nonnegative rational initial radii."""
    def __init__(self, rays):
        self.x = tuple(rays)
        if any(type(s) is not int or s not in range(3) for s in self.x):
            raise ValueError("rays must be 0, 1, or 2")
        n = len(self.x)
        self.n = n
        self.H = [[0] for _ in range(3)]
        self.levels = [[[] for _ in range(2*n+1)] for _ in range(3)]
        self.parent = [n+1]*(n+2)
        for s in range(3):
            h = self.H[s]
            for a in self.x:
                h.append(h[-1]+(1 if s == a else -1))
            right = [n+1]*(2*n+1)
            for i in range(n,-1,-1):
                z = h[i]+n
                if i<n and self.x[i]==s:
                    self.parent[i] = right[z]
                right[z] = i
            for i,y in enumerate(h):
                self.levels[s][y+n].append(i)
        # An increasing sequence along a path leads toward the sentinel.
        size = [1]*(n+2)
        heavy = [-1]*(n+2)
        for i in range(n+1):
            p = self.parent[i]
            size[p] += size[i]
            if heavy[p]<0 or size[i]>size[heavy[p]]:
                heavy[p] = i
        self.paths = [None]*(n+2)
        for i in range(n+2):
            if heavy[i]>=0:
                continue
            chain = []
            while True:
                chain.append(i)
                self.paths[i] = chain
                if i==n+1 or heavy[self.parent[i]]!=i:
                    break
                i = self.parent[i]

    def suffixes(self):
        """All exact left folds [i,n) starting from zero, in linear time."""
        n = self.n
        out = [ZERO]*(n+1)
        for i in range(n-1,-1,-1):
            j = self.parent[i]
            s = self.x[i]
            out[i] = out[j] if j<=n else (s, self.H[s][n]-self.H[s][i])
        return out

    def _grid(self,l,r,s,m):
        if m:
            h = self.H[s]
            z = h[l]-m+self.n
            level = self.levels[s][z] if z>=0 else ()
            k = bisect_right(level,l)
            if k==len(level) or level[k]>r:
                return (s, h[r]-h[l]+m)
            l = level[k]
        while True:
            path = self.paths[l]
            top = path[-1]
            if top>r:
                l = path[bisect_right(path,r)-1]
                break
            if self.parent[top]>r:
                l = top
                break
            l = self.parent[top]
        if l==r:
            return ZERO
        t = self.x[l]
        return t, self.H[t][r]-self.H[t][l]

    def query(self,l,r,seed=ZERO):
        s,m = seed
        if not (type(l) is type(r) is int and 0<=l<=r<=self.n):
            raise ValueError("invalid interval")
        if type(s) is not int or s not in range(3) or type(m) not in (int,Fraction) or m<0:
            raise ValueError("invalid state")
        k = int(m)
        a,u = self._grid(l,r,s,k)
        if k==m:
            return a,u
        b,v = self._grid(l,r,s,k+1)
        assert (a==b or min(u,v)==0) and abs(v-u)==1
        return (a if u else b, u+(m-k)*(v-u))

def check():
    if not __debug__:
        raise ValueError("Enable assertions")
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'arithmetic'/'code'))
    from pleccative_core import Pl, combine
    checks = suffix_count = count = 0
    seeds = [Pl(*ZERO)]+[Pl(s,r) for s in range(3) for r in (Fraction(1,2),1,Fraction(4,3),2,7)]
    for n in range(7):
        for word in product(range(3),repeat=n):
            count += 1
            index = FoldIndex(word)
            suffix = index.suffixes()
            for l in range(n+1):
                for seed in seeds:
                    v = seed
                    for r in range(l,n+1):
                        if r>l:
                            v = combine(v,Pl(word[r-1],1))
                        assert index.query(l,r,seed)==v
                        checks+=1
                    if seed.mag==0:
                        assert suffix[l]==v
                        suffix_count+=1
    print(f"words={count} seed_interval_pairs={checks} suffixes={suffix_count}")
    rng = Random(20261227)
    for trial in range(512):
        q = Fraction(rng.randrange(1,6),rng.randrange(1,8))
        raw = [(rng.randrange(3),rng.randrange(7)) for i in range(32)]
        x,offset = [],[0]
        for s,w in raw:
            x.extend([s]*w)
            offset.append(len(x))
        index = FoldIndex(x)
        for j in range(32):
            l,r = sorted((rng.randrange(33),rng.randrange(33)))
            seed = Pl(rng.randrange(3),Fraction(rng.randrange(32),rng.randrange(1,11)))
            v = seed
            for s,w in raw[l:r]:
                v = combine(v,Pl(s,w*q))
            s,m = index.query(offset[l],offset[r],(seed.ray,seed.mag/q))
            assert Pl(s,q*m)==v
    print("weighted_words=512 weighted_seed_interval_pairs=16384 all matched")

if __name__ == "__main__":
    check()
