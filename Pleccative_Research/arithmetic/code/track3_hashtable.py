"""
track3_hashtable.py -- a hash table for Pleccative numbers, written from scratch
(no dict / set inside the table; only Python lists used as raw arrays).

Keys are canonical packed 32-bit words (see pleccative_core.py):
      [ tag:2 | magnitude:30 ]     tag 00 '+', 01 '|', 10 '-', 11 RESERVED
Tag 11 gives us two sentinels (EMPTY, TOMB) that can never equal a real key, so no
separate "occupied" bitmap is needed.

Design decisions
  * open addressing, power-of-two capacity, max load factor 0.5 (tombstones count as load)
  * probing: 'linear' (default) or 'triangular' (i, i+1, i+3, i+6, ... visits every slot when cap = 2^k)
  * four interchangeable hash functions, because "how do you hash a 3-ray number?" is an
    empirical question:  identity | mag | split | full
  * OrbitHashTable: the algebraic alternative -- bucket by MAGNITUDE and keep the three rays
    inside the bucket.  The Z/3 rotation group acts on a bucket by cyclically permuting slots, and
    the annihilators of x (the y with x (.) y = 0) are exactly its two siblings.

Complexity (n keys, capacity m, load a = used/m <= 1/2, ideal hash):
    put / get / delete   expected O(1):  hit ~ (1 + 1/(1-a))/2   miss ~ (1 + 1/(1-a)^2)/2   (linear probing)
    resize               O(n) worst case, amortised O(1) per put
    worst case (all keys in one cluster) O(n)
"""
from __future__ import annotations

import random
import statistics
import sys
from typing import Any, Callable, Iterator

from pleccative_core import (EMPTY, MAG_MASK, TAG_SHIFT, TOMB, Pl, ZERO, balance_from_totals, combine,
                             mk, pack, pack_pl, tug_from_totals, unpack)

U32 = 0xFFFFFFFF


# ----------------------------------------------------------------------------
# Hash functions on packed words
# ----------------------------------------------------------------------------
def fmix32(h: int) -> int:
    """MurmurHash3 32-bit finaliser: full avalanche in 5 operations."""
    h ^= h >> 16
    h = (h * 0x85EBCA6B) & U32
    h ^= h >> 13
    h = (h * 0xC2B2AE35) & U32
    h ^= h >> 16
    return h


def hash_identity(w: int) -> int:
    """NAIVE: use the word itself.  Indexing with `& (m-1)` throws away bits 31..30, so the
    ray is silently ignored and +r, |r, -r always collide (for any m <= 2^30)."""
    return w


def hash_mag(w: int) -> int:
    """Hash the magnitude only (well mixed).  Structural 3-way collision: +r, |r, -r share a hash."""
    return fmix32(w & MAG_MASK)


def hash_split(w: int) -> int:
    """Hash ray and magnitude SEPARATELY, then combine (boost::hash_combine style)."""
    a = fmix32(w & MAG_MASK)
    b = fmix32((w >> TAG_SHIFT) + 1)
    return (a ^ (b + 0x9E3779B9 + ((a << 6) & U32) + (a >> 2))) & U32


def hash_full(w: int) -> int:
    """Avalanche the whole tagged word: ray and magnitude are not separable any more."""
    return fmix32(w)


HASHES: dict[str, Callable[[int], int]] = {
    "identity": hash_identity, "mag": hash_mag, "split": hash_split, "full": hash_full}


# ----------------------------------------------------------------------------
# The table
# ----------------------------------------------------------------------------
class PleccativeHashTable:
    def __init__(self, capacity: int = 16, hash_name: str = "full",
                 probing: str = "linear", max_load: float = 0.5):
        if capacity & (capacity - 1) or capacity < 4:
            raise ValueError("capacity must be a power of two >= 4")
        if probing not in ("linear", "triangular"):
            raise ValueError("probing must be 'linear' or 'triangular'")
        if not 0.0 < max_load < 1.0:
            raise ValueError("max_load must be in the open interval (0, 1): a full table never ends a probe")
        try:
            self._hash = HASHES[hash_name]
        except KeyError:
            raise ValueError(f"unknown hash {hash_name!r}; choose from {sorted(HASHES)}") from None
        self.hash_name, self.probing, self.max_load = hash_name, probing, max_load
        self._tri = probing == "triangular"
        self._min_cap = capacity                     # never shrink below the initial capacity
        self._alloc(capacity)
        self._n = 0                                  # live entries
        self._used = 0                               # live + tombstones
        self._tot = [0, 0, 0]                        # ray totals (+, |, -) of the live keys, maintained in O(1)

    def _tot_add(self, w: int, sign: int) -> None:
        m = w & MAG_MASK
        if m:
            self._tot[w >> TAG_SHIFT] += sign * m

    def _alloc(self, cap: int) -> None:
        self._cap, self._mask = cap, cap - 1
        self._keys = [EMPTY] * cap
        self._vals: list[Any] = [None] * cap

    # ---- key normalisation: Pl or packed int -> canonical packed word ----
    @staticmethod
    def word(key) -> int:
        if isinstance(key, Pl):
            try:
                return pack_pl(key)                  # zero-normalising, rejects fractions / bad rays
            except OverflowError as e:
                raise ValueError(str(e)) from None   # one exception type for every bad key
        if isinstance(key, int) and not isinstance(key, bool) and 0 <= key <= U32 and (key >> TAG_SHIFT) < 3:
            return 0 if key & MAG_MASK == 0 else key   # |0 and -0 collapse onto 0
        raise ValueError(f"not a pleccative key: {key!r}")

    # ---- core probe loop: returns (slot or -1, number of slots inspected) ----
    def _find(self, w: int) -> tuple[int, int]:
        keys, mask = self._keys, self._mask
        i = self._hash(w) & mask
        step, probes = 1, 1
        for _ in range(self._cap):                   # load < 1 guarantees an EMPTY slot; never spin
            k = keys[i]
            if k == w:
                return i, probes
            if k == EMPTY:
                return -1, probes
            i = (i + step) & mask
            if self._tri:
                step += 1
            probes += 1
        return -1, probes                            # visited every slot without finding w

    # ---- public API ----
    def get(self, key, default=None):
        i, _ = self._find(self.word(key))
        return default if i < 0 else self._vals[i]

    def __getitem__(self, key):
        i, _ = self._find(self.word(key))
        if i < 0:
            raise KeyError(key)
        return self._vals[i]

    def __contains__(self, key) -> bool:
        return self._find(self.word(key))[0] >= 0

    def __len__(self) -> int:
        return self._n

    def put(self, key, value) -> None:
        """Single probe pass: overwrite if present, else insert at the first tombstone seen (no load
        increase) or at the EMPTY slot that ended the probe; grow BEFORE consuming a fresh slot."""
        w = self.word(key)
        keys, vals, mask = self._keys, self._vals, self._mask
        i, step, tomb = self._hash(w) & mask, 1, -1
        for _ in range(self._cap):
            k = keys[i]
            if k == w:                               # overwrite never changes the load
                vals[i] = value
                return
            if k == EMPTY:
                break
            if k == TOMB and tomb < 0:
                tomb = i
            i = (i + step) & mask
            if self._tri:
                step += 1
        else:                                        # no EMPTY slot on the whole sequence
            if tomb < 0:
                raise RuntimeError("hash table has no free slot (corrupt load accounting)")
            i = -1                                   # fall through to tombstone reuse
        if tomb >= 0:                                # reuse: `used` does not grow, so no resize needed
            keys[tomb], vals[tomb] = w, value
            self._n += 1
            self._tot_add(w, 1)
            return
        if self._used + 1 > self.max_load * self._cap:
            self._rehash(self._cap * 2 if (self._n + 1) > self.max_load * self._cap / 2 else self._cap)
            self.put(key, value)                     # table is now sparse: one more pass, no recursion beyond this
            return
        keys[i], vals[i] = w, value
        self._used += 1
        self._n += 1
        self._tot_add(w, 1)

    __setitem__ = put

    def delete(self, key) -> bool:
        w = self.word(key)
        i, _ = self._find(w)
        if i < 0:
            return False
        self._keys[i], self._vals[i] = TOMB, None    # tombstone keeps probe chains intact
        self._n -= 1
        self._tot_add(w, -1)
        if self._cap > self._min_cap and self._n <= self.max_load * self._cap / 4:
            self._rehash(self._cap // 2)             # shrink: new load <= max_load/2, amortised O(1)
        return True

    def __delitem__(self, key) -> None:
        if not self.delete(key):
            raise KeyError(key)

    def pop(self, key, *default):
        """dict.pop semantics: remove and return the value; KeyError if absent and no default is given."""
        if len(default) > 1:
            raise TypeError(f"pop expected at most 2 arguments, got {1 + len(default)}")
        w = self.word(key)
        i, _ = self._find(w)
        if i < 0:
            if default:
                return default[0]
            raise KeyError(key)
        v = self._vals[i]
        self.delete(key)
        return v

    def setdefault(self, key, default=None):
        v = self.get(key, _MISSING)
        if v is _MISSING:
            self.put(key, default)
            return default
        return v

    def clear(self) -> None:
        self._alloc(self._min_cap)
        self._n = self._used = 0
        self._tot = [0, 0, 0]

    # ---- algebraic aggregates of the stored KEYS (O(1): totals are maintained incrementally) ----
    def ray_totals(self) -> tuple:
        """(sum of magnitudes on +, on |, on -) over the live keys."""
        return tuple(self._tot)

    def balance(self) -> Pl:
        return balance_from_totals(self._tot)

    def tug(self) -> Pl:
        return tug_from_totals(self._tot)

    def __repr__(self) -> str:
        return (f"PleccativeHashTable(n={self._n}, cap={self._cap}, load={self._used / self._cap:.2f}, "
                f"hash={self.hash_name!r}, probing={self.probing!r})")

    def items(self) -> Iterator[tuple[Pl, Any]]:
        for k, v in zip(self._keys, self._vals):
            if k != EMPTY and k != TOMB:
                yield unpack(k), v

    def __iter__(self) -> Iterator[Pl]:             # without this, list(t) falls back to t[0], t[1], ...
        for k in self._keys:
            if k != EMPTY and k != TOMB:
                yield unpack(k)

    def keys(self) -> Iterator[Pl]:
        return iter(self)

    def values(self) -> Iterator[Any]:
        for k, v in zip(self._keys, self._vals):
            if k != EMPTY and k != TOMB:
                yield v

    def probe_count(self, key) -> int:
        """Public probe statistic (number of slots inspected) for experiments."""
        return self._find(self.word(key))[1]

    # ---- resizing ----
    def _rehash(self, new_cap: int) -> None:
        """Rebuild at `new_cap` (>= min capacity): purges every tombstone."""
        old_k, old_v = self._keys, self._vals
        self._alloc(max(new_cap, self._min_cap))
        self._n = self._used = 0
        for k, v in zip(old_k, old_v):
            if k != EMPTY and k != TOMB:
                self._insert_fresh(k, v)

    def _insert_fresh(self, w: int, v) -> None:     # key known absent, no tombstones present
        keys, mask = self._keys, self._mask
        i, step = self._hash(w) & mask, 1
        for _ in range(self._cap):
            if keys[i] == EMPTY:
                break
            i = (i + step) & mask
            if self._tri:
                step += 1
        else:
            raise RuntimeError("no free slot during rehash")
        keys[i], self._vals[i] = w, v
        self._n += 1
        self._used += 1

    # ---- diagnostics ----
    def load(self) -> float:
        return self._used / self._cap

    def longest_run(self) -> int:
        best = run = 0
        for k in self._keys + self._keys:            # scanned twice so a run wrapping past the end is counted
            run = 0 if k == EMPTY else run + 1
            best = max(best, run)
        return min(best, self._cap)


# ----------------------------------------------------------------------------
# Algebraic alternative: bucket by magnitude, three ray-slots per bucket
# ----------------------------------------------------------------------------
_MISSING = object()


class OrbitHashTable:
    """key |x| -> bucket [v_plus, v_plec, v_minus].
    Hash collisions between +r, |r, -r cannot occur (they share one bucket by construction);
    ordinary collisions are between DIFFERENT magnitudes only.  For n keys there are between
    n/3 buckets (all three rays present for every magnitude) and n buckets (one ray per
    magnitude, e.g. random rays): the saving is real only for ray-dense key sets."""

    def __init__(self, **kw):
        self._t = PleccativeHashTable(**kw)
        self._n = 0
        self._tot = [0, 0, 0]                        # ray totals of the live keys, O(1) maintained

    @staticmethod
    def _split(key) -> tuple[int, int]:
        x = unpack(PleccativeHashTable.word(key))   # always canonicalise + validate (zero, fractions, tag 11)
        return int(x.mag), x.ray

    def put(self, key, value) -> None:
        mag, ray = self._split(key)
        b = self._t.get(pack(0, mag))
        if b is None:
            b = [_MISSING] * 3
            self._t.put(pack(0, mag), b)
        if b[ray] is _MISSING:
            self._n += 1
            self._tot[ray] += mag
        b[ray] = value

    def get(self, key, default=None):
        mag, ray = self._split(key)
        b = self._t.get(pack(0, mag))
        return default if b is None or b[ray] is _MISSING else b[ray]

    def __contains__(self, key) -> bool:
        mag, ray = self._split(key)
        b = self._t.get(pack(0, mag))
        return b is not None and b[ray] is not _MISSING

    def delete(self, key) -> bool:
        mag, ray = self._split(key)
        b = self._t.get(pack(0, mag))
        if b is None or b[ray] is _MISSING:
            return False
        b[ray] = _MISSING
        self._n -= 1
        self._tot[ray] -= mag
        if all(v is _MISSING for v in b):            # drop empty buckets so they stop costing probes
            self._t.delete(pack(0, mag))
        return True

    def __len__(self) -> int:
        return self._n

    def __getitem__(self, key):
        v = self.get(key, _MISSING)
        if v is _MISSING:
            raise KeyError(key)
        return v

    __setitem__ = put

    def __delitem__(self, key) -> None:
        if not self.delete(key):
            raise KeyError(key)

    def pop(self, key, *default):
        if len(default) > 1:
            raise TypeError(f"pop expected at most 2 arguments, got {1 + len(default)}")
        v = self.get(key, _MISSING)
        if v is _MISSING:
            if default:
                return default[0]
            raise KeyError(key)
        self.delete(key)
        return v

    def setdefault(self, key, default=None):
        v = self.get(key, _MISSING)
        if v is _MISSING:
            self.put(key, default)
            return default
        return v

    def clear(self) -> None:
        self._t.clear()
        self._n = 0
        self._tot = [0, 0, 0]

    def keys(self):
        return iter(self)

    def values(self):
        return (v for _, v in self.items())

    def ray_totals(self) -> tuple:
        return tuple(self._tot)

    def balance(self) -> Pl:
        return balance_from_totals(self._tot)

    def tug(self) -> Pl:
        return tug_from_totals(self._tot)

    def __repr__(self) -> str:
        t = self._t
        return (f"OrbitHashTable(n={self._n}, buckets={len(t)}, cap={t._cap}, load={t._used / t._cap:.2f}, "
                f"hash={t.hash_name!r}, probing={t.probing!r})")

    def items(self):
        for b_key, b in self._t.items():
            for r in range(3):
                if b[r] is not _MISSING:
                    yield mk(r, b_key.mag), b[r]

    def __iter__(self):
        return (k for k, _ in self.items())

    def orbit(self, key) -> dict:
        """All stored numbers of the same magnitude, i.e. the orbit of `key` under cyclic multiplication
        by |1: one hash probe sequence instead of three."""
        mag, _ = self._split(key)
        b = self._t.get(pack(0, mag), [_MISSING] * 3)
        rays = (0,) if mag == 0 else range(3)        # zero lives only in slot 0
        return {mk(r, mag): b[r] for r in rays if b[r] is not _MISSING}

    def annihilators(self, key) -> list[Pl]:
        """All stored y with  key (.) y = 0  (the other-ray siblings), found in ONE bucket lookup."""
        x = unpack(PleccativeHashTable.word(key))
        return [y for y in self.orbit(x) if combine(x, y) == ZERO]   # x=0: [0] if stored (0 (.) 0 = 0)


# ----------------------------------------------------------------------------
# Experiments / tests
# ----------------------------------------------------------------------------
def key_family(name: str, n_mags: int, seed: int = 1):
    """Returns (present keys, absent keys), as packed words."""
    rng = random.Random(seed)
    if name == "dense":                      # every magnitude 1..M on all three rays
        pres = [pack(r, m) for m in range(1, n_mags + 1) for r in range(3)]
        absn = [pack(r, m) for m in range(n_mags + 1, 2 * n_mags + 1) for r in range(3)]
    elif name == "strided":                  # magnitudes k*1024 on all rays (adversarial for low-bit hashes)
        if 1024 * n_mags + 512 > MAG_MASK:
            raise ValueError(f"n_mags={n_mags} too large for the strided family (needs 1024*n_mags+512 <= 2^30-1)")
        pres = [pack(r, 1024 * m) for m in range(1, n_mags + 1) for r in range(3)]
        absn = [pack(r, 1024 * m + 512) for m in range(1, n_mags + 1) for r in range(3)]
    elif name == "random":
        seen: set[int] = set()
        while len(seen) < 3 * n_mags:
            seen.add(pack(rng.randrange(3), rng.randint(1, MAG_MASK)))
        pres = list(seen)
        absn = []
        while len(absn) < 3 * n_mags:
            w = pack(rng.randrange(3), rng.randint(1, MAG_MASK))
            if w not in seen:
                absn.append(w)
    else:
        raise ValueError(name)
    rng.shuffle(pres)
    return pres, absn


def profile(t: PleccativeHashTable, present, absent):
    hits = [t.probe_count(w) for w in present]
    miss = [t.probe_count(w) for w in absent]
    return statistics.mean(hits), statistics.mean(miss), max(hits), t.longest_run()


def experiment_probes(n_mags: int = 10_000) -> None:
    n = 3 * n_mags
    print(f"=== probe statistics: {n:,} keys ({n_mags:,} magnitudes x 3 rays), max load 0.5 ===")
    for probing in ("linear", "triangular"):
        print(f"\n probing = {probing}")
        print(f" {'family':8} {'hash':9} {'load':>5} {'hit probes':>11} {'miss probes':>12} {'max probe':>10} {'longest run':>12}")
        for fam in ("dense", "strided", "random"):
            pres, absn = key_family(fam, n_mags)
            for h in ("identity", "mag", "split", "full"):
                t = PleccativeHashTable(hash_name=h, probing=probing)
                for w in pres:
                    t.put(w, 1)
                hit, miss, mx, run = profile(t, pres, absn)
                print(f" {fam:8} {h:9} {t.load():5.2f} {hit:11.2f} {miss:12.2f} {mx:10d} {run:12d}")
            # orbit table: bucket by magnitude
            o = OrbitHashTable(hash_name="full", probing=probing)
            for w in pres:
                o.put(unpack(w), 1)
            tb = o._t
            mags = {w & MAG_MASK for w in pres}
            hit = statistics.mean(tb._find(pack(0, m))[1] for m in mags)
            miss = statistics.mean(tb._find(pack(0, (w & MAG_MASK)))[1] for w in absn)
            print(f" {fam:8} {'ORBIT':9} {tb.load():5.2f} {hit:11.2f} {miss:12.2f} {'-':>10} {tb.longest_run():12d}")
    a = 0.5
    print(f"\n textbook, ideal hash, linear probing, a={a}: hit {(1+1/(1-a))/2:.2f}, miss {(1+1/(1-a)**2)/2:.2f}")


def selftest(ops: int = 60_000, seed: int = 3) -> None:
    rng = random.Random(seed)
    for probing in ("linear", "triangular"):
        for h in HASHES:
            t, oracle = PleccativeHashTable(capacity=4, hash_name=h, probing=probing), {}
            for _ in range(ops):
                w = pack(rng.randrange(3), rng.randint(0, 400))          # small range => many collisions/deletes
                r = rng.random()
                if r < 0.5:
                    v = rng.random()
                    t.put(w, v)
                    oracle[w if w & MAG_MASK else 0] = v
                elif r < 0.8:
                    k = w if w & MAG_MASK else 0
                    assert t.get(w, "x") == oracle.get(k, "x")
                else:
                    k = w if w & MAG_MASK else 0
                    assert t.delete(w) == (k in oracle)
                    oracle.pop(k, None)
                assert len(t) == len(oracle)
            assert {pack_pl(k): v for k, v in t.items()} == oracle
    # zero normalisation and reserved tag
    t = PleccativeHashTable()
    t.put(Pl(1, 0), "z")
    assert t.get(Pl(2, 0)) == "z" and t.get(ZERO) == "z" and len(t) == 1
    try:
        t.put(0xC0000005, 1)
        raise AssertionError("reserved tag accepted")
    except ValueError:
        pass
    # orbit table: rotation orbit and annihilators
    o = OrbitHashTable()
    for s in ("+5", "|5", "-5", "+7"):
        o.put(Pl({"+": 0, "|": 1, "-": 2}[s[0]], int(s[1:])), s)
    assert sorted(map(repr, o.annihilators(Pl(0, 5)))) == ["-5", "|5"]
    assert o.annihilators(Pl(0, 7)) == [] and len(o) == 4 and Pl(2, 5) in o and Pl(2, 7) not in o
    assert o.delete(Pl(2, 5)) and o.annihilators(Pl(0, 5)) == [Pl(1, 5)] and len(o) == 3
    assert o.delete(Pl(0, 5)) and o.delete(Pl(1, 5)) and not o.delete(Pl(1, 5)) and o.orbit(Pl(0, 5)) == {}
    # overwrite must not inflate the load / trigger growth
    t2 = PleccativeHashTable(capacity=8)
    for _ in range(100):
        t2.put(Pl(0, 3), 1)
    assert t2._cap == 8 and len(t2) == 1 and t2._used == 1
    # a run that wraps around the end of the array is measured correctly
    t3 = PleccativeHashTable(capacity=8, hash_name="identity")
    for m in (7, 8, 9):                              # slots 7, 0, 1 -> one wrapped run of length 3
        t3.put(Pl(0, m), 1)
    assert t3.longest_run() == 3
    print("selftest: 8 table configurations agree with a dict oracle over "
          f"{ops:,} random ops each; zero-normalisation, reserved-tag and orbit queries OK")


def experiment_churn(n_mags: int = 2000, steps: int = 60_000) -> None:
    """Steady-state delete+insert churn: tombstone fraction, rehash cost and probe lengths per hash function.
    Each step deletes a random live key and inserts a never-seen key, so tombstones accumulate between rehashes."""
    n = 3 * n_mags
    print(f"\n=== churn: {n:,} live keys, {steps:,} steps of (delete random key, insert fresh key), max load 0.5 ===")
    print(f" {'family':8} {'hash':8} {'rehashes':>9} {'slot visits/op':>15} {'end load':>9} {'tomb frac':>10} {'hit':>6} {'miss':>6} {'longest run':>12}")
    for fam in ("dense", "random"):
        for hn in ("mag", "split", "full"):
            pres, absn = key_family(fam, n_mags)
            # Reserve absn exclusively for the final miss measurement.
            used = set(pres).union(absn)
            if steps < 1 or steps > 3 * MAG_MASK - len(used):
                raise ValueError("invalid number of replacement keys")
            if fam == "dense":
                if 2*n_mags+(steps+2)//3 > MAG_MASK:
                    raise ValueError("dense replacements exceed the key space")
                replacements = [pack(j%3,2*n_mags+1+j//3) for j in range(steps)]
            else:
                draw = random.Random(20261227)
                replacements = []
                while len(replacements)<steps:
                    candidate=pack(draw.randrange(3),draw.randint(1,MAG_MASK))
                    if candidate not in used:
                        replacements.append(candidate)
                        used.add(candidate)
            assert len(set(replacements))==steps
            assert set(replacements).isdisjoint(pres+absn)
            fresh = iter(replacements)
            t = PleccativeHashTable(hash_name=hn)
            for w in pres:
                t.put(w, 1)
            live = list(pres)
            rng = random.Random(7)
            moved = []
            orig = t._rehash
            t._rehash = lambda c: (moved.append(t._cap), orig(c))[1]
            for _ in range(steps):
                i = rng.randrange(len(live))
                t.delete(live[i])
                w = next(fresh)
                assert w not in t
                t.put(w, 1)
                live[i] = w
                assert len(t)==n
            assert len(set(live))==n and all(w in t for w in live)
            assert all(w not in t for w in absn)
            hit, miss, _, run = profile(t, live, absn)
            tomb = (t._used - t._n) / t._cap
            print(f" {fam:8} {hn:8} {len(moved):9d} {sum(moved) / steps:15.2f} {t.load():9.2f} {tomb:10.2f} "
                  f"{hit:6.2f} {miss:6.2f} {run:12d}")


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-mags", type=int, default=10_000,
                    help="magnitudes per family (keys = 3x). NOTE: identity-hash on the dense family is "
                         "deliberately quadratic (one giant cluster); 10_000 takes ~1-2 minutes.")
    a = ap.parse_args()
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    selftest()
    print()
    experiment_probes(a.n_mags)
    experiment_churn(min(a.n_mags, 2000))
