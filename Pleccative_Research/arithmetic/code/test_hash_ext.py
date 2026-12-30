import random

import pytest

import track3_hashtable as h
from pleccative_core import *

RNG = random.Random(17)


@pytest.mark.parametrize("probing", ["linear", "triangular"])
@pytest.mark.parametrize("hn", ["identity", "full"])
def test_invariants_hold_through_random_ops(hn, probing):
    t = h.PleccativeHashTable(capacity=4, hash_name=hn, probing=probing)
    oracle = {}
    for step in range(20000):
        w = pack(RNG.randrange(3), RNG.randint(0, 300))
        k = w if w & MAG_MASK else 0
        if RNG.random() < .55 or step < 300:
            t.put(w, step); oracle[k] = step
        else:
            assert t.delete(w) == (k in oracle); oracle.pop(k, None)
        assert t._n == len(oracle) <= t._used <= t.max_load * t._cap
        assert t._cap >= t._min_cap and t._cap & (t._cap - 1) == 0
    assert dict((pack_pl(k), v) for k, v in t.items()) == oracle


def test_table_shrinks_back_and_never_below_initial_capacity():
    t = h.PleccativeHashTable(capacity=16)
    for m in range(1, 5001):
        t.put(Pl(0, m), m)
    big = t._cap
    assert big >= 8192
    for m in range(1, 5001):
        t.delete(Pl(0, m))
    assert len(t) == 0 and t._cap == 16 < big
    t.put(Pl(1, 7), "x")
    assert t.get(Pl(1, 7)) == "x" and t._cap == 16


def test_no_rehash_thrash_at_the_shrink_boundary(monkeypatch):
    t = h.PleccativeHashTable(capacity=16)
    for m in range(1, 400):
        t.put(Pl(0, m), m)
    calls = []
    orig = t._rehash
    monkeypatch.setattr(t, "_rehash", lambda c: (calls.append(c), orig(c))[1])
    for _ in range(2000):                      # insert/delete the same key right at a boundary
        t.put(Pl(2, 12345), 1)
        t.delete(Pl(2, 12345))
    assert len(calls) <= 4                     # hysteresis: amortised O(1), not one rehash per operation


def test_put_reuses_tombstones_without_growing():
    t = h.PleccativeHashTable(capacity=8, hash_name="identity")      # + r, | r, - r collide
    for r in range(3):
        t.put(Pl(r, 1), r)
    t.delete(Pl(0, 1))
    used, cap = t._used, t._cap
    t.put(Pl(0, 1), "again")                    # same chain: must land on the tombstone
    assert (t._used, t._cap) == (used, cap) and t.get(Pl(0, 1)) == "again" and len(t) == 3


def test_overwrite_never_changes_load():
    t = h.PleccativeHashTable(capacity=8)
    t.put(Pl(0, 5), 1)
    state = (t._n, t._used, t._cap)
    for v in range(50):
        t.put(Pl(0, 5), v)
    assert (t._n, t._used, t._cap) == state and t.get(Pl(0, 5)) == 49
