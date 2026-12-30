"""Second-review items for the hash tables: mapping protocol, O(1) ray totals, repr, churn cost."""
import random

import pytest

import track3_hashtable as h
from pleccative_core import *

RNG = random.Random(23)
TABLES = (h.PleccativeHashTable, h.OrbitHashTable)


@pytest.mark.parametrize("T", TABLES)
def test_pop_setdefault_clear_follow_dict_semantics(T):
    t, d = T(), {}
    for _ in range(3000):
        x = mk(RNG.randrange(3), RNG.randint(0, 60))
        r = RNG.random()
        if r < .25:
            t[x] = r; d[x] = r
        elif r < .45:
            assert t.pop(x, "none") == d.pop(x, "none")
        elif r < .6:
            if x in d:
                assert t.pop(x) == d.pop(x)
            else:
                with pytest.raises(KeyError):
                    t.pop(x)
        elif r < .8:
            assert t.setdefault(x, r) == d.setdefault(x, r)
        else:
            assert t.get(x, "n") == d.get(x, "n")
        assert len(t) == len(d)
    assert dict(t.items()) == d and sorted(map(repr, t.keys())) == sorted(map(repr, d)) \
        and sorted(t.values()) == sorted(d.values())
    t.clear()
    assert len(t) == 0 and list(t) == [] and t.ray_totals() == (0, 0, 0)
    t[Pl(1, 4)] = "again"
    assert t[Pl(1, 4)] == "again"
    with pytest.raises(TypeError):
        t.pop(Pl(1, 4), 1, 2)


@pytest.mark.parametrize("T", TABLES)
@pytest.mark.parametrize("hn", ["identity", "full"])
def test_ray_totals_balance_tug_match_a_recomputation(T, hn):
    t, live = T(capacity=4, hash_name=hn), {}
    for step in range(6000):
        x = mk(RNG.randrange(3), RNG.randint(0, 200))
        if RNG.random() < .55 or step < 200:
            t[x] = step; live[x] = step
        elif RNG.random() < .5:
            t.delete(x); live.pop(x, None)
        else:
            t.pop(x, None); live.pop(x, None)
        if step % 97 == 0:
            tot = tuple(totals(live))
            assert t.ray_totals() == tot and t.balance() == balance_from_totals(tot) and t.tug() == tug_from_totals(tot)
    for x in list(live):                          # drain: forces shrinking rehashes; totals must stay exact
        t.delete(x)
    assert t.ray_totals() == (0, 0, 0) and t.balance() == ZERO and t.tug() == ZERO


@pytest.mark.parametrize("T", TABLES)
def test_delitem_and_repr(T):
    t = T()
    t[Pl(0, 5)] = 1
    r = repr(t)
    assert T.__name__ in r and "n=1" in r and "cap=" in r and "load=" in r and "hash='full'" in r and "probing='linear'" in r
    del t[Pl(0, 5)]
    with pytest.raises(KeyError):
        del t[Pl(0, 5)]


@pytest.mark.parametrize("live,max_load", [(100, 0.5), (1000, 0.5), (1000, 0.9), (5000, 0.75)])
def test_rehash_cost_under_steady_churn_is_amortised_constant(live, max_load):
    """The review claimed churn triggers a same-size rehash on every cycle.  It does not: after a rehash the load
    equals the live fraction, so about max_load*cap - n fresh inserts are needed before the next one."""
    rng = random.Random(5)
    t = h.PleccativeHashTable(capacity=16, max_load=max_load)
    keys = [pack(rng.randrange(3), m) for m in range(1, live + 1)]
    for w in keys:
        t.put(w, 1)
    visited = []
    orig = t._rehash
    t._rehash = lambda c: (visited.append(t._cap), orig(c))[1]
    nxt, steps = live + 1, 30_000
    for _ in range(steps):
        i = rng.randrange(len(keys))
        t.delete(keys[i])
        keys[i] = pack(rng.randrange(3), nxt); nxt += 1
        t.put(keys[i], 1)
    assert sum(visited) / steps < 8                  # slot visits per operation spent on rehashing
    assert len(visited) < steps / 20                 # far fewer rehashes than operations (the claim was ~1 per cycle)
    # and the exact scenario of the review: used at the limit through tombstones, n <= max_load*cap/2
    t = h.PleccativeHashTable(capacity=1024)
    ws = [pack(0, m) for m in range(1, 513)]
    for w in ws:
        t.put(w, 1)
    for w in ws[:300]:
        t.delete(w)
    calls = []
    orig = t._rehash
    t._rehash = lambda c: (calls.append(c), orig(c))[1]
    for k in range(5000):
        t.put(pack(1, 10_000 + k), 1); t.delete(pack(1, 10_000 + k))
    assert 5 <= len(calls) <= 40                     # about one per 300-400 cycles, not one per cycle
