"""Second-review items for track 2: max-ray-total overflow criterion, DataPool (shared memory / spawn), numpy backend."""
import itertools
import time
import random
from array import array
from multiprocessing import shared_memory

import pytest

import track2_numpy as tn
import track2_parallel as t2
from pleccative_core import *

RNG = random.Random(8)


def test_overflow_criterion_is_the_largest_ray_total_not_the_sum():
    a = MAG_MASK // 2 + 1                                            # 2^29: three rays, sum 3a > 2^30-1, max = a
    X = array("I", [pack(0, a), pack(1, a), pack(2, a)])
    assert sum(w & MAG_MASK for w in X) > MAG_MASK
    assert t2.assert_no_overflow(X) == a                             # accepted (the old sum test rejected it)
    # ... and no bracketing of it overflows: enumerate every tree and order
    def results(ws):
        if len(ws) == 1:
            yield ws[0]
            return
        for k in range(1, len(ws)):
            for perm in set(itertools.permutations(ws)):
                for x in results(list(perm[:k])):
                    for y in results(list(perm[k:])):
                        yield combine_packed(x, y)                    # raises OverflowError if the claim were false
    assert set(results(list(X))) == {pack(0, a), pack(1, a), pack(2, a)}
    bad = array("I", [pack(0, a), pack(0, a), pack(1, a)])           # ray total 2a > 2^30-1: rejected
    with pytest.raises(OverflowError):
        t2.assert_no_overflow(bad)
    with pytest.raises(ValueError):
        t2.assert_no_overflow(array("I", [pack(0, 3), EMPTY]))      # sentinel / reserved tag


def test_make_data_accepts_large_balanced_inputs_the_old_guard_rejected():
    d = t2.make_data(30_000, 20_000, 1)                              # n*maxmag = 6e8 < 2^30: fine either way
    assert len(d) == 30_000
    with pytest.raises(OverflowError):
        t2.make_data(2000, MAG_MASK, 1, "runs")                      # one ray total ~ 2^30 * 667: rejected


def test_every_intermediate_magnitude_is_bounded_by_the_largest_ray_total():
    def tree_eval(xs):
        if len(xs) == 1:
            return xs[0], xs[0].mag
        k = RNG.randint(1, len(xs) - 1)
        xs2 = xs[:]
        RNG.shuffle(xs2)
        (a, ma), (b, mb) = tree_eval(xs2[:k]), tree_eval(xs2[k:])
        v = combine(a, b)
        return v, max(ma, mb, v.mag)
    for _ in range(6000):
        X = [mk(RNG.randrange(3), RNG.randint(1, 12)) for _ in range(RNG.randint(2, 14))]
        assert tree_eval(X)[1] <= max(totals(X))


@pytest.mark.parametrize("backend", ["python", "numpy"])
@pytest.mark.parametrize("kind", ["uniform", "runs"])
def test_backends_agree_through_real_pools(backend, kind):
    d = t2.make_data(6000, 200, 11, kind)
    with t2.make_pool(2, d, backend=backend) as pool:
        for p in (1, 3, 8):
            assert t2.par_balance(pool, len(d), p)[0] == t2.flat_balance(d)
            assert t2.par_ray_grouped(pool, len(d), p)[0] == t2.flat_ray_grouped(d)
            assert t2.par_center(pool, len(d), p)[0] == t2.flat_center(d)
            assert t2.par_chunked_left(pool, len(d), p)[0] == t2.chunked_left(d, p)
            for b in (1, 16, 1024):
                assert t2.par_canon_tree(pool, len(d), p, b)[0] == t2.canon_tree(d)


@pytest.mark.parametrize("backend", ["python", "numpy"])
def test_shared_memory_pool_under_spawn(backend):
    d = t2.make_data(5000, 100, 4, "uniform")
    pool = t2.make_pool(2, d, backend=backend, shared=True, method="spawn")
    name = pool._shm.name
    try:
        # Keep the owner alive while the buffer is inspected under plain CPython.
        probe = shared_memory.SharedMemory(name=name)
        try:
            assert pool.shared and len(probe.buf) >= 4 * len(d)
        finally:
            probe.close()
        assert t2.par_balance(pool, len(d), 3)[0] == t2.flat_balance(d)
        assert t2.par_canon_tree(pool, len(d), 3, 64)[0] == t2.canon_tree(d)
        assert t2.par_chunked_left(pool, len(d), 3)[0] == t2.chunked_left(d, 3)
    finally:
        pool.terminate()
    with pytest.raises(FileNotFoundError):                            # the segment was unlinked exactly once
        shared_memory.SharedMemory(name=name)


def test_datapool_validation_and_cleanup():
    with pytest.raises(ValueError):
        t2.make_pool(2, array("I", [1]), backend="cuda")
    big = array("I", [pack(0, MAG_MASK // 2 + 1)] * 2)
    with pytest.raises(OverflowError):
        t2.make_pool(2, big, shared=True)                             # rejected before any segment is created
    with t2.make_pool(1, t2.make_data(10, 9, 1), shared=True) as pool:
        name = pool._shm.name
    with pytest.raises(FileNotFoundError):
        shared_memory.SharedMemory(name=name)


@pytest.mark.parametrize("n", [0, 1, 5, 64, 1000, 4097])
@pytest.mark.parametrize("block", [1, 2, 64, 1024])
def test_block_reduce_np_equals_python_blocks(n, block):
    d = t2.make_data(n, 255, n + block, "runs")
    for lo, hi in ((0, n), (0, max(n - 3, 0)), (min(5, n), n)):
        py = [t2.tree_reduce(d[i:min(i + block, hi)]) for i in range(lo, hi, block)]
        assert tn.block_reduce_np(d, lo, hi, block) == py
    with pytest.raises(ValueError):
        tn.block_reduce_np(d, 0, n, 3)


def test_validation_works_without_numpy(monkeypatch):
    import sys
    monkeypatch.setitem(sys.modules, "track2_numpy", None)           # `import track2_numpy` now raises ImportError
    a = MAG_MASK // 2 + 1
    assert t2.assert_no_overflow(array("I", [pack(0, a), pack(1, a), pack(2, a)])) == a
    with pytest.raises(OverflowError):
        t2.assert_no_overflow(array("I", [pack(0, a), pack(0, a)]))
    with pytest.raises(ValueError):
        t2.assert_no_overflow(array("I", [pack(0, 3), TOMB]))
    assert t2.assert_no_overflow([pack(0, 3), pack(1, 4)]) == 4       # plain list input


# ------------------------------------------------------------------ multicore readiness (instrumentation, executors)
def test_available_cpus_is_sane_and_respects_affinity():
    import os
    n = t2.available_cpus()
    assert 1 <= n <= (os.cpu_count() or 1)
    if hasattr(os, "sched_getaffinity"):
        assert n <= len(os.sched_getaffinity(0))


@pytest.mark.parametrize("backend", ["python", "numpy"])
def test_thread_executor_gives_identical_results_and_cleans_up(backend):
    d = t2.make_data(20_000, 100, 9, "uniform")
    with t2.make_pool(3, d, backend=backend, executor="thread") as pool:
        assert pool.executor == "thread" and not pool.shared
        with pytest.raises(RuntimeError):                                   # workers share globals: one thread pool at a time
            t2.make_pool(2, d, executor="thread")
        for p in (1, 3, 7):
            assert t2.par_balance(pool, len(d), p)[0] == t2.flat_balance(d)
            assert t2.par_canon_tree(pool, len(d), p, 256)[0] == t2.canon_tree(d)
            assert t2.par_chunked_left(pool, len(d), p)[0] == t2.chunked_left(d, p)
            assert t2.par_center(pool, len(d), p)[0] == t2.flat_center(d)
    with t2.make_pool(2, d, executor="thread"):                             # the slot was released on exit
        pass
    with pytest.raises(ValueError):
        t2.make_pool(2, d, executor="fibre")


def test_per_task_wall_spans_are_recorded():
    d = t2.make_data(50_000, 100, 2, "runs")
    with t2.make_pool(2, d, backend="numpy") as pool:
        t2.warm_up(pool, 2)
        t0 = time.perf_counter()
        t2.par_canon_tree(pool, len(d), 2, 1024)
        t1 = time.perf_counter()
    spans, cpu_times = t2.LAST_SPANS, t2.LAST_TASK_CPU
    assert 1 <= len(spans) <= 2 and len(cpu_times) == len(spans)
    assert all(t0 <= a <= b <= t1 for a, b in spans)                        # task spans lie inside the call: perf_counter is system-wide
