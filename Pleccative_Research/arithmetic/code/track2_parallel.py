"""
track2_parallel.py -- parallel reduction of Pleccative numbers when (.) is NOT associative.

Four strategies (all operate on packed 32-bit words, see pleccative_core.py)

  A. LEFT          foldl, ((x0 . x1) . x2) . ...           sequential, the reference semantics
  B. CHUNKED-LEFT  split into P contiguous chunks, foldl each, foldl the P partials
                   -> the "obvious" parallelisation.  Its VALUE DEPENDS ON P.
  C. CANON-TREE    one fixed balanced binary tree over the array zero-padded to a power of two.
                   Workers reduce power-of-two-aligned blocks, master tree-reduces the block
                   results.  The tree is a function of n only  ->  result independent of P and B
                   (B MUST be a power of two: enforced).
  D. BALANCE       map x -> (+,|,-) ray totals, add vectors (associative!), apply Balance once.
                   Different operator (flat Sigma) but a true monoid homomorphism.
  F. CENTER        the point of the spectrum region nearest to Balance (within 1 of it); totals only.
  E. RAY-GROUPED   same totals homomorphism, then ((g_+ (.) g_|) (.) g_-) on the three ray groups.  Unlike D
                   its value IS a genuine bracketing of the input (pleccative_theory: spectrum theorem), it
                   is independent of order, P and B, and lies within min(totals) of Balance.

Correctness oracle: every bracketing result y of an input with ray totals t satisfies
phi_j(y) <= S - 2 t_j (j = 0,1,2) and |y| = S (mod 2)  [pleccative_theory.in_region].  Strategies A, B, C, E
must land in that region and within min(t) of Balance; D (Balance) need not.

Overflow: by the spectrum theorem a bracketing value on ray i has magnitude <= t_i (its ray total), and every
subtree is itself a bracketing of a sub-multiset, so EVERY intermediate value of EVERY bracketing is bounded by
max(t_+, t_|, t_-) -- up to 3x tighter than the cruder sum bound.  `assert_no_overflow` checks
max(t) <= 2^30-1 (and rejects reserved tag-11 words); `make_pool` / `DataPool` call it before any worker
starts.  Single-process helpers (left_reduce, tree_reduce, ...) do NOT check (hot loops): call
`assert_no_overflow(data)` yourself, otherwise a too-large total can raise OverflowError under one bracketing
and succeed under another.

Workers: backend "python" (reference kernels) or "numpy" (track2_numpy: vectorised totals and block trees).
With the spawn/forkserver start methods (Windows, macOS) the data can be placed in shared memory so that each
worker maps it instead of receiving a pickled copy (DataPool(shared=...)).

Run:  python track2_parallel.py                (default: n = 10_000 and 1_000_000, 4 workers)
      python track2_parallel.py --n 10000 --procs 4 --reps 5
"""
from __future__ import annotations

import argparse
import math
import multiprocessing as mp
import os
import random
import statistics
import sys
import time
from array import array
from multiprocessing import shared_memory

from pleccative_core import (MAG_MASK, TAG_SHIFT, balance_from_totals, combine_packed,
                             pack, pack_pl, packed_dist, tug_from_totals, unpack)
from pleccative_theory import gap_bound, in_region, ray_grouped, smallest_two_first, spectrum_center

assert array("I").itemsize == 4, "this module needs a 32-bit unsigned array typecode"
pc = time.perf_counter


def _cgroup_cpu_limit():
    """CPU quota of the container, in cores (float), or None.  cgroup v2 `cpu.max`, then v1 cfs quota."""
    try:
        with open("/sys/fs/cgroup/cpu.max") as f:
            quota, period = f.read().split()[:2]
        if quota != "max":
            return int(quota) / int(period)
    except (OSError, ValueError):
        pass
    try:
        with open("/sys/fs/cgroup/cpu/cpu.cfs_quota_us") as f1, open("/sys/fs/cgroup/cpu/cpu.cfs_period_us") as f2:
            q, p = int(f1.read()), int(f2.read())
        if q > 0:
            return q / p
    except (OSError, ValueError):
        pass
    return None


def available_cpus() -> int:
    """Logical CPUs this process may actually use: affinity mask (Linux/Windows), process_cpu_count (3.13+),
    cpu_count otherwise, further capped by a container CPU quota.  os.cpu_count() alone over-reports in
    containers and under taskset."""
    if hasattr(os, "process_cpu_count"):
        n = os.process_cpu_count() or 1
    elif hasattr(os, "sched_getaffinity"):
        n = len(os.sched_getaffinity(0))
    else:
        n = os.cpu_count() or 1
    q = _cgroup_cpu_limit()
    if q is not None:
        n = min(n, max(1, math.ceil(q)))
    return max(1, n)


# ----------------------------------------------------------------------------
# Validation
# ----------------------------------------------------------------------------
def check_block(block: int) -> int:
    if not isinstance(block, int) or block < 1 or block & (block - 1):
        raise ValueError(f"block must be a power of two >= 1, got {block!r}")
    return block


def pow2(text: str) -> int:                      # argparse type
    try:
        return check_block(int(text))
    except ValueError as e:
        raise argparse.ArgumentTypeError(str(e)) from None


def _packed_buffer(data):
    """Normalize sequences; reject buffers that would otherwise be reinterpreted."""
    if not isinstance(data, (array, memoryview)):
        data = array("I", data)
    v = memoryview(data)
    if v.ndim != 1 or v.itemsize != 4 or v.format not in ("I", "@I", "=I") or not v.c_contiguous:
        raise TypeError("expected a contiguous native uint32 array or sequence")
    return data


def assert_no_overflow(data) -> int:
    """Validate a packed array and return its largest ray total.

    Every bracketing value on ray i has magnitude <= t_i (spectrum theorem) and every subtree is a bracketing
    of a sub-multiset, so no intermediate magnitude, same-ray packed sum, Balance, Tug or centre can exceed
    max(t).  max(t) <= 2^30-1 therefore guarantees that NO bracketing raises OverflowError."""
    data = _packed_buffer(data)
    try:                                                     # vectorised validation when numpy is installed
        import track2_numpy as tn
        arr = tn.as_array(data)
        if arr.size and int(arr.max()) >= (3 << TAG_SHIFT):
            raise ValueError("reserved tag 11 (EMPTY/TOMB-like) words in the input")
        if arr.size and ((arr != 0) & ((arr & MAG_MASK) == 0)).any():
            raise ValueError("noncanonical packed zero in input")
        m = max(tn.totals_np(arr))
    except ImportError:
        if len(data) and max(data) >= (3 << TAG_SHIFT):
            raise ValueError("reserved tag 11 (EMPTY/TOMB-like) words in the input") from None
        if any(w and not (w & MAG_MASK) for w in data):
            raise ValueError("noncanonical packed zero in input")
        m = max(totals_kernel(data, 0, len(data)))
    if m > MAG_MASK:
        raise OverflowError(f"largest ray total {m} exceeds 2^30-1: some bracketing would overflow")
    return m


# ----------------------------------------------------------------------------
# Input generators
# ----------------------------------------------------------------------------
def make_data(n: int, maxmag: int, seed: int, kind: str = "uniform") -> array:
    rng = random.Random(seed)
    if kind == "uniform":                       # i.i.d. rays and magnitudes
        data = array("I", (pack(rng.randrange(3), rng.randint(1, maxmag)) for _ in range(n)))
    elif kind == "runs":                        # adversarial: long single-ray runs  +++ ||| ---
        data = array("I", (pack((3 * i) // n, rng.randint(1, maxmag)) for i in range(n)))
    else:
        raise ValueError(kind)
    assert_no_overflow(data)                    # largest RAY total must fit (not the sum of all three)
    return data


# ----------------------------------------------------------------------------
# Pure sequential kernels (also used by the worker processes)
# ----------------------------------------------------------------------------
def left_reduce(data, lo: int = 0, hi: int | None = None) -> int:
    acc = 0
    for w in memoryview(data)[lo:hi]:            # zero-copy slice
        acc = combine_packed(acc, w)
    return acc


def tree_reduce(words) -> int:
    """Pairwise balanced tree. Odd levels are padded with 0 (the identity), which is
    equivalent to zero-padding the whole array to the next power of two."""
    level = list(words)
    if not level:
        return 0
    while len(level) > 1:
        if len(level) & 1:
            level.append(0)
        level = [combine_packed(level[i], level[i + 1]) for i in range(0, len(level), 2)]
    return level[0]


def totals_kernel(data, lo: int, hi: int) -> tuple:
    t = [0, 0, 0]
    for w in memoryview(data)[lo:hi]:
        k = w >> TAG_SHIFT
        if k > 2:
            raise ValueError(f"reserved tag 11 in word {w:#x}")
        t[k] += w & MAG_MASK
    return tuple(t)


# ---- single-process reference versions (no Pool; used for correctness checks / statistics) ----
def chunk_bounds(n: int, p: int) -> list[tuple[int, int]]:
    if p < 1:
        raise ValueError("p must be >= 1")
    if n == 0:
        return []
    c = -(-n // p)                                       # ceil; fewer than p chunks if p > n
    return [(i, min(i + c, n)) for i in range(0, n, c)]


def chunked_left(data, p: int) -> int:
    parts = [left_reduce(data, lo, hi) for lo, hi in chunk_bounds(len(data), p)]
    return left_reduce(array("I", parts))


def canon_tree(data) -> int:
    return tree_reduce(data)


def canon_tree_blocked(data, block: int) -> int:
    check_block(block)
    parts = [tree_reduce(data[i:i + block]) for i in range(0, len(data), block)]
    return tree_reduce(parts)


def flat_balance(data) -> int:
    return pack_pl(balance_from_totals(totals_kernel(data, 0, len(data))))


def flat_ray_grouped(data, order=(0, 1, 2)) -> int:
    return pack_pl(ray_grouped(totals_kernel(data, 0, len(data)), order))


def flat_smallest_first(data) -> int:
    return pack_pl(smallest_two_first(totals_kernel(data, 0, len(data))))


def flat_center(data) -> int:
    return pack_pl(spectrum_center(totals_kernel(data, 0, len(data))))


def flat_tug(data) -> int:
    return pack_pl(tug_from_totals(totals_kernel(data, 0, len(data))))


# ----------------------------------------------------------------------------
# Worker side
# ----------------------------------------------------------------------------
_DATA = None
_BACKEND = "python"
_SHM = None


def _init(data, backend="python", thread_mode=False):
    global _DATA, _BACKEND, _THREAD_MODE
    _DATA, _BACKEND, _THREAD_MODE = data, backend, thread_mode


def _init_shm(name, n, backend):
    """Worker start-up for shared memory: map the segment, view it as n uint32 words (no copy)."""
    global _DATA, _BACKEND, _SHM, _THREAD_MODE
    _THREAD_MODE = False
    _SHM = shared_memory.SharedMemory(name=name)
    _DATA = memoryview(_SHM.buf)[:4 * n].cast("I")
    _BACKEND = backend


def _native():
    import track2_native
    return track2_native


def _np():
    import track2_numpy
    return track2_numpy


# Worker task times use PROCESS CPU time, not wall time: on a machine with fewer cores than
# workers the OS time-slices the tasks and wall time would charge every task for the others' work.
_THREAD_MODE = False                                  # True inside a thread pool: process_time would sum all threads


def cpu() -> float:
    return time.thread_time() if _THREAD_MODE else time.process_time()


LAST_SPANS: list = []        # (start, end) perf_counter stamps of the tasks of the most recent par_* call
LAST_TASK_CPU: list = []     # CPU seconds of each of those tasks


def _record(res) -> float:
    """Store per-task wall spans for instrumentation; return the critical path (slowest task CPU time)."""
    global LAST_SPANS, LAST_TASK_CPU
    LAST_SPANS = [(x[2], x[3]) for x in res]
    LAST_TASK_CPU = [x[1] for x in res]
    return max(LAST_TASK_CPU, default=0.0)


def _w_pid(_):
    time.sleep(0.01)
    return os.getpid()


def _w_left(a):
    lo, hi = a
    t0, t = pc(), cpu()
    r = _native().left_reduce_native(_DATA, lo, hi) if _BACKEND == "native" else left_reduce(_DATA, lo, hi)
    return r, cpu() - t, t0, pc()


def _w_blocks(a):
    lo, hi, block = a
    t0, t = pc(), cpu()
    if _BACKEND == "numpy":
        r = _np().block_reduce_np(_DATA, lo, hi, block)
    elif _BACKEND == "native":
        r = _native().block_reduce_native(_DATA, lo, hi, block)
    else:
        r = [tree_reduce(_DATA[i:min(i + block, hi)]) for i in range(lo, hi, block)]
    return r, cpu() - t, t0, pc()


def _w_totals(a):
    lo, hi = a
    t0, t = pc(), cpu()
    if _BACKEND == "native":
        r = _native().totals_native(_DATA, lo, hi)
    else:
        r = _np().totals_np(_DATA, lo, hi) if _BACKEND == "numpy" else totals_kernel(_DATA, lo, hi)
    return r, cpu() - t, t0, pc()


class DataPool:
    """A validated worker pool bound to one packed array.

    backend  "python" | "numpy" | "native"   kernels used inside the workers.
    shared   True  -> the array lives in a SharedMemory segment that every worker maps (O(1) start-up data
                      transfer instead of one pickled copy per worker under spawn);
             False -> pass the array through initargs (fork inherits it for free; spawn pickles it);
             None  -> shared iff the start method is not 'fork'.
    method   multiprocessing start method (default: the platform default).
    executor "process" (default) | "thread".  Threads share the array with no copy and no start-up cost and are the
             natural choice for the numpy backend (numpy releases the GIL on large arrays); with the python backend
             they cannot scale (GIL).  Only ONE thread pool may be alive at a time (workers share module globals).

    Behaves like mp.Pool for map/close/join/terminate and as a context manager; the shared segment is
    closed and unlinked exactly once, when the pool is joined / the context exits."""

    _thread_pool_alive = False

    def __init__(self, procs: int, data, *, backend: str = "python", shared: bool | None = None,
                 method: str | None = None, executor: str = "process"):
        if backend not in ("python", "numpy", "native"):
            raise ValueError(f"backend must be python, numpy or native, got {backend!r}")
        if backend == "native":
            _native().library()  # fail in parent, not in a worker
        if executor not in ("process", "thread"):
            raise ValueError(f"executor must be 'process' or 'thread', got {executor!r}")
        data = _packed_buffer(data)
        assert_no_overflow(data)                                    # validate BEFORE any process starts
        self.executor, self._owns_thread_slot = executor, False
        if executor == "thread":
            if DataPool._thread_pool_alive:
                raise RuntimeError("only one thread-executor DataPool may be alive at a time")
            from multiprocessing.pool import ThreadPool
            if not isinstance(data, (array, memoryview)):
                data = array("I", data)
            self._shm, self.shared = None, False
            self._pool = ThreadPool(procs, initializer=_init, initargs=(data, backend, True))
            DataPool._thread_pool_alive = self._owns_thread_slot = True
            return
        ctx = mp.get_context(method)
        if shared is None:
            shared = ctx.get_start_method() != "fork"
        self._shm = None
        self._pool = None
        try:
            if shared:
                n = len(data)
                self._shm = shared_memory.SharedMemory(create=True, size=max(4 * n, 4))
                self._shm.buf[:4 * n] = memoryview(data).cast("B")
                self._pool = ctx.Pool(procs, initializer=_init_shm, initargs=(self._shm.name, n, backend))
            else:
                self._pool = ctx.Pool(procs, initializer=_init, initargs=(data, backend))
        except BaseException:
            self._release()
            raise
        self.shared = bool(shared)

    def map(self, fn, iterable, chunksize=None):
        return self._pool.map(fn, iterable, chunksize)

    def close(self):
        self._pool.close()

    def join(self):
        self._pool.join()
        self._release()

    def terminate(self):
        self._pool.terminate()
        self._pool.join()
        self._release()

    def _release(self):
        if self._owns_thread_slot:
            DataPool._thread_pool_alive = self._owns_thread_slot = False
        shm, self._shm = self._shm, None
        if shm is not None:
            shm.close()
            try:
                shm.unlink()
            except FileNotFoundError:
                pass

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        if self._pool is not None:
            self.terminate()
        else:
            self._release()
        return False


def make_pool(procs: int, data, *, backend: str = "python", shared: bool | None = None,
              method: str | None = None, executor: str = "process") -> DataPool:
    """Validated pool (see DataPool): rejects data that could overflow under some bracketing."""
    return DataPool(procs, data, backend=backend, shared=shared, method=method, executor=executor)


def warm_up(pool, procs: int, tries: int = 50) -> bool:
    """Return once `procs` distinct workers have answered (spawn start-up is lazy).  Threads share one pid, so a
    thread pool needs no warm-up.  Warns (and returns False) if some workers never answered: the timings that
    follow would then include worker start-up."""
    if getattr(pool, "executor", "process") == "thread":
        return True
    seen: set[int] = set()
    for _ in range(tries):
        seen.update(pool.map(_w_pid, range(4 * procs), chunksize=1))
        if len(seen) >= procs:
            return True
    import warnings
    warnings.warn(f"only {len(seen)} of {procs} workers answered the warm-up; timings may include start-up cost")
    return False


# ----------------------------------------------------------------------------
# Parallel orchestration.  Each returns (packed_result, critical_path_seconds)
#   critical_path = slowest task + master merge  == the wall time on >= P idle cores
# ----------------------------------------------------------------------------
def par_chunked_left(pool, n: int, p: int):
    res = pool.map(_w_left, chunk_bounds(n, p), chunksize=1)
    t = pc()
    out = left_reduce(array("I", [x[0] for x in res]))
    return out, _record(res) + (pc() - t)


def par_canon_tree(pool, n: int, p: int, block: int):
    check_block(block)
    if p < 1:
        raise ValueError("p must be >= 1")
    nb = -(-n // block)
    per = -(-nb // p) if nb else 0
    tasks = [(w * per * block, min(n, (w + 1) * per * block), block) for w in range(p) if w * per * block < n]
    res = pool.map(_w_blocks, tasks, chunksize=1)
    t = pc()
    out = tree_reduce([x for part in (y[0] for y in res) for x in part])
    return out, _record(res) + (pc() - t)


def par_balance(pool, n: int, p: int):
    res = pool.map(_w_totals, chunk_bounds(n, p), chunksize=1)
    t = pc()
    tot = [sum(x[0][k] for x in res) for k in range(3)]
    out = pack_pl(balance_from_totals(tot))
    return out, _record(res) + (pc() - t)


def par_center(pool, n: int, p: int):
    res = pool.map(_w_totals, chunk_bounds(n, p), chunksize=1)
    t = pc()
    out = pack_pl(spectrum_center([sum(x[0][k] for x in res) for k in range(3)]))
    return out, _record(res) + (pc() - t)


def par_ray_grouped(pool, n: int, p: int, order=(0, 1, 2)):
    res = pool.map(_w_totals, chunk_bounds(n, p), chunksize=1)
    t = pc()
    tot = [sum(x[0][k] for x in res) for k in range(3)]
    out = pack_pl(ray_grouped(tot, order))
    return out, _record(res) + (pc() - t)


# ----------------------------------------------------------------------------
# Experiments
# ----------------------------------------------------------------------------
def fmt(w: int) -> str:
    return repr(unpack(w))


def timed(fn, reps: int, clock=pc, agg=statistics.median):
    """Run fn `reps` times; return (aggregate of clock deltas, last result)."""
    out, ts = None, []
    for _ in range(reps):
        t = clock()
        out = fn()
        ts.append(clock() - t)
    return agg(ts), out


def experiment_benchmark(ns, procs, reps, maxmag, seed, kind, block, backend="python", shared=None, method=None):
    print(f"\n=== EXPERIMENT 1: benchmark  (cores visible: {os.cpu_count()}, workers: {procs}, backend: {backend}, "
          f"data: {kind}, |mag| <= {maxmag}, block = {block}) ===")
    reps = max(reps, 5)
    for n in ns:
        data = make_data(n, maxmag, seed, kind)
        t = pc()
        pool = make_pool(procs, data, backend=backend, shared=shared, method=method)
        try:
            warm_up(pool, procs)
            startup = pc() - t
            ref = left_reduce(data)
            rows = []
            # ONE clock (CPU time) and ONE statistic (median) for every row, sequential or parallel
            seq_a, r = timed(lambda: left_reduce(data), reps, time.process_time)
            rows.append(("A  LEFT (sequential)", seq_a, r, None))
            seq_c, r = timed(lambda: tree_reduce(data), reps, time.process_time)
            rows.append(("C0 CANON-TREE (sequential)", seq_c, r, None))
            seq_cp = {"B": seq_a, "C": seq_c}                 # like-for-like sequential baselines
            for name, f in (("B  CHUNKED-LEFT (parallel)", lambda: par_chunked_left(pool, n, procs)),
                            ("C  CANON-TREE  (parallel)", lambda: par_canon_tree(pool, n, procs, block)),
                            ("D  BALANCE     (parallel)", lambda: par_balance(pool, n, procs)),
                            ("E  RAY-GROUPED (parallel)", lambda: par_ray_grouped(pool, n, procs))):
                runs = [f() for _ in range(reps)]
                rows.append((name, statistics.median(cp for _, cp in runs), runs[-1][0], name[0]))
        finally:
            pool.close()
            pool.join()
        print(f"\n n = {n:>9,}   pool start-up (all workers answered, data shipped): {startup*1e3:7.1f} ms")
        print(f" {'strategy':30} {'cpu/crit.path ms':>17} {'vs A':>7} {'self-speedup':>13}  {'result':>9} {'d(.,A)':>9}")
        for name, cp, r, key in rows:
            own = f"{seq_cp[key]/cp:11.2f}x" if key in seq_cp else f"{'-':>12}"
            print(f" {name:30} {cp*1e3:17.2f} {seq_a/cp:6.2f}x {own}  {fmt(r):>9} {packed_dist(r, ref):9d}")
    print("\n cpu/crit.path = median over reps; sequential rows: process CPU time; parallel rows: slowest worker CPU time")
    print("                 + master merge (= wall time with >= P idle cores, minus IPC).  Same clock, same statistic.")
    print(" vs A         = speed-up over sequential LEFT; mixes kernel cost with parallelism (BALANCE's loop is simply cheaper)")
    print(" self-speedup = like-for-like: B vs sequential LEFT, C vs sequential CANON-TREE (D has no sequential twin)")


def experiment_p_invariance(n, maxmag, seed, kind, block, backend="python"):
    """Runs the REAL orchestration for several worker counts P and block sizes B."""
    data = make_data(n, maxmag, seed, kind)
    canon, bal, grp = canon_tree(data), flat_balance(data), flat_ray_grouped(data)
    print(f"\n=== EXPERIMENT 2: does the answer depend on the number of workers P?  (n={n:,}, {kind}) ===")
    print(f" {'P':>3} {'CHUNKED-LEFT':>14} {'CANON-TREE':>12} {'BALANCE':>9} {'RAY-GROUPED':>12}")
    for p in (1, 2, 3, 4, 5, 8, 16):
        with make_pool(min(p, os.cpu_count() or 1), data, backend=backend) as pool:
            a = par_chunked_left(pool, n, p)[0]
            for b in (1, 16, block, 4096):
                assert par_canon_tree(pool, n, p, b)[0] == canon, f"CANON-TREE changed with P={p}, B={b}"
            c = par_canon_tree(pool, n, p, block)[0]
            d = par_balance(pool, n, p)[0]
            assert d == bal, f"BALANCE changed with P={p}"
            e = par_ray_grouped(pool, n, p)[0]
            assert e == grp, f"RAY-GROUPED changed with P={p}"
        print(f" {p:>3} {fmt(a):>14} {fmt(c):>12} {fmt(d):>9} {fmt(e):>12}")
    print(f" LEFT (reference) = {fmt(left_reduce(data))}")
    print(" CANON-TREE, BALANCE and RAY-GROUPED identical for every tested P (and power-of-two B)  [asserted]; CHUNKED-LEFT is not")


def experiment_statistics(n, trials, maxmag, kind, seed):
    print(f"\n=== EXPERIMENT 3: how far apart are the strategies?  ({trials} random inputs, n={n:,}, |mag|<={maxmag}, {kind}) ===")
    pairs = {
        "TREE   vs LEFT": lambda d: (canon_tree(d), left_reduce(d)),
        "CHK(4) vs LEFT": lambda d: (chunked_left(d, 4), left_reduce(d)),
        "CHK(4) vs CHK(8)": lambda d: (chunked_left(d, 4), chunked_left(d, 8)),
        "BAL    vs LEFT": lambda d: (flat_balance(d), left_reduce(d)),
        "BAL    vs TREE": lambda d: (flat_balance(d), canon_tree(d)),
        "TUG    vs BAL": lambda d: (flat_tug(d), flat_balance(d)),
        "GROUP  vs BAL": lambda d: (flat_ray_grouped(d), flat_balance(d)),
        "CENTER vs BAL": lambda d: (flat_center(d), flat_balance(d)),
        "GROUP  vs TREE": lambda d: (flat_ray_grouped(d), canon_tree(d)),
    }
    acc = {k: [] for k in pairs}
    for t in range(trials):
        d = make_data(n, maxmag, seed + t, kind)
        for k, f in pairs.items():
            a, b = f(d)
            acc[k].append(packed_dist(a, b))
    print(f" {'pair':18} {'P[differ]':>10} {'mean d':>9} {'median d':>9} {'max d':>9}")
    for k, v in acc.items():
        print(f" {k:18} {sum(1 for x in v if x)/trials:10.2%} {statistics.mean(v):9.1f} {statistics.median(v):9.1f} {max(v):9d}")


def experiment_region_oracle(n, maxmag, seed, kind):
    """Spectrum theorem as a correctness oracle: every bracketing result lies in the lane-potential region
    and within min(totals) of Balance.  Balance itself need not (it is not a bracketing)."""
    data = make_data(n, maxmag, seed, kind)
    t = totals_kernel(data, 0, len(data))
    print(f"\n=== EXPERIMENT 4: spectrum-theorem oracle  (n={n:,}, {kind}, ray totals {t}, min = {gap_bound(t)}) ===")
    print(f" {'strategy':18} {'result':>9} {'in region':>10} {'d(., Balance)':>14} {'<= min(t)':>10}")
    bal = flat_balance(data)
    rows = [("LEFT", left_reduce(data)), ("CHUNKED(4)", chunked_left(data, 4)), ("CANON-TREE", canon_tree(data)),
            ("RAY-GROUPED", flat_ray_grouped(data)), ("SMALLEST-FIRST", flat_smallest_first(data)),
            ("CENTER", flat_center(data)),
            ("BALANCE", bal)]
    for name, w in rows:
        ok, d = in_region(t, unpack(w)), packed_dist(w, bal)
        print(f" {name:18} {fmt(w):>9} {str(ok):>10} {d:>14} {str(d <= gap_bound(t)):>10}")
        if name != "BALANCE":
            assert ok and d <= gap_bound(t), f"{name} violates the spectrum theorem"


def experiment_numpy(n, maxmag, seed):
    """Vectorised kernels (track2_numpy) must equal the Python kernels bit for bit; report single-core speed-ups."""
    import track2_numpy as tn
    print(f"\n=== EXPERIMENT 5: numpy kernels vs pure Python (single process, n={n:,}) ===")
    print(f" {'kernel':22} {'python ms':>10} {'numpy ms':>9} {'speed-up':>9}  equal")
    for kind in ("uniform", "runs"):
        data = make_data(n, maxmag, seed, kind)
        for name, py, npf in (("totals (D/E/F)", lambda: totals_kernel(data, 0, len(data)), lambda: tn.totals_np(data)),
                              ("canonical tree (C)", lambda: tree_reduce(data), lambda: tn.tree_reduce_np(data))):
            a, ra = timed(py, 3, time.process_time)
            b, rb = timed(npf, 3, time.process_time)
            assert ra == rb, f"numpy kernel {name} disagrees with the reference on {kind} data"
            print(f" {name + ' ' + kind[:3]:22} {a*1e3:10.1f} {b*1e3:9.1f} {a/b:8.1f}x  {ra == rb}")


def correctness_check() -> None:
    """parallel == single-process reference, for several (n, P) and BOTH worker backends, incl. n = 0, 1, P > n."""
    for backend in ("python", "numpy"):
        for n in (0, 1, 2, 3, 1000, 4097):
            d = make_data(n, 9, 1)
            with make_pool(3, d, backend=backend) as pool:
                for p in (1, 2, 3, 7):
                    assert par_chunked_left(pool, n, p)[0] == chunked_left(d, p)
                    assert par_canon_tree(pool, n, p, 64)[0] == canon_tree(d)
                    assert par_balance(pool, n, p)[0] == flat_balance(d)
                    assert par_ray_grouped(pool, n, p)[0] == flat_ray_grouped(d)
                    assert par_center(pool, n, p)[0] == flat_center(d)
    print("correctness: parallel results == single-process reference for all tested (n, P), python AND numpy "
          "backends, incl. n=0,1 and P>n  [OK]")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, nargs="+", default=[10_000, 1_000_000])
    ap.add_argument("--procs", type=int, default=None, help="workers (default: usable CPUs of this process/container)")
    ap.add_argument("--reps", type=int, default=5)
    ap.add_argument("--maxmag", type=int, default=255)
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--block", type=pow2, default=1024, help="power of two")
    ap.add_argument("--trials", type=int, default=100)
    ap.add_argument("--backend", choices=["python", "numpy", "native"], default="python", help="kernels inside the workers")
    ap.add_argument("--shared", choices=["auto", "yes", "no"], default="auto",
                    help="shared-memory data transfer (auto: iff the start method is not fork)")
    ap.add_argument("--start-method", choices=["fork", "spawn", "forkserver"], default=None)
    a = ap.parse_args()
    a.procs = a.procs or available_cpus()
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")

    correctness_check()
    for kind in ("uniform", "runs"):
        experiment_benchmark(a.n, a.procs, a.reps, a.maxmag, a.seed, kind, a.block, a.backend,
                             {"auto": None, "yes": True, "no": False}[a.shared], a.start_method)
    experiment_p_invariance(10_000, 9, a.seed, "uniform", a.block, a.backend)
    experiment_p_invariance(10_000, 9, a.seed, "runs", a.block, a.backend)
    experiment_statistics(10_000, a.trials, 9, "uniform", a.seed)
    experiment_statistics(10_000, a.trials, 9, "runs", a.seed)
    for kind in ("uniform", "runs"):
        experiment_region_oracle(10_000, 9, a.seed, kind)
    experiment_numpy(a.n[-1], a.maxmag, a.seed)


if __name__ == "__main__":
    main()
