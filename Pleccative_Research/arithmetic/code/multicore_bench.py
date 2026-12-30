#!/usr/bin/env python3
"""
multicore_bench.py -- measure REAL multicore behaviour of the pleccative reductions on the machine you run it on.

    python multicore_bench.py --quick          # ~1 minute: smoke test, small sizes
    python multicore_bench.py                  # full run, typically 5-15 minutes on 4-16 cores
    python multicore_bench.py --out results    # directory for the JSON file (default: ./bench_results)

It writes ONE json file (machine description + every measurement).  Send that file back (or run
analyze_multicore.py on it) and the paper / README tables are regenerated from measured wall-clock times.

What it measures (all times are WALL-CLOCK, perf_counter, median of --reps after a warm-up call):
  1. correctness gate   every (backend, executor, P) must reproduce the single-process reference exactly
  2. strong scaling     fixed n, P = 1 ... cores ... 2*cores, strategies balance / canon_tree / chunked_left,
                        backends python / numpy, executors process / thread; speed-up is reported against the
                        SEQUENTIAL KERNEL OF THE SAME BACKEND (so vectorisation and parallelism are not mixed)
  3. size sweep         break-even n: smallest n for which the pool beats the sequential kernel
  4. block sweep        best block size for the canonical tree
  5. start-up cost      pool creation + warm-up for each start method, pickled vs shared memory
  plus per-task imbalance (slowest task / mean task) and overlap efficiency (sum of task times / (P * wall)).

For clean numbers: plug the laptop in, use the high-performance power plan, close browsers and other heavy
programs, and run it twice (compare the two files).
"""
from __future__ import annotations

import argparse
import datetime
import json
import multiprocessing as mp
import os
import platform
import statistics
import subprocess
import sys
import time
from array import array

import track2_parallel as t2

try:
    import numpy as np
    import track2_numpy as tn
    HAVE_NP = True
except ImportError:                                   # the benchmark still runs (python backend only)
    np = tn = None
    HAVE_NP = False

pc = time.perf_counter


# ----------------------------------------------------------------------------------------------
# machine description
# ----------------------------------------------------------------------------------------------
def _cpu_model() -> str:
    try:
        if sys.platform.startswith("linux"):
            with open("/proc/cpuinfo") as f:
                for line in f:
                    if line.lower().startswith("model name"):
                        return line.split(":", 1)[1].strip()
        if sys.platform == "darwin":
            return subprocess.check_output(["sysctl", "-n", "machdep.cpu.brand_string"], text=True).strip()
    except Exception:
        pass
    return platform.processor() or platform.machine()


def machine_info() -> dict:
    info = {
        "timestamp": datetime.datetime.now().isoformat(timespec="seconds"),
        "platform": platform.platform(),
        "python": f"{platform.python_implementation()} {platform.python_version()}",
        "numpy": np.__version__ if HAVE_NP else None,
        "cpu_model": _cpu_model(),
        "os_cpu_count": os.cpu_count(),
        "usable_cpus": t2.available_cpus(),
        "default_start_method": mp.get_start_method(allow_none=False),
        "start_methods": mp.get_all_start_methods(),
        "physical_cores": None, "ram_gb": None, "cpu_freq_mhz": None,
    }
    try:
        import psutil
        info["physical_cores"] = psutil.cpu_count(logical=False)
        info["ram_gb"] = round(psutil.virtual_memory().total / 2**30, 1)
        f = psutil.cpu_freq()
        info["cpu_freq_mhz"] = round(f.max or f.current) if f else None
    except ImportError:
        try:
            info["ram_gb"] = round(os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") / 2**30, 1)
        except (AttributeError, ValueError, OSError):
            pass
    return info


# ----------------------------------------------------------------------------------------------
# data + timing helpers
# ----------------------------------------------------------------------------------------------
def fast_data(n: int, seed: int = 2026, maxmag: int = 255) -> array:
    """Uniform random packed words (rays uniform, magnitudes 1..maxmag); vectorised when numpy is present."""
    if not HAVE_NP:
        return t2.make_data(n, maxmag, seed)
    rng = np.random.default_rng(seed)
    words = (rng.integers(0, 3, n, dtype=np.uint32) << np.uint32(30)) | rng.integers(1, maxmag + 1, n, dtype=np.uint32)
    d = array("I")
    d.frombytes(words.astype(np.uint32).tobytes())
    t2.assert_no_overflow(d)
    return d


def stats_ms(ts: list[float]) -> dict:
    ms = sorted(t * 1e3 for t in ts)
    q = statistics.quantiles(ms, n=4) if len(ms) >= 4 else [ms[0], statistics.median(ms), ms[-1]]
    return {"median_ms": statistics.median(ms), "min_ms": ms[0], "max_ms": ms[-1], "q1_ms": q[0], "q3_ms": q[2],
            "mean_ms": statistics.mean(ms), "stdev_ms": statistics.stdev(ms) if len(ms) > 1 else 0.0, "reps": len(ms)}


def time_call(f, reps: int, warm: int = 1) -> dict:
    for _ in range(warm):
        f()
    ts = []
    for _ in range(reps):
        t = pc(); f(); ts.append(pc() - t)
    return stats_ms(ts)


def time_parallel(call, P: int, reps: int, warm: int = 1) -> dict:
    """Wall-clock of a par_* call plus imbalance / overlap computed from the per-task spans it recorded."""
    for _ in range(warm):
        call()
    walls, imb, ovl = [], [], []
    for _ in range(reps):
        t = pc(); call(); w = pc() - t
        walls.append(w)
        busy = [b - a for a, b in t2.LAST_SPANS]
        if busy and w > 0:
            mean = sum(busy) / len(busy)
            imb.append(max(busy) / mean if mean > 0 else 1.0)
            ovl.append(sum(busy) / (P * w))
    out = stats_ms(walls)
    out["imbalance_median"] = statistics.median(imb) if imb else None       # 1.0 = perfectly balanced tasks
    out["overlap_eff_median"] = statistics.median(ovl) if ovl else None     # 1.0 = every worker busy the whole call
    return out


def auto_block(n: int, P: int, lo: int = 1024, hi: int = 1 << 20) -> int:
    """power of two giving roughly 8 blocks per worker (keeps the serial merge of block results small)"""
    b = 1
    while b * 2 <= max(1, n // (8 * P)):
        b *= 2
    return min(max(b, lo), hi)


def procs_list(cores: int, quick: bool) -> list[int]:
    ps = {1, 2, 4, 8, 16, 32, 64}
    ps = {p for p in ps if p <= cores} | {cores, min(2 * cores, 64)}
    if quick:
        ps = {1, min(2, max(cores, 2)), cores}
    return sorted(ps)


# ----------------------------------------------------------------------------------------------
# strategies: (sequential kernel, parallel call) per backend
# ----------------------------------------------------------------------------------------------
def sequential(strategy: str, backend: str, d: array):
    n = len(d)
    if strategy == "balance":
        return (lambda: t2.totals_kernel(d, 0, n)) if backend == "python" else (lambda: tn.totals_np(d))
    if strategy == "canon_tree":
        return (lambda: t2.tree_reduce(d)) if backend == "python" else (lambda: tn.tree_reduce_np(d))
    if strategy == "chunked_left":
        return lambda: t2.left_reduce(d)
    raise ValueError(strategy)


def parallel(strategy: str, pool, n: int, P: int, block: int):
    if strategy == "balance":
        return lambda: t2.par_balance(pool, n, P)
    if strategy == "canon_tree":
        return lambda: t2.par_canon_tree(pool, n, P, block)
    if strategy == "chunked_left":
        return lambda: t2.par_chunked_left(pool, n, P)
    raise ValueError(strategy)


def reference(strategy: str, d: array, P: int = 4, block: int = 1024):
    return {"balance": t2.flat_balance, "canon_tree": t2.canon_tree,
            "chunked_left": lambda x: t2.chunked_left(x, P)}[strategy](d)


COMBOS = [("balance", "python", "process"), ("balance", "numpy", "process"), ("balance", "numpy", "thread"),
          ("balance", "python", "thread"), ("canon_tree", "python", "process"), ("canon_tree", "numpy", "process"),
          ("canon_tree", "numpy", "thread"), ("chunked_left", "python", "process")]


def combos():
    return [c for c in COMBOS if HAVE_NP or c[1] == "python"]


def log(msg: str) -> None:
    print(msg, flush=True)


# ----------------------------------------------------------------------------------------------
# experiments
# ----------------------------------------------------------------------------------------------
def exp_invariance(cfg, cores, errors) -> list:
    log("\n[1/5] correctness gate: every backend/executor/P must reproduce the single-process reference")
    d = fast_data(200_000, seed=7)
    ref = {s: reference(s, d, P=4) for s in ("balance", "canon_tree")}
    rows, ok_all = [], True
    for backend in ("python", "numpy") if HAVE_NP else ("python",):
        for executor in ("process", "thread"):
            for P in sorted({1, 2, cores, min(2 * cores, 16)}):
                try:
                    with t2.make_pool(P, d, backend=backend, executor=executor) as pool:
                        t2.warm_up(pool, P)
                        res = {"balance": t2.par_balance(pool, len(d), P)[0]}
                        res["canon_tree"] = [t2.par_canon_tree(pool, len(d), P, b)[0] for b in (256, 4096)]
                        rep = [t2.par_balance(pool, len(d), P)[0] for _ in range(5)] + \
                              [t2.par_canon_tree(pool, len(d), P, 1024)[0] for _ in range(5)]
                        good = (res["balance"] == ref["balance"] and all(x == ref["canon_tree"] for x in res["canon_tree"])
                                and rep[:5] == [ref["balance"]] * 5 and rep[5:] == [ref["canon_tree"]] * 5)
                except Exception as e:                       # pragma: no cover - reported, not fatal
                    good = False
                    errors.append(f"invariance {backend}/{executor}/P={P}: {e!r}")
                ok_all &= good
                rows.append({"backend": backend, "executor": executor, "P": P, "identical_to_reference": good})
    log(f"      {'ALL IDENTICAL' if ok_all else 'MISMATCH FOUND (see json)'}  ({len(rows)} configurations)")
    return rows


def exp_strong_scaling(cfg, cores, errors):
    n, reps = cfg["n_scal"], cfg["reps"]
    log(f"\n[2/5] strong scaling: n = {n:,}, P in {cfg['procs']}, {reps} reps")
    d = fast_data(n)
    seq = {}
    for strat, backend, _ in combos():
        key = f"{strat}/{backend}"
        if key not in seq:
            seq[key] = time_call(sequential(strat, backend, d), max(3, reps // 2))
            log(f"      sequential {key:22} {seq[key]['median_ms']:9.1f} ms")
    rows = []
    for backend, executor in sorted({(b, e) for _, b, e in combos()}):
        for P in cfg["procs"]:
            t0 = pc()
            try:
                pool = t2.make_pool(P, d, backend=backend, executor=executor)
            except Exception as e:
                errors.append(f"pool {backend}/{executor}/P={P}: {e!r}")
                continue
            try:
                t2.warm_up(pool, P)
                startup = (pc() - t0) * 1e3
                for strat, b2, e2 in combos():
                    if (b2, e2) != (backend, executor):
                        continue
                    block = auto_block(n, P)
                    try:
                        r = time_parallel(parallel(strat, pool, n, P, block), P, reps)
                    except Exception as e:
                        errors.append(f"scaling {strat}/{backend}/{executor}/P={P}: {e!r}")
                        continue
                    s = seq[f"{strat}/{backend}"]["median_ms"]
                    r.update(strategy=strat, backend=backend, executor=executor, P=P, n=n, block=block,
                             seq_same_backend_ms=s, startup_ms=startup,
                             speedup_vs_seq_same_backend=s / r["median_ms"],
                             speedup_vs_seq_python=seq[f"{strat}/python"]["median_ms"] / r["median_ms"]
                             if f"{strat}/python" in seq else None)
                    r["efficiency"] = r["speedup_vs_seq_same_backend"] / P
                    rows.append(r)
                    log(f"      {strat:12} {backend:6} {executor:7} P={P:<3} {r['median_ms']:9.1f} ms  "
                        f"x{r['speedup_vs_seq_same_backend']:5.2f} (eff {r['efficiency']:4.2f})  "
                        f"imbalance {r['imbalance_median'] or 0:4.2f}")
            finally:
                pool.terminate()
    return {"sequential": seq, "rows": rows}


def exp_size_sweep(cfg, cores, errors) -> list:
    P = cores
    log(f"\n[3/5] size sweep at P = {P} (break-even)")
    rows = []
    for n in cfg["sizes"]:
        d = fast_data(n)
        for backend in ("python", "numpy") if HAVE_NP else ("python",):
            try:
                with t2.make_pool(P, d, backend=backend) as pool:
                    t2.warm_up(pool, P)
                    for strat in ("balance", "canon_tree"):
                        if backend == "python" and strat == "canon_tree" and n > cfg["py_tree_max"]:
                            continue
                        reps = cfg["reps"] if n <= 3_000_000 else max(3, cfg["reps"] // 2)
                        s = time_call(sequential(strat, backend, d), reps)
                        r = time_parallel(parallel(strat, pool, n, P, auto_block(n, P)), P, reps)
                        r.update(strategy=strat, backend=backend, executor="process", P=P, n=n,
                                 seq_same_backend_ms=s["median_ms"], speedup_vs_seq_same_backend=s["median_ms"] / r["median_ms"])
                        rows.append(r)
                        log(f"      n={n:>10,} {strat:11} {backend:6} seq {s['median_ms']:9.2f} ms  par {r['median_ms']:9.2f} ms  "
                            f"x{r['speedup_vs_seq_same_backend']:5.2f}")
            except Exception as e:
                errors.append(f"size sweep n={n} {backend}: {e!r}")
    return rows


def exp_block_sweep(cfg, cores, errors) -> list:
    n, P = cfg["n_scal"], cores
    log(f"\n[4/5] block-size sweep: canonical tree, n = {n:,}, P = {P}")
    d = fast_data(n)
    rows = []
    for backend in ("python", "numpy") if HAVE_NP else ("python",):
        try:
            with t2.make_pool(P, d, backend=backend) as pool:
                t2.warm_up(pool, P)
                for block in cfg["blocks"]:
                    r = time_parallel(lambda: t2.par_canon_tree(pool, n, P, block), P, cfg["reps"])
                    r.update(strategy="canon_tree", backend=backend, executor="process", P=P, n=n, block=block)
                    rows.append(r)
                    log(f"      {backend:6} block={block:>8,} {r['median_ms']:9.1f} ms")
        except Exception as e:
            errors.append(f"block sweep {backend}: {e!r}")
    return rows


def exp_startup(cfg, cores, errors) -> list:
    n, P = cfg["n_scal"], cores
    log(f"\n[5/5] pool start-up (creation + warm-up), n = {n:,}, P = {P}")
    d = fast_data(n)
    rows = []
    for method in mp.get_all_start_methods():
        for shared in ([False] if method == "fork" else [False, True]):
            ts = []
            for _ in range(3):
                t = pc()
                try:
                    pool = t2.make_pool(P, d, shared=shared, method=method)
                except Exception as e:
                    errors.append(f"startup {method}/{shared}: {e!r}")
                    break
                try:
                    t2.warm_up(pool, P)
                    ts.append(pc() - t)
                finally:
                    pool.terminate()
            if ts:
                r = stats_ms(ts)
                r.update(start_method=method, shared_memory=shared, P=P, n=n)
                rows.append(r)
                log(f"      {method:10} shared={str(shared):5} {r['median_ms']:9.1f} ms")
    return rows


# ----------------------------------------------------------------------------------------------
def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--quick", action="store_true", help="small sizes, 3 reps (about a minute)")
    ap.add_argument("--out", default="bench_results", help="output directory")
    ap.add_argument("--n", type=int, default=None, help="n for strong scaling / block sweep / start-up")
    ap.add_argument("--reps", type=int, default=None)
    ap.add_argument("--procs-list", type=str, default=None, help="e.g. 1,2,4,8")
    ap.add_argument("--skip", type=str, default="", help="comma list of: invariance,scaling,size,block,startup")
    a = ap.parse_args()

    cores = t2.available_cpus()
    cfg = {
        "quick": a.quick,
        "n_scal": a.n or (200_000 if a.quick else 4_000_000),
        "reps": a.reps or (3 if a.quick else 7),
        "sizes": [10_000, 100_000, 1_000_000] if a.quick else [10_000, 30_000, 100_000, 300_000, 1_000_000, 3_000_000, 10_000_000],
        "blocks": [256, 4096] if a.quick else [64, 256, 1024, 4096, 16384, 65536, 262144],
        "py_tree_max": 1_000_000 if a.quick else 4_000_000,
        "procs": [int(x) for x in a.procs_list.split(",")] if a.procs_list else procs_list(cores, a.quick),
    }
    skip = {s.strip() for s in a.skip.split(",") if s.strip()}
    info = machine_info()
    log("pleccative multicore benchmark")
    for k, v in info.items():
        log(f"  {k:22} {v}")
    log(f"  config                 {cfg}")
    if cores == 1:
        log("\n  NOTE: only one usable CPU was detected; scaling numbers will show no parallel gain.")
    errors: list = []
    out: dict = {"meta": info, "config": cfg, "errors": errors}
    t_start = pc()
    if "invariance" not in skip:
        out["invariance"] = exp_invariance(cfg, cores, errors)
    if "scaling" not in skip:
        out["strong_scaling"] = exp_strong_scaling(cfg, cores, errors)
    if "size" not in skip:
        out["size_sweep"] = exp_size_sweep(cfg, cores, errors)
    if "block" not in skip:
        out["block_sweep"] = exp_block_sweep(cfg, cores, errors)
    if "startup" not in skip:
        out["startup"] = exp_startup(cfg, cores, errors)
    out["elapsed_s"] = pc() - t_start

    os.makedirs(a.out, exist_ok=True)
    host = platform.node().replace(" ", "_") or "machine"
    path = os.path.join(a.out, f"multicore_{host}_{datetime.datetime.now():%Y%m%d_%H%M%S}.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=1)
    log(f"\nfinished in {out['elapsed_s']:.0f} s; {len(errors)} non-fatal error(s)")
    for e in errors[:10]:
        log(f"  ! {e}")
    log(f"results written to {path}\nSend this file back, or run:  python analyze_multicore.py {path}")


if __name__ == "__main__":
    main()
