"""Wall-clock comparison of Python, NumPy and native kernels.
Parallel rows compare only identical algorithms against the same backend.
Run after build_native.py. Output raw samples, host info and correctness results.
"""
from __future__ import annotations
import argparse
import json
import statistics
import time
from pathlib import Path
import track2_parallel as t
import track2_native as c
import track2_numpy as np
from multicore_bench import machine_info, fast_data


def timing(fn, expected, reps):
    assert fn() == expected, "correctness gate failed"
    samples = []
    for _ in range(reps):
        start = time.perf_counter()
        result = fn()
        elapsed = time.perf_counter() - start
        assert result == expected, "measured result disagreed with reference"
        samples.append(elapsed*1000)
    return {"median_ms": statistics.median(samples), "samples_ms": samples}


def benchmark(n, reps, ps, block):
    d = fast_data(n)
    refs = {"left": t.left_reduce(d), "tree": t.tree_reduce(d), "totals": t.totals_kernel(d, 0, n)}
    out = {"meta": machine_info(), "config": {"n": n, "reps": reps, "workers": ps, "block": block, "seed": 2026},
           "sequential": [], "parallel": []}
    kernels = {
        "python": {"left": lambda: t.left_reduce(d), "tree": lambda: t.tree_reduce(d),
                   "totals": lambda: t.totals_kernel(d, 0, n)},
        "numpy": {"tree": lambda: np.tree_reduce_np(d), "totals": lambda: np.totals_np(d)},
        "native": {"left": lambda: c.left_reduce_native(d), "tree": lambda: c.tree_reduce_native(d),
                   "totals": lambda: c.totals_native(d)},
    }
    seq = {}
    for backend, fs in kernels.items():
        for strategy, fn in fs.items():
            row = timing(fn, refs[strategy], reps)
            seq[backend, strategy] = row["median_ms"]
            row.update(backend=backend, strategy=strategy, result=refs[strategy])
            row["speedup_vs_python"] = seq["python", strategy] / row["median_ms"]
            out["sequential"].append(row)
            print(f"{backend:7} {strategy:6} {row['median_ms']:9.3f} ms  {row['speedup_vs_python']:7.2f}x vs Python", flush=True)
    # par_balance includes a tiny scalar postprocessing step. Use equivalent
    # sequential balance (rather than raw totals) for its speedup denominator.
    bal = t.flat_balance(d)
    for backend in ("numpy", "native"):
        seqbal = timing(lambda: t.pack_pl(t.balance_from_totals(kernels[backend]["totals"]())), bal, reps)
        for p in ps:
            start = time.perf_counter()
            with t.make_pool(p, d, backend=backend, executor="thread") as pool:
                startup_ms = (time.perf_counter() - start)*1000
                for strategy, fn, expected, baseline in (
                    ("tree", lambda: t.par_canon_tree(pool, n, p, block)[0], refs["tree"], seq[backend, "tree"]),
                    ("balance", lambda: t.par_balance(pool, n, p)[0], bal, seqbal["median_ms"]),
                ):
                    row = timing(fn, expected, reps)
                    row.update(backend=backend, strategy=strategy, workers=p, startup_ms=startup_ms,
                               baseline_ms=baseline, speedup_same_backend=baseline/row["median_ms"], result=expected)
                    out["parallel"].append(row)
                    print(f"{backend:7} {strategy:7} P={p:<2} {row['median_ms']:9.3f} ms  {row['speedup_same_backend']:6.2f}x same backend", flush=True)
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--n", type=int, default=1_000_000)
    p.add_argument("--reps", type=int, default=7)
    p.add_argument("--workers", type=int, nargs="+", default=[1, 2, 4, 8])
    p.add_argument("--block", type=t.pow2, default=16384)
    p.add_argument("--out", type=Path, default=Path("../logs/native_bench.json"))
    args = p.parse_args()
    if args.n < 1 or args.reps < 3 or min(args.workers) < 1:
        p.error("n/workers must be positive; use at least three repetitions")
    c.library()
    result = benchmark(args.n, args.reps, args.workers, args.block)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
