import time, statistics
import track2_parallel as t2

def startup(method, shared, n, procs=4, reps=3):
    data = t2.make_data(n, 255, 1)
    ts = []
    for _ in range(reps):
        t = time.perf_counter()
        pool = t2.make_pool(procs, data, shared=shared, method=method)
        try:
            t2.warm_up(pool, procs)
            ts.append(time.perf_counter() - t)
        finally:
            pool.terminate()
    return statistics.median(ts) * 1e3

if __name__ == "__main__":
    print(f"{'n':>10} {'start method':>13} {'transfer':>10} {'start-up ms (median of 3)':>26}", flush=True)
    for n in (1_000_000, 4_000_000):
        for method, shared in (("fork", False), ("spawn", False), ("spawn", True)):
            label = "shared" if shared else ("pickled" if method == "spawn" else "inherited")
            print(f"{n:>10,} {method:>13} {label:>10} {startup(method, shared, n):>26.1f}", flush=True)
