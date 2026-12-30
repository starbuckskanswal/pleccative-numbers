# Getting real multicore numbers on your machine

Everything so far was timed on a **one-core** sandbox, so the parallel speed-ups in the paper are *critical-path estimates*
(slowest worker's CPU time + merge). This guide produces **measured wall-clock** numbers on your hardware.
You run one script, it writes one JSON file, and that file is all that is needed to regenerate the paper's parallel tables.

## 1. Prerequisites (5 minutes)
* Python 3.10 or newer (3.12 recommended).  Check: `python --version` (Windows: `py -3 --version`).
* Install packages:
  ```
  pip install numpy pytest             # required
  pip install psutil matplotlib        # optional: physical-core count, RAM, plots
  ```
* Unzip the project and open a terminal in `pleccative_project/code`.
  (On Windows use PowerShell or cmd. Run the scripts **as files**, not pasted into a Python prompt: Windows and macOS start workers
  with `spawn`, which re-imports the script.)

## 2. Smoke test (about 1 minute)
```
python multicore_bench.py --quick
```
Look at the first lines it prints:
* `usable_cpus` must equal the number of logical CPUs you expect. If it prints 1 (or fewer than you expect) tell me: it means the
  process is limited by CPU affinity or a container/VM quota, and the numbers will not show parallel gain.
* `[1/5] ... ALL IDENTICAL` means every backend / executor / worker count reproduced the sequential reference exactly.

## 3. Full run (typically 5-15 minutes)
```
python multicore_bench.py
```
For clean numbers:
* Laptop: **plug in**, set the power mode to *Best performance* (Windows: Settings > System > Power; macOS: turn Low Power Mode off).
* Close browsers, video calls, IDEs, anything heavy. Do not use the machine while it runs.
* **Run it twice** (let a laptop cool for a minute in between). Two files let the analysis report run-to-run spread.
* If memory is tight (< 8 GB) use `python multicore_bench.py --n 2000000`.
* To run only part of it: `--skip size,block,startup` (parts are `invariance, scaling, size, block, startup`).
* To choose worker counts yourself: `--procs-list 1,2,4,6,8,12`.

Results are written to `bench_results/multicore_<hostname>_<timestamp>.json`.

## 4. Look at the results
```
python analyze_multicore.py bench_results/*.json
```
This prints a markdown report, saves `bench_results/multicore_report.md`, and (with matplotlib) two plots.
How to read it:

| column | meaning |
|---|---|
| speed-up | sequential kernel of the **same backend** divided by the pool wall time (vectorisation and parallelism are never mixed) |
| efficiency | speed-up / P. 1.0 is perfect; values near 1/P mean no gain |
| vs seq python | speed-up against the plain-Python kernel (what the old tables used) |
| imbalance | slowest task / mean task (1.0 = perfectly balanced) |
| overlap eff. | sum of task times / (P x wall): how busy the workers really were |

Things worth noticing: where efficiency drops (memory bandwidth, hyper-threads, efficiency cores), whether `numpy/thread` beats
`numpy/process`, the break-even `n` below which a pool is not worth it, and the best block size.

## 5. Send me
The JSON file(s) from `bench_results/` (the file name contains your computer's name; rename it if you prefer).
It also records the CPU model, core counts, RAM, OS and Python/numpy versions, nothing else.
From that I will:
1. replace the one-core estimates in the paper (parallel results table, limitations table) with measured numbers;
2. report vectorisation and parallelism separately (the old "39x" mixed them);
3. set machine-tuned defaults: the sequential-fallback threshold and block-size rule;
4. update the README and the draft email, which currently say "one-core machine".

## Platform notes
* **Windows**: native Python gives the Windows numbers. WSL2 is a different environment (Linux, `fork`); run both if you like and send both files.
* **macOS on Apple Silicon**: CPUs are performance + efficiency cores; scaling beyond the performance cores is expected to flatten.
  That is a result, not a bug.
* **Linux**: for the most stable numbers set the governor to `performance`; `taskset -c 0-3 python multicore_bench.py` limits the
  run to four CPUs (the benchmark honours the affinity mask and container CPU quotas).
* **Hyper-threading**: `usable_cpus` counts logical CPUs; efficiency usually drops sharply past the physical-core count.

## Troubleshooting
* `only X of Y workers answered the warm-up`: the machine was busy or workers start slowly; rerun with other programs closed.
* A `MISMATCH` in the correctness gate is a genuine bug: please send the JSON immediately.
* `non-fatal error(s)` at the end are listed in the JSON under `errors` and do not invalidate the rest.
* `RuntimeError: ... freeze_support` on Windows: you ran the code from a REPL or an imported module; run `python multicore_bench.py`.
