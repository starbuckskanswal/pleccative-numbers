#!/usr/bin/env python3
"""
analyze_multicore.py -- turn one or more multicore_bench.py JSON files into a markdown report (and PNG plots if
matplotlib is installed).

    python analyze_multicore.py bench_results/multicore_*.json
    python analyze_multicore.py run1.json run2.json          # also reports run-to-run spread

Writes  multicore_report.md  (and multicore_*.png)  next to the first input file.
"""
from __future__ import annotations

import json
import os
import sys


def md_table(headers, rows) -> str:
    out = ["| " + " | ".join(headers) + " |", "|" + "|".join("---" for _ in headers) + "|"]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(out)


def f(x, nd=2):
    return "-" if x is None else f"{x:.{nd}f}"


def combos(rows):
    seen = []
    for r in rows:
        k = (r["strategy"], r["backend"], r["executor"])
        if k not in seen:
            seen.append(k)
    return seen


def section_machine(d) -> str:
    m = d["meta"]
    keys = ["cpu_model", "physical_cores", "os_cpu_count", "usable_cpus", "cpu_freq_mhz", "ram_gb", "platform", "python",
            "numpy", "default_start_method", "timestamp"]
    return "## Machine\n\n" + md_table(["property", "value"], [(k, m.get(k)) for k in keys]) + \
        f"\n\nconfig: `{json.dumps(d['config'])}`; total benchmark time {d.get('elapsed_s', 0):.0f} s"


def section_gate(d) -> str:
    rows = d.get("invariance", [])
    if not rows:
        return ""
    bad = [r for r in rows if not r["identical_to_reference"]]
    head = "## Correctness gate\n\n"
    if not bad:
        return head + f"All {len(rows)} (backend, executor, P) configurations reproduced the single-process reference **bit for bit**, " \
                      "including 5 repeated runs each (determinism under genuinely concurrent scheduling)."
    return head + f"**{len(bad)} of {len(rows)} configurations did NOT match the reference** -- this is a bug, not a timing issue:\n\n" + \
        md_table(["backend", "executor", "P"], [(r["backend"], r["executor"], r["P"]) for r in bad])


def section_scaling(d) -> str:
    ss = d.get("strong_scaling")
    if not ss:
        return ""
    rows, seq = ss["rows"], ss["sequential"]
    n = rows[0]["n"] if rows else "?"
    cores = d["meta"]["usable_cpus"]
    out = [f"## Strong scaling (n = {n:,}, wall-clock, median of {d['config']['reps']} reps)\n",
           "Speed-up is against the **sequential kernel of the same backend**, so vectorisation and parallelism are reported separately.\n",
           "Sequential baselines (ms): " + ", ".join(f"{k} = {v['median_ms']:.1f}" for k, v in seq.items()) + "\n"]
    for strat, backend, executor in combos(rows):
        sel = sorted((r for r in rows if (r["strategy"], r["backend"], r["executor"]) == (strat, backend, executor)), key=lambda r: r["P"])
        out.append(f"### {strat} -- {backend} backend, {executor} executor\n")
        out.append(md_table(["P", "wall ms", "IQR ms", "speed-up", "efficiency", "vs seq python", "imbalance", "overlap eff."],
                            [(r["P"] if r["P"] != cores else f"**{r['P']}** (cores)", f(r["median_ms"], 1),
                              f"{r['q1_ms']:.1f}-{r['q3_ms']:.1f}", f(r["speedup_vs_seq_same_backend"]), f(r["efficiency"]),
                              f(r["speedup_vs_seq_python"]), f(r["imbalance_median"]), f(r["overlap_eff_median"])) for r in sel]))
        out.append("")
    # headline: vectorisation vs parallelism, at the core count
    heads = []
    for strat in ("balance", "canon_tree"):
        sp, sn = seq.get(f"{strat}/python"), seq.get(f"{strat}/numpy")
        at = [r for r in rows if r["strategy"] == strat and r["P"] == cores and r["executor"] == "process"]
        best_np = next((r for r in at if r["backend"] == "numpy"), None)
        best_py = next((r for r in at if r["backend"] == "python"), None)
        if sp and sn:
            line = f"- **{strat}**: vectorisation alone (sequential numpy vs python) = {sp['median_ms'] / sn['median_ms']:.1f}x"
            if best_py:
                line += f"; parallelism alone with python workers on {cores} cores = {best_py['speedup_vs_seq_same_backend']:.2f}x"
            if best_np:
                line += (f"; parallelism alone with numpy workers = {best_np['speedup_vs_seq_same_backend']:.2f}x; "
                         f"both combined = {sp['median_ms'] / best_np['median_ms']:.1f}x")
            heads.append(line)
    if heads:
        out.append("### Headline: separate the two effects\n\n" + "\n".join(heads))
    return "\n".join(out)


def break_even(rows, strat, backend):
    sel = sorted((r for r in rows if r["strategy"] == strat and r["backend"] == backend), key=lambda r: r["n"])
    for i, r in enumerate(sel):
        if all(x["speedup_vs_seq_same_backend"] > 1.05 for x in sel[i:]):
            return r["n"]
    return None


def section_size(d) -> str:
    rows = d.get("size_sweep")
    if not rows:
        return ""
    P = rows[0]["P"]
    out = [f"## Size sweep at P = {P} (where does the pool start to pay off?)\n"]
    be = []
    for strat, backend, _ in combos(rows):
        sel = sorted((r for r in rows if r["strategy"] == strat and r["backend"] == backend), key=lambda r: r["n"])
        out.append(f"### {strat} -- {backend}\n")
        out.append(md_table(["n", "sequential ms", "parallel ms", "speed-up"],
                            [(f"{r['n']:,}", f(r["seq_same_backend_ms"], 2), f(r["median_ms"], 2), f(r["speedup_vs_seq_same_backend"])) for r in sel]))
        out.append("")
        be.append((strat, backend, break_even(rows, strat, backend)))
    out.append("### Break-even (smallest n from which the pool is >5% faster for every larger n tested)\n")
    out.append(md_table(["strategy", "backend", "break-even n"], [(s, b, f"{n:,}" if n else "not reached in the tested range") for s, b, n in be]))
    out.append("\nUse these as the sequential-fallback thresholds (`PARALLEL_THRESHOLD`) for this machine.")
    return "\n".join(out)


def section_block(d) -> str:
    rows = d.get("block_sweep")
    if not rows:
        return ""
    out = ["## Block-size sweep (canonical tree)\n"]
    for backend in sorted({r["backend"] for r in rows}):
        sel = sorted((r for r in rows if r["backend"] == backend), key=lambda r: r["block"])
        best = min(sel, key=lambda r: r["median_ms"])
        out.append(f"### {backend} backend (best block = {best['block']:,}: {best['median_ms']:.1f} ms)\n")
        out.append(md_table(["block", "wall ms", "IQR ms", "imbalance"],
                            [(f"{r['block']:,}", f(r["median_ms"], 1), f"{r['q1_ms']:.1f}-{r['q3_ms']:.1f}", f(r["imbalance_median"])) for r in sel]))
        out.append("")
    return "\n".join(out)


def section_startup(d) -> str:
    rows = d.get("startup")
    if not rows:
        return ""
    return "## Pool start-up (creation + warm-up)\n\n" + md_table(
        ["start method", "shared memory", "median ms", "min ms"],
        [(r["start_method"], r["shared_memory"], f(r["median_ms"], 1), f(r["min_ms"], 1)) for r in rows])


def section_spread(datas) -> str:
    if len(datas) < 2:
        return ""
    by = {}
    for i, d in enumerate(datas):
        for r in d.get("strong_scaling", {}).get("rows", []):
            by.setdefault((r["strategy"], r["backend"], r["executor"], r["P"]), []).append(r["median_ms"])
    worst = sorted(((max(v) / min(v) - 1, k) for k, v in by.items() if len(v) > 1), reverse=True)[:8]
    if not worst:
        return ""
    return "## Run-to-run spread (same configuration across the input files)\n\n" + md_table(
        ["configuration", "spread (max/min - 1)"], [(f"{k[0]}/{k[1]}/{k[2]}/P={k[3]}", f"{100 * s:.1f}%") for s, k in worst]) + \
        "\n\nSpreads above ~10% mean the machine was busy or throttling; rerun with other programs closed."


def plots(d, base) -> list[str]:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return []
    made = []
    ss = d.get("strong_scaling")
    if ss and ss["rows"]:
        fig, axes = plt.subplots(1, 2, figsize=(12, 4.5))
        for ax, strat in zip(axes, ("balance", "canon_tree")):
            for s, b, e in [c for c in combos(ss["rows"]) if c[0] == strat]:
                sel = sorted((r for r in ss["rows"] if (r["strategy"], r["backend"], r["executor"]) == (s, b, e)), key=lambda r: r["P"])
                ax.plot([r["P"] for r in sel], [r["speedup_vs_seq_same_backend"] for r in sel], marker="o", label=f"{b}/{e}")
            ps = sorted({r["P"] for r in ss["rows"]})
            ax.plot(ps, ps, "k--", lw=.8, label="ideal")
            ax.set_xscale("log", base=2); ax.set_yscale("log", base=2)
            ax.set_xlabel("workers P"); ax.set_ylabel("speed-up vs sequential kernel (same backend)")
            ax.set_title(f"{strat}: strong scaling, n={ss['rows'][0]['n']:,}"); ax.legend(); ax.grid(alpha=.3)
        fig.tight_layout(); p = base + "_scaling.png"; fig.savefig(p, dpi=130); made.append(p)
    sz = d.get("size_sweep")
    if sz:
        fig, ax = plt.subplots(figsize=(6.5, 4.5))
        for s, b, _ in combos(sz):
            sel = sorted((r for r in sz if r["strategy"] == s and r["backend"] == b), key=lambda r: r["n"])
            ax.plot([r["n"] for r in sel], [r["speedup_vs_seq_same_backend"] for r in sel], marker="o", label=f"{s}/{b}")
        ax.axhline(1, color="k", lw=.8); ax.set_xscale("log"); ax.set_xlabel("n"); ax.set_ylabel("speed-up (pool vs sequential)")
        ax.set_title(f"break-even, P={sz[0]['P']}"); ax.legend(); ax.grid(alpha=.3)
        fig.tight_layout(); p = base + "_sizes.png"; fig.savefig(p, dpi=130); made.append(p)
    return made


def main() -> None:
    paths = [p for p in sys.argv[1:] if p.endswith(".json")]
    if not paths:
        sys.exit(__doc__)
    datas = [json.load(open(p)) for p in paths]
    base = os.path.splitext(paths[0])[0]
    parts = ["# Pleccative multicore benchmark report\n"]
    for i, d in enumerate(datas):
        if len(datas) > 1:
            parts.append(f"# Run {i + 1}: {os.path.basename(paths[i])}\n")
        parts += [section_machine(d), section_gate(d), section_scaling(d), section_size(d), section_block(d), section_startup(d)]
        if d.get("errors"):
            parts.append("## Non-fatal errors\n\n" + "\n".join(f"- {e}" for e in d["errors"]))
    parts.append(section_spread(datas))
    report = "\n\n".join(p for p in parts if p)
    out = os.path.join(os.path.dirname(paths[0]) or ".", "multicore_report.md")
    with open(out, "w") as fh:
        fh.write(report + "\n")
    imgs = plots(datas[0], base)
    print(report)
    print(f"\n[report written to {out}" + (f"; plots: {', '.join(imgs)}" if imgs else "; install matplotlib for plots") + "]")


if __name__ == "__main__":
    main()
