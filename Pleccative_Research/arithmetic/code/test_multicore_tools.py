"""Tests for the multicore benchmark tooling (so that a broken script is not discovered on the user's machine)."""
import json
import subprocess
import sys

import pytest

import analyze_multicore as am
import multicore_bench as mb


def test_auto_block_is_a_power_of_two_and_clamped():
    for n in (1, 1000, 10**5, 10**6, 4 * 10**6, 10**8):
        for P in (1, 2, 8, 64):
            b = mb.auto_block(n, P)
            assert b & (b - 1) == 0 and 1024 <= b <= 1 << 20
    assert mb.auto_block(4_000_000, 4) == 65536 and mb.auto_block(100, 4) == 1024


def test_procs_list_covers_cores_and_oversubscription():
    assert mb.procs_list(8, False) == [1, 2, 4, 8, 16]
    assert mb.procs_list(6, False) == [1, 2, 4, 6, 12]
    assert mb.procs_list(1, False) == [1, 2]
    assert mb.procs_list(16, True) == [1, 2, 16]
    assert max(mb.procs_list(64, False)) <= 64


def test_stats_and_data_helpers():
    s = mb.stats_ms([0.001, 0.002, 0.003, 0.004, 0.100])
    assert s["median_ms"] == 3.0 and s["min_ms"] == 1.0 and s["max_ms"] == 100.0 and s["reps"] == 5
    d = mb.fast_data(5000, seed=3)
    assert len(d) == 5000 and d.itemsize == 4
    assert d == mb.fast_data(5000, seed=3) and d != mb.fast_data(5000, seed=4)


def test_break_even_requires_a_sustained_win():
    rows = [{"strategy": "s", "backend": "b", "n": n, "speedup_vs_seq_same_backend": sp}
            for n, sp in ((10, .5), (100, 1.2), (1000, .9), (10000, 1.5), (100000, 2.0))]
    assert am.break_even(rows, "s", "b") == 10000                    # 100 wins once but loses again at 1000
    assert am.break_even(rows[:3], "s", "b") is None


def test_quick_benchmark_end_to_end_and_report(tmp_path):
    out = tmp_path / "res"
    r = subprocess.run([sys.executable, "multicore_bench.py", "--quick", "--skip", "scaling,size,block,startup",
                        "--out", str(out)], capture_output=True, text=True, timeout=180)
    assert r.returncode == 0, r.stderr
    files = list(out.glob("multicore_*.json"))
    assert len(files) == 1
    data = json.loads(files[0].read_text())
    assert data["meta"]["usable_cpus"] >= 1 and "python" in data["meta"] and data["errors"] == []
    assert data["invariance"] and all(row["identical_to_reference"] for row in data["invariance"])
    rep = subprocess.run([sys.executable, "analyze_multicore.py", str(files[0])], capture_output=True, text=True, timeout=60)
    assert rep.returncode == 0, rep.stderr
    assert "Correctness gate" in rep.stdout and "bit for bit" in rep.stdout
    assert (out / "multicore_report.md").exists()
