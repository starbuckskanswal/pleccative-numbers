"""Verify two examples of remaining work at cutoff 114 in the discussion.
Run check.py first to recompute all entries and compare them with cyclic.csv.
The output is a partial diagnostic, not a new upper bound.
"""
import csv
from pathlib import Path
import screen

def main():
    if not __debug__: raise RuntimeError("Enable assertions.")
    score, _ = screen.solve("ABCACBACB")
    fixed = ["".join(map(str,p)) for p in screen.R[score == 115]]
    with Path(__file__).with_name("cyclic.csv").open(newline="") as f:
        rows = list(csv.DictReader(f))
    cyclic = [r["powers_abcdefghi"] for r in rows
              if r["maximum_on_retained_sets"] == "115"]
    assert len(rows) == 811
    assert len(fixed) == 9 and len(cyclic) == 24
    assert "478563210" in cyclic
    for label, cases in [("ABCACBACB at the initial screen",fixed),
                         ("ABCABCABC in the joint calculation",cyclic)]:
        print(label, len(cases))
        print(" ".join(cases))
    print("These samples do not exhaust the cases for a threshold of 114.")
if __name__ == "__main__":main()
