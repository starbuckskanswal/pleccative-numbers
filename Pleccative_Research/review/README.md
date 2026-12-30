# Mathematical audit

The six-page report in this directory follows the theorem and table numbers of the integrated article dated 30 December 2026. Its LaTeX source compiles with pdfLaTeX. The checks require the Python packages in the project requirements file. Run the following from the extracted project root with assertions enabled.

    python -m pip install -r requirements.txt
    python -B review/run.py

A fresh run prints its findings to the terminal. It leaves the archived results unchanged. The full project suites described in Appendix G also require C11 and C++17 compilers. Use a disposable extraction for those suites because they regenerate data files.

## What each program checks

| Program | Evidence |
| --- | --- |
| tables.py | Checks the typeset path and spanning-tree rows, four enumeration tables, fold maxima, the binary histogram and root-census times against archived data. |
| flat.py | Substitutes the thirteen probes as fractions and independently interleaves old and transformed crossing events for the exclusion of thirteen. |
| words.py | Evaluates multisets by choosing pairs, enumerates ordered unit words by interval splits and computes cell cuts by whole-tripod inverse images. |
| small.py | Replays every interval physically and optimizes over all cuts by dynamic programming, then compares totals with the range calculation. |
| counts.py | Recomputes weighted probabilities and block totals with row and diagonal interval additions, then checks every populated count in weighted/counts.csv. |
| probability.py | Verifies the stored stationary certificate using rational arithmetic and polynomial products. Derives outer-root moments in a homogeneous monomial basis. |
| screen.py | Rebuilds orientation masks, all raw nine-leaf path counts at four cutoffs and the two final derivative cases. It does not implement the intervening allocation of roots among groups. |
| endpoints.py | Enumerates ordered sequences of rays for the 279,936 normalized choices. Checks dominance and evaluates the supplied dyadic brackets directly. |
| census.py | Reconstructs the fixed octic sets of zeros using subset signs only. Run this file alone to use the fresh method without loading the archived solver. |
| compare.py | Calls the fresh census and then the archived solver to compare complete sets and their multiplicities. |
| folds.py | Splits the actual fold into polynomial pieces and tests derivative signs, root counts and the symmetric example's binary64 rounding intervals. |

## Recorded runs

- results/verification.txt records the final review/run.py output.
- results/base.txt records the original full verification followed by compare_versions.py. The native library path was shortened to a project-relative path.
- results/extensions.txt records the original extension verification.
- results/updated_tables.txt records a quick repeat on the revised article.

The two original suites ran on separate copies of the source archive. The fresh programs and the table regression ran on the revised article. The original mathematical code, data and archived timing files are unchanged. The main table correction is the maximum path weight of 163 for 27 retained words. The spanning-tree maximum is 165. The full five-program C++ run includes screen119.cpp.

The earlier notes in the subject folders are supporting material. Use the integrated article for the current notation and stated conclusions. The calculation targeting 116 remains separate from the proof of 119.
