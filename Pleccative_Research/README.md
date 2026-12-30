# Positive, Negative... Pleccative????

Sarthak Kanswal, St. Stephen's College, University of Delhi  
30 December 2026

The self-contained article and its LaTeX source are in `manuscript/`. The bibliography and all figures are embedded in the source. The supplement includes the Python, C11 and C++17 sources, inputs, proofs by finite computation, test logs and timing tables. All commands below run from the directory containing this file.

## The proposed upper bound of 115

Sections 12.18–12.21 and Appendix E.4 present the proposed refinement to 115 for a single binary octic. Theorem 12.1 retains the independent upper bound of 119. The analytical reductions at 115 require independent review. The conjecture B₈ = 87 remains open.

For the new calculation use Python 3.10 or later, NumPy and a C++17 compiler. From this directory run

~~~text
python -B roots/bound115/check.py
python -B roots/bound115/ceiling.py
~~~

Append `--serial` to the first command for a compiler without OpenMP. The first command checks the 87-root construction, repeats the enumeration and verifies 776 integer identities. The second identifies nine power orders for ABCACBACB and 24 for ABCABCABC whose estimates reach 115 in two particular tests. The output is in `roots/bound115/ceiling.txt`. Section 23 and Appendix G.2 explain why further shared coefficient constraints could reduce these estimates and which other cases would have to be revisited. The two lists are partial and do not establish an upper bound of 114.

## Mathematical checks

The mathematical audit in `review/` covers the results through the calculation at 116. The separate checks for 115 appear above. After installing the dependencies in requirements.txt, run the following from this directory with assertions enabled.

    python -B review/run.py

The fresh calculations and the comparison against the original census are separate programs. The expected outputs are in review/results/. The long original checks remain available through verify.py --full and verify_extensions.py. The article uses 163 for the maximum path weight at N = 27. The separate spanning tree maximum there is 165. The unrestricted question B₈ = 87 remains open.

## Main manuscript

Sarthak Kanswal is the sole named author. Section 1.2 identifies the community sources for the arithmetic, the existing geometry and equation results, and the observation that a balanced tree admits level-wise parallelism. The article develops its own extremal bounds, exact algorithms and reproducible tests.

## Start with the integrated results

Open `manuscript/Positive_Negative_Pleccative_Integrated.pdf`. The .tex file in the same directory is the complete article. Its sections are the reference for theorem numbers. The original research notes in the supporting folders use their own numbering and describe the stage at which they were written. Some of those notes mention the manuscript before integration.

- Sections 11.6–11.8 give the arbitrary-order bound, the 16 normalized extremal patterns and the 36 families with a variable final coefficient.
- Sections 12.17–12.21 and Appendix E separate the individual examples, the calculation at 116 and the proposed reduction to 115.
- Sections 15–16 give the signed tests, optimal partition, adaptive index, exact counts and random block density. Section 21 and Appendix F compare single-word and batch performance.
- Appendix G gives reproduction commands. The directories `roots/dominance/`, `roots/fiveterm/`, `roots/support/` and `roots/octics/` retain the associated calculations. The `weighted/` folder includes a shorter stand-alone version of the computation study.

Run the following inside the extracted folder. Python 3.10 or newer is sufficient for the quick checks. With Windows PowerShell, py can replace python.

~~~text
python -B verify_extensions.py --quick
python -B verify_extensions.py
python -B weighted/run_benchmarks.py --threads 4
~~~

The quick check validates integrated table entries, rational bounds and a subset of witnesses. The second command runs the full set of extension tests with g++ and OpenMP, including the five-term recalculation, which can take several minutes. The third creates a separate local timing folder. Archived calculations are in `evidence/integrated/`. Those logs record the component checks. Reproducing all finite checks leaves the analytic arguments subject to mathematical review.

## Reproduce the polynomial results

Theorem 12.1 bounds the maximum number of distinct positive roots of one binary octic on a fixed ray between 87 and 119. Each exponent occurs at most once. Conjecture 12.27 asks whether the maximum equals 87. Theorem 11.3 proves the sharp value 87 under weak dominance for any leaf order. Appendix E.3 compares the 448 certificates at cutoff 116 with the separate calculation at 115.

Sections 12.5–12.13 derive the intermediate estimates through 120 and certify the simultaneous signs at the later zeros of c+a−b. Sections 12.14–12.16 enumerate all 19,896,828 tree and order combinations above the cutoff of 119, handle 204 exceptional cases and prove the last eight cyclic estimates by counting zeros before the first crossing.

The directory `roots/extremal/` contains the proof computations, 87 rational isolators and tables of exponent assignments. The files `screen119.json`, `screen119.txt` and `finish119.csv` document the final stage. The full verification log is `evidence/cut119_check.log`. To repeat the final stage alone from this directory, run `python roots/extremal/verify119.py --cpp`. The C++ checks cover the screen and five distributions. The supplementary group tests and final cyclic cases use Python. The analytic arguments are in the manuscript.

For a short integer certificate run `python roots/extremal/short_proof.py`. For the full 87-root intervals and upper enumeration run `python roots/extremal/check.py --cpp` with a C++17 compiler. Omit the flag to compare against the stored C++ output. The exact endpoint fractions are in `roots/extremal/roots87.csv`. Decimal displays alone can merge distinct roots.

Open `roots/census/Pleccative_Root_Explorer.html` offline for the fixed-coefficient census. That octic has twelve flat roots and a maximum of 21 positive roots per binary tree. Its coefficients differ from the 87-root example. The explorer and its grid counts concern the fixed-coefficient case only.

For fresh timings, install the listed dependencies and use `python roots/census/benchmark.py`. This writes `benchmark.csv` in the current directory. The recorded EPYC data remain in `roots/census/host_benchmark.csv`. Reproduction commands and file formats for both experiments appear in their own directories.

## Start with the interval index

Run the arithmetic checks on the exact Python implementation with a standard Python installation. The recorded environment used Python 3.12.16. Keep assertions enabled.

```console
python folds/intervals.py
python folds/results.py
```

The first command compares rational queries and weighted ranges with direct left folds. The second validates the recorded timing tables and prints the summary. Try this example from Section 14 in an interactive Python session.

```python
from fractions import Fraction
from folds.intervals import FoldIndex
x = FoldIndex([0, 0, 2, 1, 2, 0, 1, 1, 2])
print(x.query(0, 9))                 # (1, 1) is bar 1
print(x.query(0, 6))                 # (0, 0) is zero
print(x.query(6, 9, (0, Fraction(1, 2))))
print(x.suffixes())
```

Each letter is a unit step. Ray 0 means positive, ray 1 means bar and ray 2 means negative. Range endpoints are zero-based with the right endpoint excluded. A returned pair gives the surviving ray and nonnegative radius. Zero always has the pair (0, 0).

## Measure your own machine

Use an OpenMP-enabled C++17 compiler. The interval launcher uses only standard Python modules and the compiler. On Windows with MinGW-w64 GCC on the executable search path, use PowerShell.

```powershell
py run_interval_benchmark.py --check-only
py run_interval_benchmark.py
```

On Linux with GCC use the commands below.

```console
python run_interval_benchmark.py --check-only
python run_interval_benchmark.py
```

Use `--cxx` followed by the path to an OpenMP-enabled g++ or clang++ executable if necessary. The program needs to form a team of four threads for comparison with the supplied measurements. This launcher was exercised on Linux with GCC 14.2.0. The Windows commands are provided for use with a compatible installation and have not been tested on Windows.

The full command first compares all prefix states and both interval indices against direct replay. It then collects three launches of five batches per configuration with one additional warm-up. The records are written to `local_runs/interval_<UTC timestamp>/`. Keep `host.json`, the three batch files and `summary.csv` together. No results are transmitted.

- Compare `batch_ms` for repeated queries on a prebuilt index.
- Compare `build_plus_batch_ms` to charge one construction against a single batch. This column uses a sum within each launch followed by a median across launches.
- For thread scaling, hold the method, family and length constant. The batch contains 8,192 queries in every configuration.
- The `paths` and `doubling` methods are exact interval indices. The canonical tree and Balance compute other evaluation rules. Their benchmark is separate.

For whole-array reductions, install NumPy and use `python run_benchmark.py --quick` to exercise a small workload. Use `python run_benchmark.py` for the process and thread sweeps or `python run_benchmark.py --native` to add three C11 launches. A C compiler is required for the native option. These runs write to a separate timestamped directory. The command `python benchmark_summary.py` summarizes the included EPYC recordings. It does not automatically select a local run.

## Verify the article

Use a fresh extraction. The full verification command regenerates some scientific data and compiles local binaries. The standard-library checks are available separately.

```console
python verify.py
python compare_versions.py
```

For the full scientific reconstruction install the packages in requirements.txt and make both a C11 and a C++17 compiler available. This step includes the 3,312,400-case degree-nine grid.

```console
python -m pip install -r requirements.txt
python verify.py --full
```

The full runner tests the native prefix recurrence in serial mode by default for portability. Set `FOLD_OPENMP=1` in the process environment to exercise its OpenMP implementation as in the supplied full-run transcript. The interval launcher always uses OpenMP. The supplemental Python test runner uses the project's test bodies with standard-library assertion helpers. It checks graph planarity by enumerating rotation systems separately. For normal pytest collection install pytest and networkx and run `python -m pytest -q arithmetic/code`.

## Where the evidence lives

| Paper sections | Files and directories |
|---|---|
| 2–4. Arithmetic, spectra, zero witnesses | `independent.py`, `arithmetic/code/pleccative_spectrum.py`, `arithmetic/code/pleccative_zero_cases.py`, `evidence/independent.json` |
| 5–6. Probability | `arithmetic/research/round7/`, `arithmetic/review/check_catalan_certificate.py`, `evidence/catalan_refit.log` |
| 7–9. Polynomial roots | `polynomials/`, `crossings/audit.py`, `crossings/rebuild.py`, `crossings/data/` |
| 10. Root census and separation | `roots/census/octic.json`, `roots/census/solver.py`, `roots/census/census.py` |
| 11–12. Dominance, 87 roots and the unrestricted bound | `roots/extremal/` |
| 12.18–12.21. Proposed bound of 115, supporting data and verification | `roots/bound115/` |
| 13. Fold transitions | `arithmetic/code/pleccative_transitions.py`, `arithmetic/research/round7/tent_growth.csv` |
| 14. Exact interval queries and parallel prefixes | `folds/intervals.py`, `folds/range_fold.cpp`, `folds/prefix.cpp` |
| 15–16. Weighted folds and signed scans | `weighted/plec_index.py`, `weighted/fold_index.hpp`, `weighted/turn_scan.hpp`, `weighted/counts.csv` |
| 17–20. Representation, compiler, tables, reduction methods | `arithmetic/code/`, `arithmetic/logs/`, `evidence/compiler.log`, `evidence/maps.log` |
| 21. Timing measurements | `weighted/timings.csv`, `weighted/scan_timings.csv`, `evidence/native_summary.csv`, `evidence/scaling_summary.csv`, `folds/times.csv`, `folds/times2.csv`, `folds/times3.csv`, `folds/summary.csv` |
| 22. Root computation and numerical resolution | `roots/census/host_benchmark.csv`, `roots/census/grid_counts.csv`, `roots/extremal/roots87.csv` |
| Appendices | `evidence/verification.log`, `evidence/version_comparison.json`, `arithmetic/review/`, `replay_tests.py` |

## Compile the manuscript

Use an ordinary TeX Live installation with pdfLaTeX, the AMS packages, TikZ, listings, microtype, hyperref and cleveref. In the manuscript directory run `pdflatex -halt-on-error Positive_Negative_Pleccative_Integrated.tex` three times for the cross-references and contents page. No shell escape or external figure files are required.

## Sources and scope

The Arms definitions are community work. The paper credits Maxwell, exyte3d, HatPerson13 and the cited literature. The three modules in `arithmetic/history/original_code/` preserve Sarthak Kanswal's arithmetic, compiler and dictionary source files. The directory `arithmetic/code/` supplies the checked interfaces used for experiments. The notes in `notes/` are mathematical reconstructions from identified community documents. They are not copies of the unavailable Word files. The benchmark results describe an AMD EPYC 9V74 guest. No Ryzen data were imputed. The computational tests and proofs have not received independent peer review.
