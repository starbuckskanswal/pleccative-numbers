# Parallel prefix sums and interval queries for weighted pleccative addition

Sarthak Kanswal • Research note • 29 December 2026

Read Pleccative_Interval_Queries.pdf for the definitions, proofs, two figures and experiments. The matching LaTeX source is self-contained. The study concerns a fixed left-to-right evaluation on three rays. It does not require a conjecture about polynomial roots.

## Run it locally

Extract the entire archive, then open a terminal in the extracted folder. Python 3.10 or newer is enough for the examples, rational arithmetic, counting and timing summaries. The native tests and new timing runs require a C++17 compiler supporting OpenMP. The driver defaults to g++. On Windows with a GCC toolchain, make sure g++ and the OpenMP runtime are on PATH. The archived measurements used Python 3.12.16 and GCC 14.2.0 on Linux. Windows execution has not been verified.

On Windows PowerShell, run the commands below. On Linux replace py with python3.

~~~powershell
py plec_index.py
py summarize.py
py verify.py --python-only
py verify.py
py run_benchmarks.py --threads 4
~~~

The third command is sufficient if no C++ compiler is installed. The fourth also runs the Python tests, compiles the C++ checks in a temporary folder and checks all printed decisions from the test suites. It can take a minute or more because it regenerates the exact count tables. Run with Python assertions enabled. The timings printed by verify.py are summaries of the archived CSV files.

The last command makes fresh measurements in a new dated folder with a compiler and operating system record. It leaves the archive data intact. To try a different worker count or compiler, add the relevant arguments.

~~~powershell
py run_benchmarks.py --threads 8 --queries 16384 --repetitions 8 --scan-repetitions 10 --out local_eight
py run_benchmarks.py --cxx "C:\msys64\ucrt64\bin\g++.exe" --threads 4
~~~

The second command illustrates a possible compiler path. Use the actual location on your machine. Use a fresh output directory for each run. Close heavy background jobs and keep the power mode consistent when comparing runs.

## Choosing a method

| Task | Code | Behavior |
| --- | --- | --- |
| One word, all running values from zero | turn_scan.hpp, checked_prefixes | Checks the exact prefix criterion. On failure it computes all values by direct replay. The used_scan flag reports which result was returned. |
| A fixed word, linear storage, arbitrary incoming values | plec_index.py, BlockIndex | Greedy partition using the all-interval criterion. One first-loss search per block entered with a nonzero state. For zero starts the first-ray test can skip the entire search. |
| Many arbitrary interval queries on one word | plec_index.py, FoldIndex or fold_index.hpp, Index | Builds the adaptive cell index up to the configured limit. Query answers remain exact after fallback. |
| Nondecreasing totals of maximal runs, zero starts | plec_index.py, RunIndex or run_scan.hpp, RunScan | Reusable constant-operation interval queries. The C++ implementation uses parallel prefix tables. Rejects decreasing totals. |
| Short intervals or little reuse | replay | Direct left fold in the original order. |

A, B and C denote the positive, negative and pleccative rays. The origin is (None, 0) in Python. The following example uses exact fractions.

~~~python
from fractions import Fraction
from plec_index import BlockIndex, FoldIndex, grid_bound

w = [('A', 7), ('B', 4), ('C', 8), ('A', 3), ('B', 5)]
cells, blocks = FoldIndex(w), BlockIndex(w)
assert (cells.cells, grid_bound(w)) == (7, 21)
assert cells.query(0, 5) == blocks.query(0, 5) == ('B', 3)
incoming = ('C', Fraction(3, 2))
assert cells.query(1, 5, incoming) == blocks.query(1, 5, incoming) == ('B', Fraction(5, 2))
assert FoldIndex(w, max_cells=6).mode == 'replay'
~~~

Python queries use the boundaries of w[left:right]. Use integers or fractions.Fraction for nonnegative radii. Zero letters are removed and an original-boundary map is retained. The cell limit defaults to 1,000,000 and measures cells, not memory in bytes. FoldIndex supports fallback=False to raise CellLimit. Avoid an unlimited budget on arbitrary descending inputs. The number of cells can grow exponentially.

Native code uses rays 0, 1 and 2 in the same order. Supply positive integer step lengths with total at most 2^60, and an incoming radius between 0 and 2^60. Remove zero steps and remap boundaries before using native code. Word length must be below 2^28. The configurable cell limit must be below 2^30. These are arithmetic limits. Available memory may impose lower practical limits. The checked caller is Index::query. Low-level replay and combine assume validated arguments.

## Exact counts and validation

- check.py compares both general indices against a separate arithmetic implementation, including partial runs, arbitrary incoming states, exact ties, large integers, the budget fallback and the equality cases of the Fibonacci bound.
- turn_check.py compares the interval test with direct interval evaluation, then checks the greedy number of blocks by dynamic programming.
- count_words.py computes exact totals over all 48^n words with uniform independent rays and lengths in 1 through 16. In counts.csv the prefix counts extend to n = 128. The interval counts and sum of minimum block counts extend to n = 48. Blank fields are uncomputed. Divide the count in a row by its words field for the corresponding probability or mean. Use integer arithmetic when loading these large counts. The script also checks a smaller alphabet of weights by exhaustive enumeration.
- frequency.py and frequency.csv provide a separate pseudorandom experiment of 2,000 words per size. The observed zeros in this file are sample counts. The exact probability calculations in the note use counts.csv.
- benchmark.cpp --check, scan_check.cpp and turn_native.cpp check the C++ implementations. The verification driver builds and runs them.

## Measurements and paper

The two timing tables address different tasks. The source CSV files record the individual trials. The cell index is shared read-only after serial preprocessing. The checked scan parallelizes computation of the successive left-fold values within one word.

- timings.csv records eight trials after warm-up, 16,384 queries and four query workers. The index and replay see the same query list. Total time in the note is the median of build_ms + parallel_ms across trials. The comparison is with the median of parallel_replay_ms. The payload is reserved vector storage after construction, excluding temporary memory and allocator overhead. The checksum is diagnostic. Each actual point is verified before recording a trial.
- scan_timings.csv records ten trials after warm-up at two sizes. serial_ms gives direct prefixes. scan1_ms and scan_p_ms include constructing and using the run tables. turn1_ms and turn_p_ms include the checked chunk calculation. These timings include output allocation and exclude checking the output against the reference.
- summarize.py accepts either timing CSV as an optional argument. The raw measurements came from a hosted AMD EPYC 9V74 environment. They do not describe a personal Ryzen system.

To rebuild the PDF, run these commands in the extracted directory with a LaTeX installation containing the AMS packages, TikZ, mathtools, microtype, booktabs, geometry, fancyhdr and hyperref.

~~~text
pdflatex Pleccative_Interval_Queries.tex
pdflatex Pleccative_Interval_Queries.tex
~~~

The references in the note credit the community arithmetic and HatPerson13's fixed-target bound. The draft makes no claim of publication priority.
