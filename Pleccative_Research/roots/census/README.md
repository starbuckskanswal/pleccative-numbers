# Pleccative root census

The experiment fixes the nine monomials in the degree-eight example in Sarthak Kanswal's project *Positive, Negative—Pleccative? Bracketing, Polynomial Roots, and Computation*. The model is the community Arms arithmetic. The interactive experiment is inspired by [Zasharan2’s PER visualizer](https://zasharan2.github.io/pleccative-function-visualizer/). It runs locally, uses its own arithmetic and does not change that website.

## Start with the graph

Open Pleccative_Root_Explorer.html in a browser with JavaScript enabled. No installation is needed. Select **Left fold** and **Zoom to closest pair**. The two roots are roughly 0.000000423356 apart. Compare **Right fold**, **One root** and **Flat Balance**. Changing the grid alters the ray-change counter while the exact root count remains fixed. The displayed rays use the positive, pleccative and negative labels in that order. Click a row to see rational bounds. Use **Save CSV** to export the selected root set.

The explorer covers all 1,430 fixed-order trees and flat Balance for this one octic. It summarizes the unrestricted calculation. Charts approximate the functions. The certified root markers and counter come from exact rational comparisons. Each curve is drawn with a compressed vertical axis, using log(1 + y / s) with s equal to the smaller of 1 and one tenth of the largest plotted magnitude. Zoom does not alter the sampling domain [0, 6].

## Run the computation locally

Use Python 3.10 or later. These commands work from the extracted folder. On Windows, substitute py for python if needed. A compiler is required only by the independent audit. Keep Python assertions enabled.

    python -m pip install -r requirements.txt
    python -m unittest -v
    python census.py --jobs 4 --out replica.json
    python audit.py replica.json
    python build_view.py

The independent audit expects a C++17 compiler named g++ on PATH. Set CXX to the path of a compatible compiler if its name differs. The audit checks the specified octic. With no argument it audits octic.json. The builder reads octic.json and template.html and regenerates the offline explorer. The full paper and its LaTeX source are in the manuscript directory at the top of the research package.

### Benchmark on your own processor

Run this command in the extracted directory after installing the Python dependency.

    python benchmark.py

The benchmark launches a fresh interpreter three times per worker count in a fixed interleaved order. It checks the entire JSON against octic.json, ignoring platform line endings. It prints medians and speedup and writes benchmark.csv in the current directory, replacing that file if present. The study measurements are kept separately in host_benchmark.csv. Close background workloads and keep the power setting fixed. The times include process startup and writing output. The C++ audit is separate. The recorded Linux timings were measured on the test host. Personal Ryzen results will depend on the machine.

### Try your own coefficients

    python census.py --weights 1,2,1 --rays 020 --input 0 --jobs 1 --out square.json

The two lists run from constant to leading coefficient. Use 2 through 9 positive integer weights, one per power, and one digit per coefficient ray. Ray codes 0, 1 and 2 mean positive, pleccative and negative. Input uses the same codes. This quadratic has a double cancellation at t = 1 on the positive ray. A pure ray-change counter can miss it entirely. Keep custom results in a separate output file. The flat comparison, audit and viewer target the supplied octic. Custom runs compute binary counts.

## Files and indexing

- solver.py implements the arithmetic, signed candidates, rational error test, tree ranks and subset calculation.
- census.py orchestrates the workers. If no output name is specified it writes octic.json. The largest leaf label always belongs to the first child when assigning unrestricted ranks.
- octic.json contains all 358 isolators, incidences, ordered trees, ordered root sets, histogram, two unrestricted witnesses and 15 flat tie records. L and H are exact rational bounds. The decimal x is a plotting approximation. The field forms contains zero-based signed polynomial indices and multiplicities. Enumerate the first eight signs lexicographically with minus before plus, and append a positive leading sign. Each tree_hits row lists zero-based indices into candidates. Tree numbers in the viewer add one. All aggregate counts use distinct positive radii.
- audit.py verifies the rational boxes, applies a separately rounded and certified integer representation, checks 768 gcds, and compiles replay.cpp in a temporary folder. replay.cpp uses the smallest labelled leaf to orient each split and evaluates every tree explicitly. A Python check uses coordinate triples on the ordered trees.
- test_solver.py covers the visualizer quadratic, a rejected candidate, repeated and shared roots, small exhaustive trees and input-ray symmetry.
- benchmark.py and host_benchmark.csv provide the timing protocol and raw data. host_environment.txt identifies the run environment. grid_counts.csv records exact adjacent-label counts. audit_log.txt records the independent audit outcome.

The unrestricted census identifies trees up to swapping children. Distinct labelled trees with equal root sets remain separate. The maximum of 21 is specific to these coefficients. No general degree-eight maximum or claim of priority follows from this experiment.
