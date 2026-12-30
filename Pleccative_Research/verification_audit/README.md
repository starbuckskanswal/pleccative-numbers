# Verification guide for the 119-page edition

The paper is **Positive, Negative... Pleccative????** by Sarthak Kanswal, dated 30 December 2026. The PDF and its self-contained LaTeX source are in `manuscript/`. The filenames there are fixed because several of the original checks read the source by name. The separately distributed Checked files have the same content. The four-page audit and its LaTeX source are in this directory. The original mathematical audit under `review/` concerns the results through the test at 116.

## Reproduce the additional checks

Open a terminal in the extracted `Pleccative_Research` directory. The runs used Python 3.12.16 with assertions enabled. The first command reads the shipped inputs, checks file integrity and runs the computational checks using the standard library. It takes several seconds. The second adds PDF structure checks and needs PyMuPDF, tested with 1.26.6. The default run uses the saved numerical output of the earlier hash-table execution when checking Tables 41 and 42.

~~~sh
python -B verification_audit/run_checks.py
python -B verification_audit/run_checks.py --pdf
~~~

On Windows the Python launcher `py` can replace `python`. The optional argument `--compare-original path/to/original.pdf` compares the checked manuscript against the saved paper before corrections. The original is deliberately kept separate. Running the comparison against the corrected copy itself will fail.

For a clean article build use pdfLaTeX three times on the source in `manuscript/`. This document uses the standard article class, TikZ, listings, microtype and cross-reference packages. Compile in a separate folder to preserve the shipped copy. Different TeX versions can change line breaks. PDF file identifiers and dates can also vary in otherwise identical builds.

## Repeat the original project checks

Use a separate fresh extraction for programs that regenerate results. Install the packages in the top-level requirements file and use C11 and C++17 compilers. The full project checks used GCC 14.2.0, NumPy 2.3.5 and SymPy 1.14.0. The extension tests use OpenMP. Keep assertions enabled. The top-level README and Appendix G describe the individual stages and timing options.

~~~sh
python -B verify.py --full
python -B compare_versions.py
python -B verify_extensions.py
python -B review/run.py
python -B roots/extremal/verify119.py --cpp
python -B roots/bound115/check.py
python -B roots/bound115/check.py --serial
python -B roots/bound115/ceiling.py
~~~

The default 115 check recomputes values and compares them with the files. It leaves the files intact. The optional optimization search is unnecessary for verification. None of these checks is a proof assistant formalization.

## Audit evidence

| File in this directory | What it checks |
| --- | --- |
| check_reductions.py | Recreates the two input families across 100 seeds, the slice and distance data, and the million-input workload. Compares the result and time fields separately for both drivers in Table 53. |
| check_roots.py | Reads all 16 patterns from the printed LaTeX, checks 1,392 rational brackets, the 345 critical heights, Table 30 variations and exceptional derivatives, the 811-order partition and coverage of all 356 required active subsets. |
| check_edges.py | Tests rational endpoints of two octics, simultaneous signs, 75,232 interval queries and exact minimum partitions. |
| check_tables.py | Compares the cyclic calculations, renewal sums, the worked order, performance tables and Figure 15 against the archived data. |
| check_census.py | Checks Tables 1–4, 7, 8, 10, 12, 41 and 42 and repeats the full grid calculation using exact integer evaluations adjacent to certified roots. |
| check_figures.py | Checks the final grid and gap figures, earlier cyclic deductions, final estimates at 119, startup figures and separate seven-call measurements. |
| inspect_paper.py | Checks manuscript metadata, bibliography keys, references, page labels, tables, figures and link destinations. Optionally compares two same-edition builds. |
| compare_release.py | Compares the original and checked PDFs and accounts for the three changed pages. |
| changes.diff | Exact changes to the integrated LaTeX source, the 115 data guide and the documentation string in the list generator. |
| files.sha256 | Integrity digests of the distributed files except the manifest itself. |

## Execution logs

- `rerun.txt`, `ext.txt`, `review.txt` and `screen119.txt` record the completed full checks from fresh copies of the original project. The full run includes the fixed-list census, arithmetic tests, native builds, the crossing search and the final comparison of the original and checked interfaces. The syntax error printed by the strict parser is an intentional rejection test.
- `parallel115.txt`, `serial115.txt` and `ceiling.txt` record the two identical 115 runs and the two partial lists for further work. `guide.txt` includes the Appendix G worked cases, the interval launcher in check-only mode and the shorter verification paths.
- `negative_test.txt` records the intentional rejection of the original Table 53. The numerical evidence, verifier logic and theorem statements are unchanged. `checked_source.txt` records the quick extension check and the complete secondary audit on the corrected source. `checked_115.txt` repeats the 115 checks and list calculation after the documentation edits.
- `extra_checks.txt` and `extra_figures.txt` record the new direct tests. `structure.txt` and `archive_layout.txt` compare the original saved PDF with a fresh build and the originally bundled PDF. `comparison.txt` isolates changes in the corrected edition. `clean_rebuild.txt` compares a second clean corrected build with the released article.
- Machine-local working paths in two transcripts were shortened for portability. File digests identify the exact PDF and source versions compared. Timings in the paper come from the original measurement records. Wall times of the verification commands do not replace those measurements.

The general bound in Theorem 12.1 and the conjecture in 12.27 are unchanged. Sections 12.18–12.21 present the proposed refinement. The finite tests do not resolve the analytical status of that proposal or certify a new bound below 115.
