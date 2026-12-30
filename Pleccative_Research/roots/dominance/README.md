# A Fibonacci bound for binary pleccative polynomials in arbitrary term order

Sarthak Kanswal · 29 December 2026 · Research note for review

## Quick start

Extract the archive. Open a terminal in the extracted directory and run the following commands with Python 3.10 or newer. Windows users can substitute `py` for `python`. The scripts use only the standard library and read data from their own directory.

```text
python -B count.py S 8 C 1
python -B count.py S 8 C peak1
python -B count.py S 8 C 2
```

The answers are 87, 86 and 85 distinct positive roots, respectively. The table lookup is specific to Section 7 of the research note. The first argument selects the prefix weights S, T or U. The second gives the power of the new last term, from 5 through 8. The third sets the final ray A, B or C. The last argument sets its positive coefficient, as an integer, decimal, scientific notation or fraction such as `1/100`. Avoid rounding the coefficient before entering it.

For `peak1`, `peak2` and so on, the number gives the exact height rank in that prefix's entire increasing list of positive maxima. Peaks on the same ray as the added term do not change the count. A rational input inside a recorded height interval triggers a common-factor check and further rational refinement as needed.

## Reproduce the evidence

```text
python -B verify.py
```

Run with assertions enabled. The full test recalculates the tree scores, verifies the 1,392 rational brackets by direct evaluation, rebuilds the critical values, checks Table 1 in the source and tests the count formula at the recorded peaks. It does not modify the evidence or require TeX. The verification is computational support for the mathematical argument. It does not mechanically prove the hand lemmas.

For a fast lower-bound check alone run `python -B witnesses.py`. Each bracket uses the two listed integers multiplied by two raised to the binary shift. Nonzero endpoint rays must differ. A row in weights.csv gives b in ascending exponent order. Each magnitude is two raised to minus b, multiplied by the corresponding power of the radius.

| File | Contents |
|---|---|
| tree_counts.py | Recurrence over subsets, normalized label enumeration and a per-gap check of the maximizers. |
| tree_scores.csv | Histogram of combinatorial upper estimates. A score alone need not be attained. |
| equality_cases.csv | The 16 maximizing assignments, with the innermost pair called A and B in exponent order. |
| weights.csv and root_brackets.csv | Dyadic weights and rational transition intervals for all 16 expressions. |
| witnesses.py | Checks the intervals directly. The optional --build mode recreates both witness files by bisection and should be used on a copy. |
| last_coefficient.py | Sturm sequences, dyadic isolation and the exact monotonicity calculation. |
| levels.csv | Signs of the height derivative and the actual rays along the positive axis. |
| critical_values.csv | Outward rounded bounds on every peak height and dyadic isolating intervals for their radii. Import large integers and decimal bounds as text in a spreadsheet. |
| count.py | Root counts for the 36 parameter families using the supplied table. |

## LaTeX source

Compile `Pleccative_Fibonacci_Bound.tex` twice with pdfLaTeX in a standard TeX Live installation to resolve references. All equations, figures and references are embedded. The existing long manuscript is separate. This note leaves the unrestricted degree-eight maximum open.
