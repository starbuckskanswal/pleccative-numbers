# Positive, Negative... Pleccative????

**Sarthak Kanswal**  
St. Stephen’s College, University of Delhi  
30 December 2026

[Read the paper (PDF, 119 pages)](Positive_Negative_Pleccative_Checked.pdf) · [LaTeX source](Positive_Negative_Pleccative_Checked.tex) · [Complete project](Pleccative_Checked_Project.zip) · [Verification report](Pleccative_119_Page_Audit.pdf)

In the Arms model of pleccative numbers, addition can depend on where the parentheses go. What values can a change of brackets produce? How many positive roots can a polynomial have on a single ray? When can a parallel calculation reproduce the specified left fold exactly?

The paper studies these questions using the geometry of the three rays, polynomial sign changes, exact root isolation and parallel evaluation. Section 1.2 credits the community that developed the arithmetic and describes the contributions of this work.

## Degree-eight polynomials

| Scope | Result |
| --- | --- |
| Flat evaluation | At most 12 distinct positive roots, attained |
| Binary evaluation with the coefficient list in Section 10 | At most 21 for one tree, attained |
| Binary evaluation under weak dominance | At most 87, attained |
| Binary evaluation with arbitrary coefficients and leaf order | Theorem 12.1 gives $87 \le B_8 \le 119$ |

The additional upper bound of 115 in Sections 12.18–12.21 is proposed. Its finite checks pass, and the analytical reductions remain subject to review. The conjecture $B_8=87$ is open.

## Reproduce the results

Download and extract `Pleccative_Checked_Project.zip`. From the directory containing the extracted `Pleccative_Research` folder, run the following with Python 3.12 and assertions enabled.

~~~sh
cd Pleccative_Research
python -B verification_audit/run_checks.py
~~~

The checks use the Python standard library. They cover rational root brackets, numerical tables, weighted interval queries and deterministic reconstructions of benchmark inputs. See `verification_audit/README.md` inside the project for the requirements of the longer calculations.

## What the archive contains

- `manuscript/` contains the paper and its LaTeX source.
- `roots/` contains the fixed-octic census, extremal examples and upper-bound certificates.
- `arithmetic/`, `folds/` and `weighted/` contain implementations and recorded experiments.
- `verification_audit/` contains the checks, logs and report.
