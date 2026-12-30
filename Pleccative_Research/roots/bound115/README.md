# Positive, Negative... Pleccative????

## A proposed bound of 115 for binary pleccative octics

The main article by Sarthak Kanswal gives this argument in Sections 12.18–12.21. See Appendix E.4 for the verification and Appendix G.2 for a worked example. The PDF and source in this folder give the argument separately with their own numbering. The conjectured maximum of 87 remains open. The programs verify finite consequences of the reductions. A completed run does not replace review of the analytic arguments.

## Run the checks

Extract this archive, open a terminal in the folder containing check.py, and use Python 3.10 or newer, NumPy, and a C++17 compiler. The default compiler is g++ with OpenMP. The environment variable CXX can name another compiler. The variable OMP_NUM_THREADS controls the thread count. The default is four.

~~~sh
python -m pip install numpy
python check.py
~~~

For a compiler without OpenMP, use the following command.

~~~sh
python check.py --serial
~~~

Use the ordinary interpreter with assertions enabled. The verifier compiles its C++ program in a temporary directory. It reads the tables and stored integer multipliers, and needs no external service. No benchmark times enter the proof.

The final line of a passing run reads “All finite checks for the proposed upper bound 115 passed.” The recorded output is in verification.txt. The printed Python and NumPy versions may differ.

## What each test covers

- verify_fold.py checks the standalone lower example with integer interval arithmetic and compares the isolating cells to roots.csv. For just this calculation run python verify_fold.py. This needs only the standard library.
- trees.cpp enumerates the tree shapes and labels and applies the ordinary and grouped variation bounds outside seven exceptional folds.
- outside.py independently reconstructs every remaining score of 116 in that enumeration. It checks the necessary inequalities at the composed nodes or uses a mixed pair to separate two words.
- screen.py computes all seven fold tables. In a deletion string the digits 0 through 8 refer to leaf positions a,b,c,d,e,f,g₀,h,i, in that order.
- scalar.py uses individual integers and verifies the 811 residual cyclic orders. Both sides of every multiplier identity are reconstructed from the relevant exponent order. The program rejects missing and extra active sets.
- flat.py checks the raw scores with truth tables. audit.py checks sign transitions, reconstructs multiplier identities in degree order, and changes one multiplier in memory to confirm the verifier rejects the change.
- discover.py is optional. To search for new multiplier representations, work in a separate extraction, install SciPy and run python check.py --regenerate. This option rewrites the two order tables and multipliers.json. The normal check never calls the optimizer.

## Reading the data

Keep all power strings as text when opening a CSV in spreadsheet software. A leading zero is significant.

- outside.csv has one line per residual labelled tree and power order. Each capital letter is a leaf and each pair of parentheses is one addition.
- cyclic.csv has one line per residual power order of ABCABCABC. The screen column gives its preliminary bound. Select the 167 rows with `method_D_positive` equal to `joint inequalities` before interpreting the last three columns. In the 644 other rows the two score fields are blank and the retained-set count is zero by default. Among the 167 tested rows, five have no retained subsets and a blank final score. In those five rows the initial score is present. A retained active set need not be realizable.
- In multipliers.json a key joins the nine powers and the indices of active blocks with an underscore. The three tails have signs +--+, +-+- and +-++ in that order. A chain record gives its deletion positions and the proofs for its nontrivial partial sums. Each proof stores a positive denominator and the pairs of constraint index and positive multiplier. Indices start at zero. An empty object means the ordinary half-axis and terminal-sign bounds suffice. An entry named “empty” proves a contradiction to a required strict inequality.
- After check.py succeeds, run python ceiling.py to reproduce the two lists of power orders discussed in Section 23. The comparison output is ceiling.txt. A score of 115 is an upper estimate, and these lists give only part of the work for a test at 114.
- roots.csv represents the closed cell [m·2^shift, (m+1)·2^shift]. The last two columns are the rays on its two sides. There are 87 octic cells.

The PDF and LaTeX source are included. Compile the source twice with pdfLaTeX to resolve references. The typesetting step is separate from the numerical checks.
