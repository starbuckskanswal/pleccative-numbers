# Beyond 21 roots for a binary pleccative octic

This part of the paper studies one fixed binary evaluation tree at a time on the positive ray. Each nonzero power coefficient occurs once. The weights and rays are defined in the paper. The larger example attains 87 roots. The unrestricted maximum lies between 87 and 119. The exact value remains open.

## Reproduce

Extract the ZIP into its own folder. From that folder run the following commands with regular Python 3.10 or later, with assertions enabled. No Python packages are required. Windows users can substitute py for python.

    python check.py
    python check.py --cpp

The first command regenerates the witnesses in a temporary folder, compares the shipped certificates, checks 87 intervals and all rounding cells using rational arithmetic, reruns the Python upper enumeration and compares the saved C++ output. Both commands rerun the grouped Python enumeration and verify the CSV. The second also compiles and runs recheck.cpp, grouped.cpp, joint.cpp, crossing.cpp and screen119.cpp independently. It needs a C++17 compiler supporting __int128, named g++ or a compatible executable named in the CXX environment variable. See the main README for the complete manuscript build instructions.

## Files

- witness.py checks the two explicit examples. The command `python witness.py regenerated` creates two fresh CSV files in a folder named regenerated. Running without an output directory writes to the current directory.
- probes25.csv contains the 26 input numerators, output rays and scaled integer radii for the short disproof. Each input is p/1000. The table proves at least 25 roots.
- roots87.csv contains rational lower and upper endpoints, ray labels, signed polynomial words in ascending power order, and rounded approximations. Read lower_exact and upper_exact as strings with Python's fractions.Fraction. Spreadsheet software can silently round the coordinates or reinterpret signs. Use the rational endpoints for analysis.
- upper.py groups subtrees by histograms of possible signed orientations. It fixes the first sign and accounts for both relative orientations of the children. The JSON it prints is stored in upper.json. For each tree with at least 26 retained sign words, a subset dynamic program maximizes the path weight and Prim's algorithm computes a separate spanning tree bound. A refined row lists the number of retained words, path maximum, spanning tree maximum, and frequency.
- recheck.cpp uses direct enumeration of every coloured tree with no histogram grouping. It fixes the last sign, uses six-bit masks, and applies Kruskal's algorithm for the spanning tree bound. recheck.txt is the recorded output. The final two columns of the histogram are the retained word count and the number of trees with that count.
- check.py checks the reported values, using an independent coordinate-triple rule at each rational endpoint.
- The paper and its LaTeX source contain the definitions, proofs, example and scope limits. The Arms model is attributed to its community sources. The manuscript is a preprint.


## The upper bound of 119

Sections 12.14–12.16 revisit all cases at the lower cutoff. From this directory, run the final stage alone with

    python verify119.py --cpp

Omit --cpp to compare the Python results with the stored C++ enumeration. The full run of check.py includes this step. The log is ../../evidence/cut119_check.log.

- screen119.py computes the path-completion bound for every eligible tree using integer arithmetic. screen119.json gives the counts by number N of retained sign words and the 204 additional tree and order combinations. Each entry of extra contains N, the nested coloured tree, the leaf indices in increasing power order, and a certified upper bound.
- screen119.cpp independently enumerates permutations. It checks the screen and calculates the five complete distributions in screen119.txt. The two programs agree on all 19,896,828 cases in aggregate by class. The distributions include all 181,440 normalized orders per fold.
- extra119.py checks the small configurations and upper bounds 116, 118 and 107 using the three arguments of Lemma 12.24. It checks the structure of each configuration before using the formula.
- finish119.py tests the cyclic orders. Each of the 1,223 rows of finish119.csv specifies the exponents a through i in fold order, the raw path score W, the local four-leaf bound, the joint estimate J, an optional separate estimate, the decisive test, the three first-piece variations if needed and an upper bound. Blank fields indicate an unused test. These are sufficient bounds, not optimized scores or observed numbers of roots.
- The 566 rows marked D_variations use the two ordinary variations of z−d. The 304 marked crossing use Lemma 12.25. The next 189 use the separate estimates and 23 use the first derivative at the common crossing. Another 133 use the disjoint first-zero argument. The remaining eight rows give Table 28. Six use Descartes directly and two use the scaled derivatives in the final proof.
- The checker does not sample positive weights. It certifies the finite conditions for the analytic lemmas. A proof of the conjecture still requires eliminating every count from 88 through 119 or exhibiting a larger example to disprove it.

## The intermediate upper bound of 120

Sections 12.12–12.13 examine all 39 rows above 120 in ratios.csv. The paper proves a loss of at least two from the combined estimate on every row. A sign test alone cannot make this deduction. The proof tracks which word can represent an actual zero before the cut.

- bothcuts.py uses exact rational arithmetic and the numerators k in ratios.csv. For a single positive weight list per order it checks the signs at all six cuts, including both later zeros of c+a−b. The 28,080 signs realize the listed local variation gains. The stored enclosures in bothcuts.csv are exact rational endpoints, with width at most 2^-144. Use fractions rather than converting them to binary64.
- firstzero.py checks the group memberships, legal sign patterns, pair parity and non-overlap of deductions. It verifies the finite hypotheses used in the first-zero proof. The open-interval argument and the treatment of ties are in the manuscript.
- firstzero.csv contains one row per order. The fields before and joint give the previous minimum and the estimate from matched blocks. The field loss is deducted from joint. The final field upper is the minimum of before and joint minus loss. These bounds are 118 for eleven orders, 119 for twenty-two, and 120 for six. This distribution describes only the 39 selected cases.
- The verification through this step is recorded in ../../evidence/bothcuts_check.log. To regenerate the two files separately with assertions enabled, run

      python bothcuts.py > test_bothcuts.csv
      python firstzero.py > test_firstzero.csv

## The intermediate estimate of 122

Sections 12.8–12.11 derive a coefficient test at the first crossing. At the level of the integer test, a failure costs two per block. The inequalities involving all three actual tails constrain every assignment remaining above 120.

- crossing.py uses the local grouping from grouped.py and the shared routines in joint.py. It calculates the common coefficient test with Python integers. Its complete output is crossing.json.
- crossing.cpp scans the orders directly using the orientation routines from grouped.cpp and recheck.cpp. Its output is crossing.txt. The two traversals agree on 18,280,515 orders above 120 and on five histograms, each with 181,440 normalized assignments.
- frontier.py rechecks all 118 orders at the intermediate maximum of 124. Each now scores 118. It generates frontier.csv, containing the 105 cyclic orders above 120 after the path, local and combined estimates. The columns a through i are exponents, listed from the innermost pair to the outermost leaf, with a less than b. The remaining columns give the three estimates, their minimum and the six integer parameters of the coefficient test.
- refine.py produces refined.csv by comparing groupwise partitions and using initial variations. The three extra columns give the bounds after splitting, with the initial variation included, and the minimum of the available bounds. The last column has 20 rows at 121 and 24 rows at 122. Filter it for values above 120 to recover the 44 assignments in Section 12.9. All use a constant term among the last four leaves. The 24 at 122 all put exponent eight on c.
- ratios.py verifies the first-derivative restrictions of Section 12.11 and writes ratios.csv. Of the 44 rows, five fall to 120. The remaining 39 rows give a bound of 121 or 122 and a numerator k for the rational assignment (1, 1, k/1024, 2^-18, 2^-20, 2^-30, 2^-30, 2^-30, 2^-30). The 120 exact signs per assignment certify local conditions only. They do not certify the existence of a polynomial attaining the indicated root bound.
- check.py compares the complete Python and C++ distributions. The additional cyclic filters are checked separately in Python. The command with --cpp also regenerates both witness tables, verifies the 87 isolating intervals and runs the intermediate upper-bound tests. The log through the first derivative test is in ../../evidence/crossing_check.log.

To reproduce individual reports without overwriting reference files, run

    python crossing.py > test_crossing.json
    g++ -std=c++17 -O3 crossing.cpp -o crossing
    ./crossing > test_crossing.txt
    python frontier.py > test_frontier.csv
    python refine.py > test_refined.csv
    python ratios.py > test_ratios.csv

## The intermediate estimate of 124

The final estimate in Theorem 12.1 combines intervals of validity, endpoint variation and simultaneous sign changes at a shared cut. The calculations use integers. They impose no finite search range on the coefficients.

- joint.py enumerates the 232,947 coloured nine-leaf trees and applies the path-completion test. It checks all 12,995,817 tree and exponent-order combinations with W above 124, modulo reversal. The local test uses triples with constant 7, pairs with constant 4 and singletons with constant 0. The two configurations without an eligible three-ray subtree have separate checks. The program verifies the exact prefix sets and accounts for the 198,612 remaining cases by enumerating every order of each of three left folds.
- joint.cpp uses the six-bit tree routines from recheck.cpp and grouped.cpp. It tries permutations directly, without Python's pruning, and counts sign changes one differentiated word at a time.
- joint.json and joint.txt contain the reference counts. The first column of the text file is the number of retained words. The first, other and joint columns form a partition of the orders column. The last three lines give complete histograms with a score and its frequency separated by an equals sign. Each histogram sums to 181,440. Orders in the JSON file list leaf positions in ascending exponent order.
- cuts.py enumerates the 224 sign assignments consistent with two jumps in the same direction and checks the endpoint conventions separately.
- peaks.py generates cyclic124.csv. Its a through i columns are the exponents in the order of the cyclic fold ABCABCABC. The four scores are the raw path weight, the local count, the joint count and their minimum. These 118 assignments maximize the estimate in Section 12.7. They supply no coefficient weights and make no claim of attaining 124 roots. The table concerns the cyclic fold alone. A proof at a lower threshold must also reconsider cases outside this table.

To run the full root checks from this directory, use

    python check.py --cpp

For separate outputs, use

    python cuts.py
    python joint.py > test_joint.json
    python peaks.py > test_peaks.csv
    g++ -std=c++17 -O3 joint.cpp -o joint
    ./joint > test_joint.txt

The proof and interpretation of these numbers are in Sections 12.5–12.7. The path maximum 201 and the grouped maximum 141 quantify intermediate relaxations in Sections 12.2 and 12.4. The CSV files for the 141 and 124 estimates use different rules to choose one representative of each reversal pair. The bound of 124 applies to any fixed tree with one term per exponent, including any subset containing degree eight. The certificate of 87 distinct roots is unchanged.


## Reproducing the intermediate estimate of 141

In the paper, W is the sum of Descartes sign changes over the retained words and U is the estimate that counts some of those words together. The maximum 201 in upper.json and recheck.txt is W. The grouped calculation then gives the intermediate estimate 141.

- grouped.py enumerates 232,947 nine-leaf trees and checks the orientation histogram. It inspects all trees with at least 21 retained words. Any set of at most 20 words has at most 130 sign changes in total. The program uses exact maximum path completions to discard orders with W at most 131.
- grouped.json records the complete summary and a record for each of the 531 remaining trees. A tree is encoded as a nested pair, with ray labels 1, 2 and 3. Positions are numbered from zero in left-to-right leaf order. The choice array names leaves a, b, c and optionally d. The order in each witness lists positions by increasing exponent. Each row of terms gives the number of deleted positions per group, the number of groups, the total cost of Rolle steps, and the sum of sign changes after differentiation. The last two columns add to the bound for those groups. The above histogram counts scores exceeding 131 among selected orders.
- grouped.cpp starts from the six-bit orientation test in recheck.cpp. It tries all permutations modulo reversal on the 939 trees with at least 21 words. It computes the sign of each surviving coefficient of each differentiated polynomial directly. It does not use Python's path pruning or its grouped edge matrices. The expected output is grouped.txt.
- cyclic.py writes cyclic141.csv. Here the columns list powers in fold order, starting with the innermost A and B of ABCABCABC. There is one representative per reversal of the exponent order. The data identify 26 assignments with grouped score 141. No magnitudes are attached to these assignments.

To regenerate the reports from this directory without changing the references, run

    python grouped.py > test_groups.json
    python cyclic.py > test_cyclic.csv
    g++ -std=c++17 -O3 grouped.cpp -o grouped
    ./grouped > test_groups.txt

The grouped computation uses integer operations on signs, orders and trees. No floating-point estimates or sampling of coefficient ranges enter the upper bound. The 87-root lower certificate uses rational arithmetic. The source code for the tests is in check.py.
