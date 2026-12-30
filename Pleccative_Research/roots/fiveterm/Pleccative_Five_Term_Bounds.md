# How many positive zeros can a binary pleccative polynomial have?

**Sarthak Kanswal**  
Research note for review · 29 December 2026

## The question in plain language

Choose one ray for the input and let its distance from zero be $t>0$. Choose at most one term of each power from zero through eight, including the eighth power. Each term has a fixed ray and a length $w_jt^j$, with $w_j>0$. Fix one order and one complete set of binary parentheses. How many different values of $t$ can make this expression equal zero?

**The conjecture is that the maximum is 87.** One expression attains 87. To disprove the conjecture it would suffice to find one expression with 88 distinct positive zeros. To prove it, the upper bound must hold for every allowed choice of weights, rays and parentheses. Switching parentheses from one radius to another changes the problem.

### Results of this investigation

| Scope | Result | Evidence |
|---|---|---|
| Three particular octics | Exactly 87 distinct positive zeros each | Sturm counts, rational interval arithmetic and direct checks of the rays |
| All degree-four expressions | $B_4=11$ | Finite reduction and proofs below, with a rational witness |
| Any five distinct powers from 0 through 8 | At most 11 distinct positive zeros | Same proof, with gaps between powers allowed |
| Crossings that omit one prescribed ray at the last addition | At most 7 for quartics. Up to 8 for some five-term expressions with gaps | Three exceptional sets of powers, with explicit examples |
| An arbitrary five-term expression followed by four successively small terms | Sharp upper bound 87 | Counts on the two sides of each old zero and at the ends of the axis |
| All degree-eight expressions | $B_8\ge87$. The proposed general upper bound is 116 | The previous finite checks ran again. Its analytic proof still warrants independent review |

The new upper bounds in this note are computer-assisted mathematical arguments offered for review. The result for successively small terms leaves the general conjecture open. No manuscript revisions are part of this note.

## 1. The arithmetic being used

The sign system comes from the pleccative community. The [community wiki](https://www.shovel.one/u/pleccative/w/pleccative) and its [account of the construction by Zasharan2 and collaborators](https://www.shovel.one/u/pleccative/w/pleccative/pleccative-extended-reals-zasharan2-et-al) describe a space with a single origin and three rays. Write $A$ for positive, $B$ for negative and $C$ for pleccative. The symbol $\vert$ in $\vert 3$ is a prefix sign. The notation $C(3)$ will avoid any confusion with absolute value.

For $x,y>0$ on the same ray, $A(x)\oplus A(y)=A(x+y)$, and likewise on $B,C$. For distinct rays, cancel the shorter length from the longer. The difference stays on the longer ray. Equal lengths on different rays give the common zero. Zero is neutral. Thus $C(5)\oplus B(2)=C(3)$ and $C(5)\oplus A(5)=0$.

Grouping matters even for three units.

$$
(A(1)\oplus B(1))\oplus C(1)=C(1),\qquad
A(1)\oplus(B(1)\oplus C(1))=A(1).
$$

Multiplication requires its own convention. One model, described by [H. Greer](https://www.hgreer.com/Pleccative/), multiplies magnitudes and combines signs by the cyclic group of order three. Under the assignment $A=0,C=1,B=2$ modulo three, two negative units multiply to a pleccative unit. The community overview discusses alternatives and open questions. Everything proved here starts with the resulting ray and length of each term on the selected input ray. No multiplication law is required beyond this description.

Each expression is a full binary tree. A degree-eight expression can have fewer than nine terms because zero coefficients are omitted. Count the radius of a zero once, regardless of multiplicity. The input origin, other input rays and any separate rule for pooling all terms are outside this definition. Write $B_d$ for the corresponding maximum in degree $d$.

## 2. Recounting the 87 zeros independently

For the first three examples, use powers $0,1,\ldots,8$ in order. Add each new term to the entire expression formed so far. The sequence of rays is $A,B,C,A,B,C,A,B,C$. The following weights are in ascending exponent order.

$$
\begin{aligned}
w^{(1)}&=(1,300,18000,216000,486000,216000,18000,300,1),\\
w^{(2)}&=(4000,4000,800,41,2^{-16},2^{-48},2^{-96},2^{-160},2^{-240}),\\
w^{(3)}&=(1,10,21,10,1,2^{-16},2^{-48},2^{-96},2^{-160}).
\end{aligned}
$$

At a zero, each binary step can be written using ordinary sums or differences of positive lengths. Expanding all these choices gives at least one real equation $\sum_{j=0}^8 s_j w_jt^j=0$ with each $s_j=\pm1$. The 256 choices with $s_8=-1$ cover all equations up to overall sign. Many real solutions do not survive evaluation on the rays.

| Example | Positive root occurrences of the 256 signed equations | Accepted signed equations | Distinct zeros of the fold |
|---|---:|---:|---:|
| Symmetric | 1,024 | 34 | 87 |
| Second | 960 | 34 | 87 |
| Quartic extended by four powers | 992 | 34 | 87 |
| Even powers first, as in Section 5 | 480 | 34 | 76 |

For each real polynomial, `independent_count.py` forms a Sturm sequence by exact integer elimination. Every polynomial in these four tests is square-free. The sign variations at $0$ and $+\infty$ give the number of positive roots. A collection of disjoint dyadic intervals with opposite endpoint signs then attains that number for each equation. The root count certifies that the interval search exhausted the positive axis.

At a signed zero, the signed sum of any initial segment equals the negative of the remaining sum. Bounds from both sides of this identity determine the sign of each proper partial sum. Every such sign was decided strictly in these examples. A new term must have the same orientation as the previous partial sum precisely when the rays agree. With opposite orientations the surviving ray changes if the partial sum changes sign. This test implements the full binary evaluation. The accepted intervals are pairwise disjoint within each example. Simple signed roots with strict earlier comparisons give simple ray crossings.

The three 87-root lists give the same ordered sequence of 87 accepted sign words. For the first two lists, the individual isolating intervals also lie inside the respective previously saved intervals. These comparisons were made after the new count. The supplied verifier needs only the specified examples and the new interval table.

## 3. Counting the sides of a zero

A finite expression is continuous in the metric that measures distance along a ray and through the origin between rays. Away from a finite set, the ray is fixed locally and the length is a signed polynomial. To see finiteness, every tie is a zero of one of finitely many nonzero signed polynomials. Distinct exponents prevent an identically zero equation.

At a zero $z>0$, let $\ell_z$ and $r_z$ be the output rays immediately to its left and right. A **crossing** has different rays on its two sides. A **touch** has the same ray on both sides. At a zero the last two operands either have equal nonzero lengths on different rays or both vanish. In the first situation the two operand rays are constant near $z$.

Define two counts.

* $U$ gives one unit to a crossing with nonzero last operands and two units to every other zero. This includes two units whenever both last operands vanish.
* $V_R$ counts crossings with nonzero last operands at which the prescribed ray $R$ is absent from the two operand rays. Equivalently, both adjacent output rays differ from $R$ at such a crossing.

If $H_J$ counts individual sides of zeros whose output belongs to a set of rays $J$, these definitions imply

$$
\#\{z\}\le U,\qquad H_{\{S\}}\le U,\qquad
H_{\{A,B,C\}\setminus\{R\}}\le U+V_R.
$$

The last inequality counts both sides of a touch even if it stays on a single ray. A crossing with nonzero last operands can contribute two sides away from $R$ precisely when it contributes to $V_R$.

**Five-term bound.** For any five distinct powers from 0 through 8, any tree, any labels and any positive weights, $U\le11$ and $V_R\le8$. In fact $V_R\le7$ except possibly for the three sets below, up to a common shift and reversal. Each exceptional set attains 8.

$$
\{0,1,2,6,7\},\qquad \{0,1,2,6,8\},\qquad \{0,1,2,7,8\}.
$$

A shift multiplies all lengths by the same positive power of $t$. Reversal replaces $t$ by $1/t$ and rescales all lengths together. Both operations preserve the counts. Sections 6–9 give the proof.

## 4. Why 11 is sharp for quartics

Write $F$ for the expression

$$
\Bigl(\bigl((A(1)\oplus B(10t))\oplus C(21t^2)\bigr)
            \oplus A(10t^3)\Bigr)\oplus B(t^4).
$$

Exact evaluation at the following rational points gives the indicated output rays.

| $t$ | $1/20$ | $8533/100000$ | $1/10$ | $1367/10000$ | $7/50$ | $1/5$ |
|---|---|---|---|---|---|---|
| Ray | A | B | C | B | A | B |

| $t$ | $1/3$ | $1/2$ | $1$ | $3/2$ | $3$ | $8$ |
|---|---|---|---|---|---|---|
| Ray | A | B | C | B | A | B |

These two rows form one increasing sequence. Between any two successive samples the continuous path must pass through the origin because its endpoint rays differ. There are 11 disjoint open intervals. The upper bound $U\le11$ forces exactly one crossing in each, with no other zeros. Their missing-ray counts in order $A,B,C$ are $(4,0,7)$.

A polynomial with at most four nonzero terms has at most seven positive zeros by the shorter enumeration in Section 6. The displayed example and the five-term bound therefore give

$$
\boxed{B_4=11}.
$$

## 5. A sharp restricted result in degree eight

Start with **any** five of the powers $0,\ldots,8$. Choose arbitrary positive weights, labels, order and binary parentheses on those five leaves. Append the four unused powers in **any** order, one at a time, always combining the entire current expression with a single new term.

The hypothesis on the weights is sequential. After the first five terms have been fixed there is a positive threshold for the next coefficient. For each choice below it there is a new positive threshold for the following coefficient, and so on. Thresholds can depend on all the previous choices. Merely requiring a decreasing sequence of coefficients would be insufficient to invoke this argument.

**One step.** Write $L(t)$ for the current length and add $R(\varepsilon t^k)$. Around an existing zero, on each sufficiently short punctured side, $L(t)/t^k$ is a positive analytic expression tending to zero. Its first nonzero Taylor term gives strict monotonicity there, even at a multiple zero. For sufficiently small $\varepsilon>0$, each side on a ray different from $R$ gives exactly one new root. Each side on $R$ gives none. At an old zero itself the new term is nonzero.

At each end of the positive axis the leading term on that end eventually wins every comparison along its path, fixing a single output ray there. The ratio $L(t)/t^k$ has a nonzero leading power because $k$ is unused. It tends monotonically to zero at one end precisely when $k$ lies outside the old exponent range. At all other ends the ratio tends to infinity. There is at most one new root from the ends, with equality when there is a vanishing end and its old ray differs from $R$. On the remaining compact set the ratio has positive minimum, so all new roots have been accounted for.

Let $\delta=1$ when the added exponent is exterior and $0$ otherwise. Each new zero is a crossing of the old side's ray with $R$ and has nonzero final operands. If $N'$ counts new zeros and $M'$ is the largest new missing-ray count, the side bounds imply

$$
N'\le U+V_R+\delta,\qquad M'\le U+\delta .
$$

Indeed, a crossing missing a specific ray other than $R$ must come from one particular old ray, or from an end. After this first step every zero is a crossing with nonzero final operands. Thus subsequent steps satisfy

$$
(N,M)\ \longmapsto\ (N',M')\le (N+M+\delta,\ N+\delta)
$$

componentwise. More precisely, writing $m_S$ for the number of crossings missing $S$, the new counts before the end contribution are $m'_R=0$ and $m'_S=m_S+m_R$ for $S\ne R$.

**The order of the exponents matters.** Let $s$ be the largest initial exponent minus the smallest. At most $8-s$ new exponents can be exterior. The four successive exterior flags contribute to the final bound with coefficients $5,3,2,1$, respectively. If $M_0$ bounds $V_R$ for all initial rays, iteration gives

$$
N_8\le 5\cdot11 +3M_0+5\delta_1+3\delta_2+2\delta_3+\delta_4.
$$

| Initial span $s$ | Sufficient $M_0$ | Maximum number of exterior steps | Upper estimate |
|---:|---:|---:|---:|
| 4 | 7 | 4 | 87 |
| 5 | 7 | 3 | 86 |
| 6 | 7 | 2 | 84 |
| 7 | 8 | 1 | 84 |
| 8 | 8 | 0 | 79 |

Only the first row can attain 87. It requires a consecutive block of five powers with all four additions exterior. The other entries are upper estimates. No assertion of equality in those rows is needed.

**Equality.** Take the quartic in Section 4 and adjoin powers $5,6,7,8$ with respective labels $C,A,B,C$. At each end step the new ray differs from the old leading ray. Starting with the missing counts already computed gives

| Degree | Zeros | Missing A | Missing B | Missing C |
|---:|---:|---:|---:|---:|
| 4 | 11 | 4 | 0 | 7 |
| 5 | 19 | 12 | 7 | 0 |
| 6 | 32 | 0 | 20 | 12 |
| 7 | 53 | 20 | 0 | 33 |
| 8 | 87 | 54 | 33 | 0 |

This establishes sharpness under the stated sequential hypothesis. Section 2 separately verifies an explicit choice of weights for the 87-root count.

**An interior example.** If the five starting powers are $0,2,4,6,8$, substituting $u=t^2$ reduces the initial problem to a quartic, so $M_0\le7$. All four flags vanish. The resulting sharp bound is 76. Use $F(t^2)$ and append powers $1,3,5,7$ on rays $C,A,B,C$ to get successive counts $18,29,47,76$ for sufficiently small coefficients. The independent check uses respective weights $2^{-16},2^{-32},2^{-48},2^{-64}$ and confirms 76 for that particular expression.

The argument gives no threshold uniform in the first five weights. A finite, unrestricted coefficient can introduce additional intersections away from the old zeros. Moreover a general nine-leaf tree need not end in four successive single-leaf additions.

## 6. Proof of the five-term bound — reduction to real polynomials

### 6.1. Retaining possible equations

A word assigns an ordinary algebraic sign to each leaf. Reversing every sign represents the same equation at zero. A signed label such as $-A$ is a bookkeeping device for a term of a real equation. The minus sign does not change ray $A$ into ray $B$.

For each subtree record the oriented rays on which its signed sum can represent its output length, with the indicated orientation.

1. A leaf starts with its assigned sign and its own ray.
2. Two identical oriented rays can add and pass their common orientation to the parent.
3. Distinct underlying rays with opposite orientations can cancel. Either child can survive, retaining its orientation.
4. At the top require the third rule and record the ray missing from the two operands. For the count $V_R$ retain only words admitting the missing ray $R$.

These rules give necessary conditions. They may retain unused equations, which is harmless for an upper bound. When a subtree is zero, one can keep an allowed orientation of its zero length and reverse every sign in that subtree as necessary to fit its sibling. If both final operands vanish, each can offer at least two distinct ray labels, by induction from the cancelling children. Choose different labels and orient them oppositely. This gives at least one retained equation.

For a zero with nonzero last operands, choose the actual formula from either punctured side by expanding the two final lengths as a difference. If the output touches zero and the two words differ up to sign, there are two available occurrences. If they agree, orient the first operand positively on both sides. Its nonzero limiting length fixes the overall sign. The same polynomial then has the same sign on both sides and a root of multiplicity at least two. A crossing costs one occurrence. This explains the use of multiplicities to bound $U$.

When neither last operand is a single leaf, a five-leaf tree splits into two and three leaves. The two-leaf side can vanish at most once, since its exponents are distinct. We therefore reserve one extra unit for the possibility that both last operands vanish. The calculation below targets 10 occurrences in this case, and 11 for a tree with a final single leaf. For $V_R$ no such extra unit is needed because its definition requires nonzero final operands.

The sign variations of a word in increasing power order bound the number of positive roots of its real polynomial, with multiplicities, by Descartes' rule of signs. For one through four leaves the maximum numbers of retained words are $0,1,2,3$, respectively. At most one word modulo sign can alternate completely. The resulting raw upper counts are $0,1,3,7$. The script enumerates all these cases.

### 6.2. The first cut shared by several equations

All five-leaf cases exceeding their raw targets contain a three-leaf subtree joining a pair on distinct rays to a singleton on the third ray. This is an assertion checked during enumeration. Call the pair powers $p<q$. They tie at a unique radius $\rho$. Replace $t$ by $\rho u$. At $u=1$ they now have the same length. Write the lengths at that point as a vector of four positive unknowns, one for the pair and one for each remaining term.

Orient each word so that the singleton in this triple has positive sign. For $u<1$ the member of power $p$ wins the pair. To oppose the singleton, the pair signs must be $(-,+)$ in power order. For $u>1$ the pair signs must be $(+,-)$. These restrictions hold even when higher nodes cancel.

For each left equation use $P^*(u)=u^D P(1/u)$ and for each right equation use $P(u)$, where $D$ is the largest exponent after removing the common smallest power. Both are now counted on $u>1$. Let $F_0$ be one of these two polynomials, with powers $e_0<\cdots<e_4$ after the chosen transformation. Put

$$
F_{k+1}(u)=uF_k'(u)-e_k F_k(u),\qquad 0\le k<4.
$$

The positive roots of $F_0$ on $(1,\infty)$, counted with multiplicity, are at most the variations in

$$
F_0(1),F_1(1),F_2(1),F_3(1),F_4(1)
$$

after zeros are dropped. Here is a direct proof. The derivative of $u^{-e_k}F_k(u)$ has the sign of $F_{k+1}(u)$. Rolle's theorem charges one derivative zero between successive roots and the usual multiplicity losses at each root. When the two signs just to the right of 1 agree and $F_k$ has a root, there is also a derivative zero before its first root. Indeed $u^{-e_k}F_k$ initially moves away from zero and must turn back. When $F_k(1)=0$ its right-hand sign agrees with the first subsequent nonzero entry of the list, by differentiation. The last function is a monomial, so summing the losses proves the assertion.

All entries are linear forms in the four masses. A monomial with transformed power $e_j$ contributes its signed mass times $\prod_{i<k}(e_j-e_i)$ to entry $k$. For consecutive powers the rows agree up to positive factors with the Taylor coefficients at 1. The dedicated quartic calculation uses binomial coefficients.

### 6.3. Roots on a cut and vanishing rows

The open-interval calculation must also pay for zeros exactly on a cut. At $u=1$ the pair vanishes and the singleton is nonzero. If the top operands both vanished, the tree would have to split into a pair and this triple, which is impossible here because the triple is nonzero. All comparisons above the triple are strict before the last cancellation. Thus both choices of orientation of the tied pair give valid words, one on each side. Their remaining signs agree when oriented by the singleton. Both first rows vanish at the cut and are the same nontrivial linear form in the masses.

Take two sufficiently small opposite generic perturbations of the masses, maintaining equality of the pair at 1. Every nonzero row keeps its sign. Inserting signs at formerly zero rows cannot decrease the variation of a list with zeros deleted. On a side with zero first row, the perturbed first row takes opposite signs for the two perturbations. Compared with the first originally nonzero row this adds at least half a variation on average. The two sides together therefore pay for one root at the cut. This suffices for $V_R$ and for a crossing in $U$.

For a touch counted twice in $U$, the two adjacent signs of the real formulas agree, since the nonzero upper comparisons fix their orientation relative to the singleton. Choose the perturbation making their common first row opposite to this sign. This pays for two units. There is only one cut in the full-count calculation. This reasoning bounds sign variations and does not assume that multiple roots survive perturbation.

For 14 additional marked cases, split each left interval at $u=1/2$. On the pieces use
$$
u=\frac{L+(L+1)x}{2(1+x)},\qquad L=0,1,\quad x>0,
$$
clearing the positive denominator to degree $D$. Descartes' rule applies to the resulting coefficients. At the new cut the endpoint rows are a positive multiple of the value at $1/2$ in the two lists. A retained equation at that cut is valid for both pieces of its assigned half-axis. Each endpoint again contributes at least half a variation on average. The averaging works for more than one cut by linearity, since these are marked cases and only one unit is needed per crossing. Even when the first and last rows of one list vanish, the gains use opposite ends of its nonempty subsequence of nonzero rows.

### 6.4. Exhausting the continuous weights

Normalize the four masses to have sum 1. The rows of all equations divide the positive simplex into cells on each of which every nontrivial sign is constant. The preceding argument allows a maximum over open cells, including for boundary choices of the original weights.

A vertex of a closed cell lies on three independent bounding planes in addition to the normalization hyperplane. The solver enumerates triples of row and coordinate planes and forms their common null vector by $3$-by-$3$ integer minors. It retains a nonnegative direction whenever one exists. For a proposed partial list of strict signs, keep the directions satisfying all corresponding weak inequalities. Every requested inequality, including each coordinate inequality, must be strict at some surviving direction. This is necessary because a nonempty bounded polytope is the convex hull of its vertices. It suffices because the sum of the selected directions satisfies all the strict inequalities. The depth-first search therefore discards a sign choice exactly when it is infeasible.

The second implementation rebuilds the linear forms by successive differentiation or direct multiplication. It eliminates variables from strict inequalities by Fourier–Motzkin elimination, testing every lower bound against every upper bound. This also checks the number of open cells. The two implementations share the mathematical reduction. A match tests the finite computation, while the reduction itself requires the arguments given here.

## 7. Size and outcome of the finite calculation

There are 14 ordered binary shapes, $3^5$ ray assignments and $5!$ exponent orders. The calculation deliberately includes repetitions caused by the commutative operation. It counts the following cases before grouping identical systems of equations.

| Check | Configurations | Above the raw target | Distinct systems after grouping |
|---|---:|---:|---:|
| Last addition has a single leaf | 291,600 | 6,528 | 34 |
| Last addition has two and three leaves | 116,640 | 1,152 | 3 |
| One prescribed missing ray, all three choices | 1,224,720 | 8,448 | 22 |

The program records the positions of the tied pair and all the oriented words in exponent order. Reversing the exponent order is permitted since every reversed gap pattern is tested as well. There are $\binom84=70$ possible lists starting at zero. The 59 systems therefore give 4,130 checks. Another 70 two-word bounds are used in Section 8. The two solvers count open cells separately for each system and pattern, so shared cells between different systems can contribute more than once.

* In 280 cases, two forms of a left fold need the argument in Section 8. The code checks the actual placement and labels of the leaves for each underlying high-scoring configuration.
* In 14 additional marked cases the first calculation gives 8. The extra cut in Section 6.3 brings 11 of these to at most 7. The remaining three sets of powers are exactly those displayed in Section 3.
* All other cases meet their stated targets. The auxiliary calculation bounds the two-word sum in Section 8 by 5 for each of the 70 power lists.

The table `five_terms.csv` distinguishes a bound obtained from the first calculation from one requiring a hand argument. The tags `abcde` and `abced` refer to increasing power order for the letters in the next section. The tag `half` indicates the extra cut. To display the exponent column correctly in a spreadsheet, import it as text so that the leading zero is retained.

## 8. The two orders requiring a hand argument

After swapping siblings, renaming rays and reversing powers if needed, the expression is a left fold with successive lengths

$$
a=1,\quad b=t^p,\quad c=Xt^q,\quad d=Yt^m,\quad e=Zt^n,\qquad
0<p<q<\min(m,n),\quad m\ne n .
$$

Here $X,Y,Z>0$ and the first two terms tie at 1. The label pattern for the full count is $A,B,C,A,B$. For the marked count the final ray may instead be $C$. In either marked case the fourth output must be $A$ to cancel the last term with the required missing ray.

### 8.1. Cancellation between C and B

In the full count, if the fourth output is $C$, the equation is $c-|1-b|-d-e=0$. Its two expressions on the left and right of 1 are

$$
P_L=-1+b+c-d-e,\qquad P_R=1-b+c-d-e .
$$

Their Descartes bounds are 2 and 3. If $X>Y+Z$, $P_L$ is positive at 1 and negative at infinity. At least one of its two allowed positive roots lies outside its assigned interval, giving a total of at most 4. If $X\le Y+Z$, then $c<d+e$ for $t>1$, so the right side contributes no root there. The left side has at most two roots counted with multiplicity through 1. Even one extra unit for a touch at the cut keeps the total below 4.

### 8.2. Cancellation with A as the fourth output

Set $g=1-b+c$ and $H=d-e$. For $t\le1$ the equation is
$$
Q_L=-1+b+c-d+e=0.
$$
For $t>1$ the first pair is on $B$ and the sign of $g$ says whether the third term overcomes it. The equations are
$$
Q_R=g-H=0\quad(g\ge0),\qquad
Q_I=g+H=0\quad(g\le0).
$$
Thus on the right $|g|=H$. A solution requires $H\ge0$. At $g=0$ both formulas can vanish only if $H=0$. Away from these switching points a touch has multiplicity at least two in its polynomial. At a common endpoint we allow both adjacent formulas to pay for a touch.

**If $m>n$**, the Descartes bounds for $Q_L,Q_R$ are 2 and 3. On $t>1$ with $H\ge0$, put $y=t^p$, $\alpha=m/p$ and $\beta=n/p$. The function $g=1-y+Xy^{q/p}$ is strictly convex in $y$. On the interval where $Yy^\alpha\ge Zy^\beta$, the second derivative of $H$ is positive since $\alpha>\beta>1$. Therefore $g+H$ is strictly convex there with strictly positive second derivative. It has at most two zeros counted with multiplicity on this interval. The total is at most 7. A solution at $g=H=0$ belongs to both $Q_R$ and $Q_I$, as required.

**If $m<n$**, the ordinary Descartes bounds for $Q_L,Q_R,Q_I$ are 3, 4 and 3. If $g$ never becomes negative on the right, only $Q_L,Q_R$ are needed, giving 7. Otherwise strict convexity in $y=t^p$, the value $g(1)>0$ and eventual positivity give exactly two roots $1<u<v$ of $g$ in the $t$ variable. Write $T=(Y/Z)^{1/(n-m)}$. We have $H>0$ to the left of $T$ and $H<0$ to its right.

We use the following two facts.

1. The two equations $Q_L,Q_R$ together cost at most 5 on their respective halves, before imposing $g\ge0$ on the right. These are precisely the two words `-++-+` and `+-+-+` in the auxiliary calculation of Section 7. The cut argument pays for a crossing or touch at 1.
2. If $T\ge u$, $Q_R$ has at most one zero on $[1,u)$, and that zero is simple. To see this write $U_*=u^p$, $W=T^p$, $\alpha=m/p>1$ and $\gamma=(n-m)/p>0$. As $y$ approaches $U_*$ from below, $g/(U_*-y)$ decreases by strict convexity and $g(U_*)=0$ in the $y$ variable. Meanwhile
$$
\frac{H}{U_*-y}
=Zy^\alpha\left(\frac{W^\gamma-U_*^\gamma}{U_*-y}
+\frac{U_*^\gamma-y^\gamma}{U_*-y}\right)
$$
has positive derivative. The first term after multiplication is nondecreasing. For the second term use
$$
\frac{U_*^\gamma-y^\gamma}{U_*-y}
=\gamma\int_0^1\big((1-s)y+sU_*\big)^{\gamma-1}\,ds .
$$
After multiplying by $y^\alpha$, the logarithmic derivative of the positive integrand is at least $(\alpha+\min(0,\gamma-1))/y>0$. The difference of the two ratios has strictly negative derivative. This proves the assertion, including simplicity.

The remaining cases are as follows.

* If $T\le u$, the negative part of $g$ cannot supply an interior solution. Fact 1 gives 5, with room for two additional units if $T=u$.
* If $u<T<v$, the only possible right-hand $Q_R$ solutions occur before $u$. Fact 2 gives one. The full Descartes bounds of 3 each for $Q_L,Q_I$ give a total at most 7. A zero at 1 can be counted once on each side.
* If $T>v$, then $Q_I(v)>0$ and $Q_I$ is negative eventually. At least one of its three allowed positive zeros is beyond $v$. This leaves at most two on $(u,v)$. Fact 1 gives 5 more.
* If $T=v$, $Q_I(u)>0$ and $Q_I(v)=0$. Its open interval $(u,v)$ costs at most two by Descartes. If the zero at $v$ is a crossing, the interval and endpoint together cost at most three. If it is a touch, the last term wins just to the right of $v$, since $H<0$ there and $g>0$ is small. The fourth output is on $A$ near $v$ because its length at $v$ is $d(v)>0$. For a touch the last term must also win on the left, giving $Q_I<0$ just before $v$. The multiplicity sum on $(u,v)$ is then odd and at most two, hence at most one. The touch costs two more. In either case Fact 2 and the three allowed left roots give at most $1+3+3=7$.

This proves the bound 7 for the marked exceptions. In the full exceptions Sections 8.1 and 8.2 give $4+7=11$. The proof uses the distinct expressions $g-H$ and $g+H$ separately. Their derivatives need not agree.

## 9. Sharp examples with eight crossings missing one ray

The three exceptional supports in Section 3 really do allow eight such crossings. For any $(m,n)$ among $(6,7),(6,8),(7,8)$, take the left fold in the following order.

$$
A(t),\quad B(t^2),\quad C(X),\quad B(Yt^m),\quad A(Zt^n),
$$
$$
X=\frac6{25},\qquad
Y=\frac{nX-1}{n-m}+10^{-5},\qquad Z=Y-X+10^{-12}.
$$

To test when the fourth output is $B$ with length equal to the last term, use
$$
h(t)=
\begin{cases}
|X-t+t^2|-Yt^m+Zt^n,&0<t\le1,\\
X+t-t^2-Yt^m+Zt^n,&t>1 .
\end{cases}
$$

Below 1 the first pair is on $A$ and the third output has length $|X-t+t^2|$ on $A$ or $C$, or is zero. Above 1 the pair is on $B$, so the signed excess on $C$ before the fourth term is $X+t-t^2$. In both cases $h=0$ forces the fourth output to be on $B$ with positive length $Zt^n$. Locally the last addition then gives the sign of $h$ as an $A$ versus $B$ comparison. Hence each sign-changing zero of $h$ counts toward $V_C$.

The exact signs for all three choices of $(m,n)$ are identical.

| $t$ | $0.35$ | $0.4$ | $0.47$ | $0.7$ | $0.99$ | $0.99999$ | $1$ | $1.01$ | $2$ |
|---|---|---|---|---|---|---|---|---|---|
| Sign of $h$ | $+$ | $-$ | $+$ | $-$ | $+$ | $-$ | $+$ | $-$ | $+$ |

These decimals denote exact fractions. For example $h(1)=10^{-12}$. The eight intervals have disjoint interiors and nonzero endpoints. They certify $V_C\ge8$ and Section 7 gives the matching upper bound. This is a counterexample to imposing the seven-crossing quartic limit on five terms with arbitrary gaps. It supplies no counterexample to $B_8=87$.

## 10. Reproducing the calculations

Extract the accompanying archive and open a terminal in the extracted folder. All scripts use the Python standard library. Run with Python 3.10 or newer and with assertions enabled. On Windows, `py` can replace `python`. No external packages, network access or original project files are needed.

```text
python -B quick_check.py
python -B independent_count.py
python -B quartic.py
python -B five_terms.py
python -B crosscheck.py
```

The last two scripts use up to four worker processes. Add `--serial` to either command to use a single process. The fourth check is the slowest. The default commands compare regenerated results against the included tables. They leave the tables unchanged.

| File | Role |
|---|---|
| `quick_check.py` | Directly evaluate the binary additions at the 674 exact interval endpoints. Different rays at the two ends certify at least one root inside each interval. This short test alone cannot rule out other roots. |
| `independent_count.py` and `isolations.csv` | Four exact octic counts. Each row gives a signed equation in ascending power order and two rational endpoints. There are 337 intervals across the four expressions. |
| `quartic.py` and `quartic_checks.csv` | Enumerate the trees, check the special folds, calculate the 59 consecutive-power cases and verify the rational quartic witness. |
| `five_terms.py` and `five_terms.csv` | Extend the calculation to all 70 translated power patterns, perform the extra cuts and check the three eight-crossing examples. |
| `crosscheck.py` | Rebuild the signed equations by tracking possible winning rays. Recompute the cell counts and maxima by strict linear elimination. |

The independent recursion agreed for 3,870 labelled trees of sizes two through five. The two cell algorithms matched on 4,200 table rows, with 356,338 open cells in the first pass and 24,747 in the extra subdivisions. These totals are sums across the separate checks. The scripts verify the finite claims. They do not mechanically verify the hand arguments in Sections 5–9.

### Status of the unrestricted question

The earlier general calculation in the separate research note dated 28 December used a different reduction. The rerun reproduced its finite checks, including 448 integer identities. That rerun establishes reproducibility of those checks. It leaves the earlier analytic reductions to be assessed independently. The number 116 remains a proposed upper bound. The smaller upper bounds proved here have the hypotheses stated in their individual sections.

A concrete next case is to keep an arbitrary five-term expression and let the sixth coefficient take every positive value. On one interval with fixed output ray and nonzero signed length $P(t)$, changes in the number of intersections with $w t^k$ can occur at critical values of $P(t)/t^k$, or at interval ends. The interior candidates satisfy $tP'(t)-kP(t)=0$. A proof would need to control these events across the intervals for a common value of $w$, including boundaries where a subtree vanishes. The small-coefficient argument alone gives no such control.
