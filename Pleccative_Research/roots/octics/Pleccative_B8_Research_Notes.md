# Root counts for binary pleccative octics

**Sarthak Kanswal · Research notes · 28 December 2026**

## Result for review

For one fixed input ray, let $B_8$ denote the maximum number of distinct positive radii at which a binary pleccative polynomial of degree eight vanishes. Allow any leaf order and full binary tree, with at most one term of each degree. The computation and proof below give the proposed enclosure

$$
\boxed{87\ \le B_8\ \le 116}.
$$

The upper limit in the project manuscript is 119. The difference comes from counting equations on the two sides of a crossing separately, using incompatible sign changes within a pair of equations, and certifying inequalities shared by several equations. The last step uses 448 integer identities. The conjecture $B_8=87$ remains open.

A second result concerns a possible route to the conjecture. There are octics with **exactly 87 simple roots** for which a monomial is strictly smaller than the sum of its neighbours at every positive argument. Therefore weak dominance cannot be imposed on all examples attaining 87. The construction extends to every degree $d\ge3$.

This note keeps the investigation separate from the manuscript. It is a computer-assisted mathematical argument for review. Its finite calculations are reproducible. The analytical reductions still need independent scrutiny.

### Model and attribution

The three-ray operation is community work. For background see Hastings, [Let's do the Pleccatives](https://www.lesswrong.com/posts/eSy2u8CHaXKtRaQXH/let-s-do-the-pleccatives), and H. Greer, [Pleccatives](https://www.hgreer.com/Pleccative/). These sources supply context for the arithmetic and equations. No claim of priority for the number system or for a general root-count theorem is made here.

At a fixed input ray, a leaf has a fixed label $A,B$ or $C$ and a length $w_jt^j$ with $w_j>0$ and $t>0$. Equal labels add. Different labels cancel the shorter length and retain the excess with the winning label. A tie on different labels gives the common origin. We count each radius once. The coefficient signs, tree and leaf order are fixed for the entire axis. Zero coefficients are omitted. Neither the origin nor roots on a second input ray are included.

## 1. An exact example outside weak dominance

Start at the left and add one term at a time in ascending power order. Use ray sequence $ABCABCABC$ and weights

$$
(w_0,w_1,w_2,w_3)=(4000,4000,800,41), \qquad
w_j=2^{-8(j-2)(j-3)}\quad(4\le j\le 8).
$$

Weak dominance requires each monomial to reach at least the sum of the others somewhere. Yet for every $t>0$,

$$
4000t+41t^3\ \ge\ 2\sqrt{164000}\,t^2\ >\ 800t^2.
$$

Equivalently $w_2^2/(w_1w_3)=160/41<4$. This strict inequality concerns the magnitudes alone, even before the tree is evaluated.

The table gives independently counted roots of each truncation. A label is missing at a crossing if it is the third label, absent on both sides.

| Degree | Distinct positive roots | Missing A | Missing B | Missing C |
|---:|---:|---:|---:|---:|
| 3 | 6 | 0 | 4 | 2 |
| 4 | 11 | 4 | 0 | 7 |
| 5 | 19 | 12 | 7 | 0 |
| 6 | 32 | 0 | 20 | 12 |
| 7 | 53 | 20 | 0 | 33 |
| 8 | 87 | 54 | 33 | 0 |

**Why these are exact counts.** In the tripod metric the distance on one ray is the difference in lengths and across rays is their sum. Adding a fixed term is nonexpansive. On a ray the input traverses a path of speed one, passing through zero if necessary. Paths between rays go through zero, giving the same bound. A telescoping comparison therefore bounds output movement by the sum of all leaf movements.

The Python checker **verify_fold.py** first proves strict dominance of the extreme powers on both omitted tails. It subdivides the rest into dyadic cells $[m2^s,(m+1)2^s]$. On each cell it discards the cell if the output length at the left endpoint exceeds the sum of the leaf increases. Otherwise it uses interval bounds to fix every comparison before the final addition. On different final rays the equation is an ordinary signed polynomial $P$. Bounds on $tP'(t)$ certify strict monotonicity, after which endpoint signs decide existence and uniqueness. Cells unresolved by these tests are bisected. The checker rejects unresolved cells, endpoint roots in a monotonicity check and overlapping interiors. Every calculation uses integers after a common scaling. The degree-eight run visits 111,984 cells. The 208 isolating intervals across all six degrees are in **roots.csv**. Shared endpoints of adjacent cells are nonroots.

**Extension to all degrees.** Write $F_0=0,F_1=1$ and $F_{k+2}=F_{k+1}+F_k$. In this paragraph $F$ denotes a Fibonacci number. For every $d\ge3$ there is an open set of cyclic folds of degree $d$ with exactly $F_{d+3}-2$ simple roots and the same failed dominance condition.

To see this, start with the verified cubic. Its six roots have strict intermediate comparisons and simple final equality. Append a sufficiently small positive multiple of $t^{d+1}$ on the next cyclic ray $R$. Around each old zero the old length is the absolute value of a smooth signed function with nonzero derivative. After division by $t^{d+1}$ its length is strictly monotone on each sufficiently short side. On each side where the outgoing ray differs from $R$, the new constant level is therefore met once. The other side contributes nothing if its label is $R$. At the old zero itself the new output is nonzero. This splits a crossing into two if $R$ was missing and otherwise keeps one crossing.

Outside these neighbourhoods a compact interval is bounded away from zero, including the small-radius end. For large $t$ the old leading leaf wins, has a fixed ray different from $R$, and the old length divided by $t^{d+1}$ decreases strictly to zero. This follows from its leading term $w_d/t$ and the eventual fixed comparisons of the lower powers. There is exactly one new outer crossing. All new roots again have strict intermediate comparisons and a simple final equality.

If the missing counts for $R$, the next ray after $R$, and the old leading ray are $(u,v,0)$, the new counts in the rotated order are $(u+v+1,u,0)$. The initial pair $(4,2)$ equals $(F_5-1,F_4-1)$. Induction gives the stated counts. Strict neighbourhood, compactness and tail estimates persist under sufficiently small changes of the positive coefficients, as does the strict coefficient inequality. This extension uses successively small coefficients, with the displayed explicit list checked only through degree eight.

## 2. Counting signed equations

Represent an oriented subtree by a signed ray. A word assigns signs $\pm1$ to the leaves. Two equal oriented rays can pass through an addition. Distinct underlying rays with opposite signs can cancel and either child can win. In the latter case a root at their meeting is also allowed. All other combinations are rejected. At a zero subtree one may choose an allowed label and flip all its signs to fit a nonzero sibling. When both children vanish either a common label or opposite orientations on different labels can be used. Induction gives a retained word for every root. Reverse all signs freely and choose one witnessing word per radius.

Each retained word gives a signed polynomial equation. A word can admit extraneous zeros, so this is an upper count. Let $V(P)$ be the number of sign changes in exponent order after zero coefficients are omitted. Descartes' rule bounds positive zeros counted with multiplicity by $V(P)$. With nine leaves there is only one fully alternating word modulo negation and at most eight with seven variations. Thus 17 or fewer retained words cost at most $8+8\cdot7+8\cdot6=112$.

For a power $h$ use the operator

$$
L_hP=tP'-hP=t^{h+1}(t^{-h}P)'.
$$

An operator deletes the monomial of power $h$ and multiplies every remaining coefficient of degree $j$ by $j-h$. The operators commute. Write $V_E(w)$ for the variation after deleting the letters in $E$ from a signed word $w$ by these operators. Letter names in an operator stand for their exponents.

### A variation bound with cuts

On each open piece let $F_0$ be a signed polynomial, $F_{j+1}=L_{h_{j+1}}F_j$, with one common terminal polynomial $J=F_k$. No entry is identically zero. Let $v$ denote variations in the ordered list of signs of the entries, taken just inside each piece. At a positive zero of an entry of order $m$ the next entry has order $m-1$, and the adjacent signs change from opposite to equal. A zero of the next entry alone can increase the variation by at most its multiplicity. Summing over adjacent comparisons bounds the number of zeros of the first entry on each open piece by the initial variation minus the final variation plus the zeros of the terminal entry, counting multiplicities.

Summing the pieces and using Descartes gives

$$
N\le v(0^+)+V(J)+
\sum_x\big[v(x^+)-v(x^-)+\iota_x-\nu_x(J)\big].
$$

Here the cuts are $x$, the indicator $\iota_x$ charges an assigned cut root at most once, and $\nu_x$ is multiplicity. We often use $v(0^+)\le k$. One can instead read each initial sign from its least surviving exponent. The first term is then reduced by the number of equal adjacent signs.

Where the chain from entry $j$ onward is common, truncate the jump calculation at that entry and match its two signs. Any discrepancy of its signs costs at most one in the preceding comparison and is covered by its multiplicity, using the same adjacent-pair argument on the common part. At a continuous first entry use its common sign. If it vanishes, its left comparison is unequal and its right comparison equal. Choosing the common sign to match the left second sign pays for a possible assigned root. Matching both ends gives an even variation increase, at most $2\lfloor k/2\rfloor$. A switch of just the first entry costs at most one. If one branch vanishes, the comparison on that side is already unfavourable to an increase. A tangency with an isolated extra choice can be charged one separately.

These rules also work on half-lines, including one endpoint if assigned there. An endpoint zero at the right removes at least one unit in the final variation. For direct polynomial counts one can instead apply Descartes on the whole axis. Any unassigned interior polynomial zero or duplicate count of the same radius can be deducted from the corresponding upper count.

## 3. Local groups and the tree enumeration

A fold adds individual leaves successively to an initial pair. To count local groups, use letters for positive monomials and $p_a,p_b,\ldots$ for their powers. Reversal by $t\mapsto1/t$ and multiplication by $t^8$ preserves all positive roots and reverses exponent order. Orient the first mixed pair so the side $a>b$ comes first, using reversal when needed. For distinct first three rays $A,B,C$ normalize the sign at $c$ to positive. Put

$$
r=(w_a/w_b)^{1/(p_b-p_a)},\quad
z=c-|a-b|,\quad g=c+a-b,\quad D=z-d,\quad I=\{t>r:g<0\}.
$$

Here $w_a$ means the weight of the leaf named $a$, and similarly for the others. The first two signs are $(-,+)$ to the left and $(+,-)$ to the right. With $p_a<p_b$ the number of zeros of $g$ to the right is at most $G=1+\mathbf{1}_{p_c>p_b}$ by Descartes. All formulas below use this orientation.

* **Two words.** With remaining signs fixed, their combined form is $z+S$. Delete $a,b$ to get $4+V_{ab}$. Round down by one if this bound has the wrong parity for the two extreme signs. A cut root would lower the cost at the cut to at most one. Otherwise equality requires simple zeros and the parity follows from continuity. At an extreme occupied by $a$ or $b$ use a negative sign. One can also sum the two raw variations.
* **Three words.** If the fourth ray is $A$, use $z-d+S$ off $I$ and $z+d+S$ on $I$. When the output at the third step is on $B$ with negative orientation, the sign at $d$ must be positive. Otherwise the negative sign suffices. The three prefixes are $(-,+,+,-),(+,-,+,-),(+,-,+,+)$. Delete $d,a,b$ in that order. The continuous cut at $r$ costs two and each zero of $g$ costs one, giving $5+G+V_{dab}$. Alternatives are the pair and singleton separately, or $V(w_L)+1+V_d(w_R)+G$, using the first word on the left and deleting $d$ on the right. The latter choice counts a possible root at $r$ on the left.
* **Two rays followed by the third.** A two-ray triple computes an ordinary signed line coordinate $Q$. Relative to the third ray its contribution is $-|Q|$. Deleting its three powers costs three initially and at most two at each of at most two continuous cuts, hence $7+V_E$. For a mixed pair against a monochromatic pair on the third ray the same reasoning has just one cut, giving $4+V_E$.
* **Two mixed pairs sharing a ray.** Label them $(A,B),(A,C)$. With the two $A$ orientations positive, the two resulting orientations are compatible unless both other rays win. Only then flip the first whole pair. The choice changes only at a within-pair equality. Delete the flipped pair and allow two per equality, giving $6+V_E$. At a single equality the vanishing pair allows the incident choice, and a root on either incident branch costs at most two including the indicator. At simultaneous equality both contributions are zero. The roles of the pairs can be exchanged.

For two disjoint three-ray triples, fix all signs outside their two inner pairs. The combined expression includes $-\epsilon|a-b|-\epsilon'|a'-b'|$, with $\epsilon,\epsilon'$ the signs of the two third leaves. Delete the first pair, then the second. The first cut has a common chain from entry two and costs at most two. The second costs at most four. A simultaneous cut costs at most four. The bound is consequently $10+V_E$. For each fixed outside word separately one may instead split by either pair, comparing the allowed singletons and ordinary pair bounds. The third leaf of the pair being tested must be normalized positively for its parity test.

**Finite check.** The routine in **trees.cpp** enumerates all 232,947 unordered, ray-labelled binary trees with nine leaves. It stores sets of the six signed labels as bit masks. For each tree it computes the retained words modulo reversal of all signs. For each power order up to reversal of the exponents, its raw score is the sum over consecutive positions of the number of retained words differing at those positions. The code skips scores of at most 116 and tries the valid local partitions on every larger score. Seven normalized folds, six labelled copies each, are sent to the separate check below. All 18,910,359 larger raw scores outside those folds pass the local tests.

For at most eight leaves **sparse.py** enumerates all smaller trees. The maximum numbers of retained words for two through eight leaves are $1,2,3,5,8,13,21$. For at most seven leaves the raw bound is already at most 78. For seven leaves, if there are 13 words, only one can have six variations, giving at most 66. With eight leaves it groups the words by the local tests and bounds the edge sum by a maximum spanning tree. After erasures, between two surviving positions the sign comparison may flip, so either the number of unequal signs or its complement is allowed. The remaining 18 trees are checked over all orders. The maximum is 77. One leaf has no positive zero.

## 4. Opposite signed tails in a fold

For the remaining folds the first five rays are $A,B,C,A,X$, with $X=B$ or $C$. A tail $T$ is a signed sum of $f,g_0,h,i$, where $g_0$ is the seventh monomial, distinct from the function $g=c+a-b$. The common five-sign prefixes of a matched block are

$$
(-,+,+,-,+),\qquad (+,-,+,-,+),\qquad (+,-,+,+,-).
$$

The side with tail $-T$ has just these. The side with $T$ additionally has the first two prefixes with the fifth sign reversed for $X=B$, or the third with its fifth sign reversed for $X=C$. The code verifies the sets before using them.

Write $\rho=1$ on $I$ and $-1$ elsewhere. Start with the two equations

$$
F_\pm=z+\rho(d-e)\pm T .
$$

For $X=B$ change the fifth sign in $F_+$ to negative where $D>0$. For $X=C$ change it to positive on $I$ where $g+d<0$. To verify these choices, outside $I$ the fourth output is $+C$ for $D>0$ and $-A$ for $D<0$. Inside $I$ the fourth output is $-B$ or $+A$ according as $g+d$ is negative or positive. Compatibility with the fifth ray gives the stated signs. Extending $F_-$ where its word is impossible only adds possible zeros. At a tie retain incident choices and allow a separate root if needed.

For $X=C$ the extra switches lie at zeros of $g+d$, so allow $H=2$. For $X=B$ let $H$ bound the distinct zeros of $D$. The two pieces are $h_L=c-a+b-d$ and $h_R=c+a-b-d$. Use their summed variations and the following bounds, taking the smaller.

| Exponent condition | $H$ |
|---|---:|
| $p_c<p_b$ | 5 |
| $p_b<p_c<p_d$ | 4 |
| $p_b<p_c$ and $p_d<p_c$ | 3 |

The four-term words cannot both alternate, proving the first bound. In the second case their variations sum to five but the unused end of $h_L$ is negative and the unused start of $h_R$ positive. Their values agree at $r$, so one zero is unused or a shared zero counted twice. In the third case a left zero requires $c>d$ and $(c/a)(1-d/c)+b/a=1$. This expression increases strictly there. For $p_d>p_a$ the right word has at most two variations. For $p_d<p_a$ the two ordered words are $--++$ and $-+-+$, and the unused-end argument gives three. If $p_c<p_d<p_a<p_b$, use three as well. The left word has two variations and $(c-d)/a$ decreases where positive on the right, whereas $b/a-1$ increases.

The fold $ABCABACBA$ also has groups with precisely the prefixes $(\sigma,-\sigma,+,-,\tau)$. The signed equation is $D+T+e$ for $D<0$ and $D+T-e$ for $D>0$. Extending the equation over $I$ is harmless because its fourth sign would there have to be positive. Deleting $e,a,b$ gives $5+H+V_{eab}$. A coincident switch at $r$ uses one unit from $H$ beyond the continuous cost.

### Two simultaneous switches

For a matched block use $e,d,a,b$ as operators in each chain. At a simple zero of $g$ the first two entries can change. The remaining entries are common across the cut within each chain. The two first signs $s,t$ become $-t,-s$ because their values are interchanged and negated. The second entries jump by the same nonzero amount, so opposite strict sign transitions are impossible. If $s=t$, each three-entry list changes variation by at most one upwards. If $s=-t$, an increase of two in each would require opposite second-sign transitions. Hence the total increase is at most two.

If an interchanged pair of first values vanishes, set its left sign equal to the left second sign and set its right partner to the opposite. This removes one left variation without decreasing the right one and pays for a cut root. A double zero of $g$ can contribute only an isolated radius. The extra switch in $e$ affects just the first entry and costs one. At $r$ match the first signs and allow four per chain. If an $e$ switch also occurs there, reserve one from $H$. Changing one first sign costs at most that unit. If one branch vanishes, matching it to the other cannot decrease the estimated jump, leaving the unit for a root. An isolated choice also costs at most one.

Write $J_\pm=L_bL_aL_dL_e(c\pm T)$. The basic block bound is

$$
16+2G+H+V(J_+)+V(J_-).
$$

An unmatched group uses the singleton, pair or triple calculation. Write $J_{\rm sum}$ for the sum of the basic bounds with pair parity, before any further savings.

### Restarting at the first crossing

A chain's allowance $8+V(J_\pm)$ can alternatively be replaced by $L_\pm+R_\pm$. Keep $2G+H$ outside these terms. On the left $L_-=V(c-a+b-d+e-T)$, and $L_+=1+V_e(c-a+b-d+e+T)$ for $X=B$. For $X=C$ use the ordinary variation without deleting $e$ on the left. On the right use

$$
R_\pm=2+V_{ed}(c+a-b-d+e\pm T).
$$

Indeed $e$ removes the extra first-entry switches and $e,d$ together retain the simultaneous bound at zeros of $g$. The left and right terminal polynomials can now be counted independently. At $r$ assign a continuous endpoint to the left, or reserve the coincident switch unit described above. Decisions for the two chains can differ since the first two right operators are unchanged. The program also tries separating by the fifth sign, and the initial-variation discounts from Section 2 where the initial branch is known.

## 5. Shared inequalities at the first crossing

Normalize $r=1$ by rescaling the argument and divide by $a(1)=b(1)$, so both become one at the crossing. Write $x=c(1)$, $y=d(1)$, $s=p_b-p_a$, $q=p_c-p_b$ and

$$
P_j=(p_j-p_d)(p_j-p_e),\qquad M=|P_b-P_a|.
$$

In this section $F_j$ again denotes a chain entry. A matched chain can gain four variations at $r$ only with adjusted one-sided signs

$$
(+,+,+,+,+)\quad\longrightarrow\quad (+,-,+,-,+).
$$

The opposite pattern would require an upward jump in $F_1$, whose actual jump is $-2s$. If this gain is impossible, matching the two ends leaves an even increase of at most two. Swapping the last two operators leaves all other cut bounds unchanged.

**A four-unit deduction.** If $P_b<0$, the jump in $F_3$ with $a$ deleted third is $-2sP_b>0$. Neither chain can gain four. Use $b$ third for $P_a<0$. If both are positive but $P_c<0$, suppose one chain does gain four. Its $F_2$ is nonnegative on both sides. The sum with the opposite chain's $F_2$ on the opposite side is $2P_c x<0$. Hence the other chain has strictly negative $F_2$ on both sides. In that chain $F_1$ and $F_3$ jump downwards. Neither the first two comparisons nor the last two can increase in variation. With opposite endpoint signs a two-comparison list has variation one, and with two negative endpoints a downward middle transition cannot increase it. Thus the combined gain is at most four even in this case.

**A two-unit deduction.** Suppose all three products are positive. Full gain in both chains and both operator orders requires

$$
P_c x\ge M,\qquad |s+q|P_c x\le sP_b,\qquad |q|P_c x\le sP_a.
$$

The second entries after deletion of $e,d$ have the four values $P_cx\pm(P_b-P_a)\pm(L_dL_eT)(1)$. The third entries in the two orders, after averaging the tails, have centres $(s+q)P_cx$ and $qP_cx$ and half-widths $sP_b$ and $sP_a$. The sign pattern requires the two sides of each to straddle zero. Thus failure of $|s+q|M\le sP_b$ or $|q|M\le sP_a$ saves two.

For $q>0$, two distinct zeros of $g$ require $x=u^{-q}(1-u^{-s})$ at two distinct $u>1$. The maximum occurs at $u^s=(s+q)/q$. Therefore a necessary test to avoid losing at least two is

$$
 M^s(s+q)^{s+q}\le P_c^s s^s q^q.
$$

When this fails, either the crossing already loses two, or the allowance for $g$ loses at least two. A double root costs only one of the four units. Also, adding the two right $F_1$ inequalities gives

$$
(p_c-p_e)x-(p_d-p_e)y\le s. \tag{1}
$$

### Finite screen and remaining cases

The program **folds.py** evaluates all $9!/2=181440$ orders per fold. For each block it takes the minimum of valid whole bounds. In particular it does not subtract a deduction from an unrelated smaller bound. The peaks below are intermediate estimates.

| Normalized fold | Retained words | Peak estimate | Orders above 116 |
|---|---:|---:|---:|
| ABCABCABA | 29 | 105 | 0 |
| ABCABACBA | 31 | 107 | 0 |
| ABCABCACB | 31 | 113 | 0 |
| ABCABCBAC | 30 | 114 | 0 |
| ABCACBACB | 29 | 115 | 0 |
| ABCACBCAB | 27 | 111 | 0 |
| ABCABCABC | 34 | 122 | 399 |

The last column in **orders.csv** partitions those 399 cyclic orders. Power strings always list exponents in fold order, with leading zeros significant. There are three matched blocks in this fold.

**Low powers for $d,e$ (34 orders and an earlier screen).** The following checks use the first five powers only. In each block, failure of the preceding full-gain conditions saves two. Otherwise the following arguments save at least two through $H$ or the $g$ allowance. The same argument for 67812 and 67821 is used inside the initial screen.

* For 56710, 67801, 67802, 67810, 67812, 67820 and 67821 the first three powers are consecutive. Two distinct zeros of $g$ imply $x<1/4$. Substitution of $x\ge M/P_c$ in (1) excludes 67801, 67802 and 67812. For the others it gives $y\ge 2/3,5/7,5/12,2/3$ in the order 56710, 67810, 67820, 67821. Thus $c<d$ up to one. For $u>1$ divide $D$ by $u^{p_d}$ to obtain $u^m(1-u+xu^2)-y$, with $m=4$ or $5$. Before the first quadratic zero this product before subtracting $y$ is at most $u^m(2-u)^2/4$. For $m=4$ its maximum on $[1,2]$ is $256/729<5/12$. For $m=5$ it is $(10/7)^5(2/7)^2<5/7$. Between the zeros the product is nonpositive and after the second it increases strictly to infinity. This leaves exactly one cut, reducing the allowance from three to one.
* For 67512 and 78501 the lower bound on $x$ contradicts (1) with $y>0$. For 56410 and 67521 the inequalities give $x\le5/6$ and $y\ge7/3$. For 67510 and 78510 they give $x\le3/4$ and $y\ge2$. In each case $D<0$ up to one. To the right, $D/u^{p_d}$ is bounded above respectively by $u^3(5/6-u(u-1))-2$ or $u^4(3/4-u(u-1))-2$. Both are strictly negative. For the first, negate and expand at $u=1+v$ to obtain $7/6-3v/2+3v^2/2$ plus nonnegative higher terms. For the second the negative has initial terms $5/4-2v+v^2/2+7v^3$ and nonnegative higher terms. Use $v\le1/2$ and $v\ge1/2$ separately. Thus there is no required cut.

For these 34 orders $J_{\rm sum}\le122$. Saving two per block suffices.

**Low power for $c$ (17 orders).** Here $p_c<p_a<p_b<\min(p_d,p_e)$. The ordered left and right words of $D$ are $+-+-$ and $++--$. If $D(1)>0$, at most two left zeros and one right zero are used. Otherwise $c\le d$ from one onward and there are at most three zeros including the crossing. Reduce the basic five cuts to three in every block.

## 6. Discarding zeros that the tree cannot use

The cyclic fold has matched tails

$$
T_0=f-g_0+h+i,\quad T_1=f-g_0+h-i,\quad T_2=f-g_0-h+i .
$$

For $\eta=\pm1$ write $U_\eta=f+g_0-h+\eta i$ and $S_\eta=f-g_0+h-\eta i$. On the left of the crossing the unmatched pair, unmatched triple and one matched minus chain have respective equations

$$
P_\eta=D+e-U_\eta,\quad Q_\eta=D-e+U_\eta,\quad R_\eta=D+e-S_\eta .
$$

The first two require respectively $D\le0$ and $D\ge0$, by compatibility with the fifth leaf on $B$. Where $D<0$, both $P_\eta,R_\eta$ use a negative sixth sign, requiring $D+e\ge0$. With $W=D+e-f$ the next leaf on $A$ requires $W\ge0$ for $P_\eta$ and $W\le0$ for $R_\eta$.

If two continuous equations start with $X<0<Y$ and their respective assignments require $X+Y\le0$ and $X+Y\ge0$, the first zero of either is unusable or counted twice. Indeed at that zero the other equation still has its initial sign, unless both vanish.

Suppose $D<0$ near zero, has a unique left zero $\ell$ and $D(1)>0$. The cases using the following deductions have a constant term in the tail and the plain pair bound has received no parity discount. The code checks these facts about the words and exponents.

1. If $U_\eta$ starts positive, use $P_\eta,Q_\eta$ on $(0,1)$ with sum $2D$. A zero costs at least one unused occurrence. Without a zero, $P_\eta(1)\le0$. Equality lowers the pair cut cost by one. A negative value precludes an increase of two since the middle sign would have to jump upwards.
2. Otherwise $R_\eta<0<P_\eta$ initially. On $(0,\ell)$ their sum is $2W$, giving the same saving if either vanishes. Otherwise $R_\eta(\ell)\le0$. The corresponding plus equation switches from $2e(\ell)-R_\eta(\ell)$ to $-R_\eta(\ell)$. If both are positive the switch costs zero. If $R_\eta(\ell)=0$ then assignment to the plus equation wastes the ordinary minus zero. Without such assignment the right first comparison is equal and the cut costs at most zero.
3. For every further matched tail $T$ that starts negative, the chains before $\ell$ are $Z+T,Z-T$ with $Z=D+e$. Their assignments require $Z\le0$ and $Z\ge0$ respectively by the sixth leaf on $C$. Either a zero is wasted or the plus value reaches $\ell$ nonpositive and decreases by $2e$. It then costs zero at this switch. A zero left value there is unusable because when $D=0$ the fifth output is $+B$, incompatible with $+C$ in that word.

The code checks disjointness. The two choices of $\eta$ use different pairs and partners. A partner in step 2 has initially positive $S_\eta$, so it never occurs in step 3. The resulting deduction is two plus the number of negative initial matched tails. In order 478563210, $Q_-$ is unused by step 2. Its separate local bound saves a further unit.

**High powers for $d,e$ (132 orders).** Here $p_a<p_b<p_c<\min(p_d,p_e)$, $J_{\rm sum}\le124$ and the two-unit block test applies. If $g$ has fewer than two simple crossings, its allowance saves at least three per block. Otherwise the two-unit loss is at $r$. If $D(1)\le0$ there are no right zeros after one and at most two left zeros including one. If $D(1)>0$ the signs $-++-$ imply a unique left zero. The disjoint deductions just proved save at least two more, independently of the loss at $r$.

## 7. The final 216 orders

These orders have $p_a<\min(p_d,p_e)<\max(p_d,p_e)<p_b$ and $p_a<p_c$. The basic total is at most 122. Where $p_c<p_b$ it is 120 and the separate variation test gives four cuts in place of five, giving an adjusted total of 117. The following arguments start from that adjusted total or the basic total as applicable.

### When $D(1)\le0$

For $p_c<p_b$, if $p_c<p_d$ there are no later right zeros and at most three left zeros. If $p_d<p_c$, the ordered left signs are $--++$ so no zero occurs strictly before one. There are at most three right zeros including one. Three cuts replace five and the basic total falls to at most 114.

For $p_c>p_b$, the ordered left signs are $--++$ and the right signs $+--+$. If $D(1)<0$ there is no left zero and at least one right polynomial zero was already passed, leaving at most one. At $D(1)=0$ at most one more right zero is possible. If there is no later zero the same bound holds. If there is one, the two right zeros are simple and $D$ is negative immediately on both sides of one. Thus the plus formula uses $+e$ on both sides, with a possible isolated $-e$ choice at one. An extra root from this choice requires $T(1)=e(1)$, forcing the continuous minus chain to vanish there. Its cost is then at most three since the first comparison drops from unequal to equal, even allowing the indicator. This pays for the isolated choice. If no isolated root is used the switch unit at one is unnecessary. The effective extra cost is at most one per block in every case, saving six altogether.

### When $D(1)>0$

If $p_a=0$ use the independent local bounds on the unmatched groups. Otherwise the checker verifies $p_d<p_c$. Here $D$ has a unique left zero by $--++$, so Section 6 applies. These deductions suffice for 111 orders. There are 105 remaining orders.

Call a block **active** if the following weak sign inequalities hold in both chains and for both choices of the last two operators. This term only describes an inequality test at one. For each $\tau=\pm1$, use the left polynomial with signs $(-,+,+,-,-\tau)$ followed by $\tau T$, and the right polynomial with the first two signs reversed. At one impose

$$
F_0\ge0,\quad F_{1,L}\ge0\ge F_{1,R},\quad
F_{2,L},F_{2,R}\ge0,\quad F_{3,L}\ge0\ge F_{3,R}.
$$

The first value is common because $a=b$ there. The operators are $e,d$ followed by either $a$ or $b$. Failure in a block saves two by Section 5. There is no presumption that different blocks have independent weights.

For a proposed set of active blocks, combine these homogeneous linear inequalities with nonnegativity of the eight coordinates $(a=b,c,d,e,f,g_0,h,i)$ at one and $c-d\ge0$. Only necessary conditions are used. The cases that remain above 116 after charging two for each inactive block require **195 sets of inequalities across the 105 orders**.

### A rational test on an entire interval

For a minus chain use $P=c-a+b-d+e-T$ throughout the left interval. For a plus chain start with $P=c-a+b-d+e+T$ and require the first deletion to be $e$ so later entries are independent of the extra switches. Choose $k$ distinct letters with $1\le k\le3$. The program records the set of deletions, which commute. In the plus case move $e$ to the front.

Write the resulting polynomial in increasing powers as $\sum_j v_j t^j$, orienting the leading nonzero coefficient at zero positively. If all cumulative sums $S_j=\sum_{l\le j} v_l$ are nonnegative, then for $0<t<1$,

$$
\sum_{j=0}^{8}v_jt^j=(1-t)\sum_{j=0}^{7}S_jt^j+S_8t^8>0 .
$$

Strictness follows from the first surviving coefficient and positive weights. Every required cumulative sum is a linear form in the same eight magnitudes. It suffices to check just the decreases, omitting forms already componentwise nonnegative. The file **certificates.json** supplies for every remaining target vector $b$ a positive integer $D_0$ and nonnegative integer multipliers $m_l$ for the constraint rows $A_l$, with

$$
D_0 b=\sum_l m_l A_l .
$$

The verifier reconstructs the rows and checks all eight coordinates of each of the 448 identities. Numerical optimization is used only to find candidates when regenerating the file.

The variation bound on $(0,1]$ now costs at most $k$ plus the applicable switches on that interval. The terminal polynomial has no open-interval zero. A first-entry zero at one is covered by the final unequal comparison. Restart on $(1,\infty)$ with the original four operators, retaining their terminal variation and simultaneous-switch bound. This saves $4-k$ from that active chain. Use inactive blocks only for the two-unit crossing deduction. The Section 6 savings still apply. They concern unused zeros among the occurrences counted on the left, the first-entry switch at $\ell$ retained after deleting $e$, or separate unmatched groups. If the terminal polynomial is already reached at entry one, its strict sign inside the interval still gives the same first-comparison argument.

For each tested set the verifier requires

$$
J_{\rm adjusted}
-\text{separate deductions}
-2(3-\#\text{ active blocks})
-\sum_{\text{certified active chains}}(4-k)\le116 .
$$

This completes the proposed upper bound. The active sets are exhaustive and all cone identities have integer checks. No assumption of simple roots is made in the upper calculation.

### Worked certificate

Take the power order $(1,4,8,3,2,0,5,6,7)$. The unadjusted total is 122, and the constant term at $f$ gives two disjoint unmatched deductions. In the case where all three blocks are active, the certificate **148320567_012** uses just $L_b$ for the minus chains of $T_0$ and $T_1$. Their left counts are at most one each. This saves three per chain. The resulting estimate for that case is $122-2-3-3=114$. With exactly two active blocks the verifier tests the three possible choices separately. With one or zero active blocks the crossing loss alone supplies at least four in addition to the unmatched deductions.

For clarity, the subscripts in a certificate key refer to the active tails, numbered from zero. The six slots of the record are the three minus chains followed by the three plus chains. An empty slot uses no restart certificate. A deletion index is a zero-based position in the letter list $a,b,c,d,e,f,g_0,h,i$.

## 8. Reproduction and limits

The companion archive **Pleccative_B8_Verification.zip** contains this note, source files, saved results and certificates. Extract it and run the following in the extracted folder with Python 3.10 or newer, NumPy and a C++17 compiler with OpenMP.

~~~sh
python -B check.py
~~~

With a compiler lacking OpenMP use the option **--serial**. By default the command uses **g++** and up to four threads for tree enumeration. The environment variables **CXX** and **OMP_NUM_THREADS** select the compiler and thread count. Do not disable Python assertions. For just the example run **python -B verify_fold.py**, which uses the standard library alone.

* **verification.txt** records the combined run. **roots.csv** uses the two endpoints $m2^s,(m+1)2^s$ for each row.
* **sparse.py** and **trees.cpp** cover the smaller supports and the nine-leaf screen respectively. The first column of the main C++ table is the number of retained words. The unresolved column must be zero.
* **folds.py** reconstructs the seven fold calculations and checks the rows of **orders.csv**. The exponent string should be imported as text. **caps.py** checks **certificates.json**. Rebuilding the multipliers is optional and requires SciPy. The command **python -B folds.py --generate** rewrites the two certificate files, so use a separate copy for this experiment. Different linear optimizers can give different valid multipliers.
* **hunt.cpp** is an independent exploratory search. It never enters the proof. Its floating-point scan uses a finite subdivision budget and may miss very close roots or tangencies. Rays at sampled points give candidate changes. With fewer than nine terms, the program also scores possible one-sided extensions using the crossing rule in Section 1. A projected score is not a verified root count.

To repeat the exploratory run on a system with GCC and OpenMP, run

~~~sh
g++ -O3 -std=c++17 -fopenmp hunt.cpp -o hunt
./hunt 48000
~~~

The saved **exploration.txt** groups the 18 tasks by mode and term count. Each has 48,000 trials, for a total of 864,000, including the initial shorter run's random sequences. Of these, 144,000 are nine-term cases. The other cases use four through eight terms. The modes are cyclic ascending folds, shuffled folds with occasional ray changes, and random binary trees with shuffled powers. Weights are recorded as natural logarithms in ascending exponent order. The best projected score was 87. No sampled case supplied an 88-root candidate. This has no bearing on the validity of the upper bound, and it gives no probability estimate for a counterexample.

### What remains

A proof of equality must cover the 29 integers from 88 through 116, or one exactly verified example at 88 or higher would disprove equality. The present method still charges many signed equations that cannot be used at the same radii. A concrete next calculation would impose membership in the correct output ray at successive zeros of $D$ as well as at $r$, then produce checkable inequalities for the intervening intervals. Any further numerical search should retain rational brackets and the full tree of every promising candidate. The strict failure of weak dominance in Section 1 gives a test case for any proposed general argument.
