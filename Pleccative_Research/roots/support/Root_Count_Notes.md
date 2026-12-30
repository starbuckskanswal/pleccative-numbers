# Working notes on the 87-root conjecture

Sarthak Kanswal · 28 December 2026

These notes record a separate investigation. The main manuscript and its source archive have not been changed. The arguments are research results for review. The programs certify finite statements and examples. They do not formally verify the analytic proofs.

## Results and scope

Fix one input ray. Each nonzero term is a ray label and a positive length $a_j(t)=w_jt^j$ with $t>0$. A full binary tree combines lengths by adding on equal rays and cancelling on unequal rays, leaving any excess on the winning ray. A tie between different rays gives zero. This is the community's three-ray cancellation model. The labels include the effect of the input ray. Count distinct radii of zero for one tree, with at most one leaf per power.

| Class | Bound on the number of roots |
|---|---:|
| All powers from 0 to $d$ with $d\ge1$, weak dominance, any order and tree | $F_{d+3}-2$, sharp over this class |
| Degree eight, weak dominance, tree other than a fold | 84 |
| Degree eight, all consecutive coefficient ratios $w_j^2/(w_{j-1}w_{j+1})$ in $[4.1,4.3]$ | 84 |
| At most eight nonzero terms, arbitrary distinct nonnegative integer powers and weights | 77 |
| Unrestricted binary octics | $87\le B_8\le119$ from the main manuscript |

Here $F_0=0,F_1=1$ and $F_{k+2}=F_{k+1}+F_k$. Weak dominance means that each monomial is at least the sum of all others at some positive argument. The term “fold” includes exchanges of the two children at any node. The maximum in the first row is over the allowed coefficients, labels, trees and orders. It is not the value of every polynomial in the class.

The main difference from the increasing-order argument is that an entire subtree away from the active pair can now switch its output ray. A history records only the signs used to add its length. A single history still costs at most one root under the hypotheses below.

## 1. When two terms control a root

Use a cover of the possible roots by successive intervals indexed by adjacent powers $j,j+1$. At shared endpoints use either interval for an actual root, counting each radius only once. In an interval put $A=a_j$, $B=a_{j+1}$ and $M=\sum_{i\ne j,j+1}a_i$. The following two facts suffice.

1. At any tree root, $\max(A,B)>M$.
2. Every signed polynomial $\sum_i\epsilon_i a_i$, with signs $\pm1$ and $\epsilon_j=+1,\epsilon_{j+1}=-1$, crosses from positive to negative at each interior zero. A zero at the left endpoint is negative immediately inside the interval and a zero at the right endpoint is positive immediately inside.

**Why a continuous choice of polynomials has at most one zero.** Any continuous function that equals one of this finite family at each point inherits the crossing condition. Near a zero, polynomials that do not vanish there are separated from zero. Every remaining polynomial has the same prescribed signs on the two sides. The zeros are finite because the powers are distinct. Two consecutive zeros are impossible, including the one-sided endpoint cases.

**Why the two active rays survive.** Let $J$ be the lowest common ancestor of the two active leaves. Assume first $A\ge B$. Since $A>M$, the leaf of length $A$ cannot lose or tie before reaching $J$. The leaf of length $B$ cannot lose or tie either. After its first such event the length of that whole subtree would be at most the sum of the other lengths in it. The remaining mass outside $A$ would then be insufficient to cancel $A$. Finally, if both active rays agreed at $J$, the resulting length would exceed the mass still outside $J$. The proof is symmetric when $B>A$.

Write $P,Q$ for the distinct rays of $A,B$. For a subtree output $Y$, let $\phi_P(Y)$ be its length on ray $P$, the negative of its length on other rays, and zero at the origin. This is continuous in the tripod metric. Each binary operation is continuous, including at ties. A global expression for the signed value at $J$ valid at every potential root is

$$
D=A-B+\sum_{Y\text{ along the } A\text{ path}}\phi_P(Y)
        -\sum_{Y\text{ along the } B\text{ path}}\phi_Q(Y).
$$

The paths here stop below $J$ and sum over the off-path siblings. A positive value represents $P$ and a negative value represents $Q$. Away from candidate roots this expression need not describe the true tree. It is continuous and always equal to a signed polynomial from the prescribed family. Each subtree length has such a signed representation by recursive addition or subtraction, including when it vanishes.

### The sign choice above the meeting point

For a current ordered pair $(P,Q)$, a sibling on ray $R$ of length $u$ gives the following possible updates.

| Added term | New ordered pair | Allowed when |
|---|---|---|
| $+u$ | $(R,Q)$ | $R\ne Q$ |
| $-u$ | $(P,R)$ | $R\ne P$ |

If $R$ is the third ray, the first line applies to a nonpositive current value and the second to a nonnegative one. Retaining both is safe. At zero sibling length choose any compatible continuation. A singleton sibling has one fixed ray. For a larger sibling allow all three rays, even if only one can actually occur.

A sign history is a string of these additions and subtractions. All ray choices producing the same string use the same continuous function $D+\sum\pm |Y|$, with the original two coefficients still $+1,-1$. Thus each history accounts for at most one radius by fact 2. Keeping a set of possible ray pairs per history avoids counting the same function several times.

## 2. Bounding the histories over an arbitrary tree

An internal node has a path of siblings above it. Code a singleton by a fixed ray and any other sibling by a star. Let $U$ be the largest number of sign histories starting from a known ordered pair, maximizing over fixed ray choices and allowing all rays at a star.

For a run of $k$ fixed rays, count known pairs by their missing ray. Starting at $(1,0,0)$ up to permutation, a step on ray $r$ sends $v_r$ to zero and each other count to $v_i+v_r$. The two largest counts after $k$ steps are at most $F_{k+1},F_k$. Choosing the largest missing-ray count at each step attains these bounds. Hence $U=F_{k+2}$ on a path of $k$ singletons.

### From the gaps to the internal nodes

The capacity $U$ cannot decrease when a step is prepended to a path. Choose the initial positive ray as that step's ray and keep the positive branch. This preserves the original ordered pair. Thus a descendant has at least its ancestor's capacity.

Join leaves by edges in increasing exponent order. Under a subtree with $m$ leaves these edges induce a forest with at most $m-1$ edges, exactly the number of internal nodes there. An edge lies in the subtree precisely when its lowest common ancestor does. Charge each edge its ancestor's capacity. Decompose each capacity into the root capacity and the nonnegative increments on the path down to that node. Summing the forest inequalities for these increments bounds the total by the sum of capacities over the internal nodes, once each.

### A weighted count for mixed siblings

For a history retain a known pair (state K), one known coordinate with the other free to be either distinct ray (state P), or all distinct pairs (state U). Enlarging the possible set is allowed. Give the states weights $1,7/6,4/3$, respectively. In this paragraph the letter U names a state, distinct from the capacity above. The following transitions are upper estimates on the states of the two successor signs.

| Starting state | One star | One fixed ray |
|---|---|---|
| K | two P | one or two K, by the pair rule |
| P | one P and one U | one P if the ray matches the known coordinate, otherwise two K with different missing rays |
| U | two U | two P |

For example, if the first coordinate is known and the fixed incoming ray differs from it, updating that coordinate forces the old second coordinate to be the third ray. Updating the second gives a known pair too. This verifies the less immediate entry in the table.

Let $G(T)$ be the sum over internal nodes of the maximum terminal weighted counts for their paths, always starting in K. This dominates the unweighted capacity sum. Fixed choices may be optimized separately for each path, but at a given step of one path its fixed ray is common to all sign histories.

A run of $k\ge1$ fixed rays starting from P costs at most $F_{k+2}$. Until a mismatch there is just one P. A mismatch produces the two different missing rays of a first Fibonacci split. If no mismatch occurs the terminal weight is $7/6$. From U the same run costs at most $7/3$ for $k=1$ and $2F_{k+1}$ for $k\ge2$, by the first fixed step. These bounds hold for any common sequence of fixed rays.

Appending one star and then $k$ fixed steps therefore multiplies an incoming weighted total by at most

$$
m_0=7/3,\qquad m_k=2F_{k+2}\quad(k\ge1).
$$

For $k=0$ compare the three rows of the star column to their incoming weights. For $k=1$ the three outgoing bounds are $4,13/3,14/3$. For $k\ge2$ put $f=F_{k+2}$. A P costs at most $f$ after the fixed run and a U at most $2F_{k+1}\le4f/3$. The three outgoing bounds are $2f,7f/3,8f/3$. Division by the initial weights gives the stated multiplier.

### The induction

Let $C(n)=F_{n+2}-2$ for $n$ leaves. A fold has capacity sum $C(n)$. Otherwise remove the $k$ singleton siblings at the top until reaching a node with two children of sizes $a,b\ge2$. The top $k+1$ nodes contribute $F_{k+4}-2$. Paths from inside either child acquire one star and $k$ fixed steps. Induction gives

$$
G(T)\le F_{k+4}-2 + m_k\{C(a)+C(b)\}.
$$

Put $s=a+b$. The successive differences of Fibonacci numbers give $C(a)+C(b)\le C(2)+C(s-2)=F_s-1$. Also $2m_k\le F_{k+5}$. This last inequality is strict for $k=0$ and $k\ge2$. For $k\ge1$ the difference $F_{k+5}-4F_{k+2}$ is $F_{k-1}$. Finally

$$
2(F_{s+k+2}-F_{k+4})\ge F_{k+5}(F_s-1).
$$

At $s=4$ equality holds. On increasing $s$ by one the left side minus the right side increases by $F_{k+2}F_{s-4}$, by the Fibonacci recurrence. Thus $G(T)\le C(n)$ with $n=s+k$. For $n\ge7$ a non-fold gives strict inequality since equality would require $k=1$ and $s\le5$.

For nine leaves the sharper direct computation in **paths.py** gives 84 for non-folds over all 46 unordered unlabelled tree shapes. It uses exact sets of ordered pairs, without rounding their weights.

## 3. Weak dominance with no restriction on leaf order

Suppose every power $0,\ldots,d$ occurs, and for each $j$ there is $s_j>0$ with $a_j(s_j)\ge\sum_{i\ne j}a_i(s_j)$. Choose strict knots wherever possible. The extreme knots can always be strict. For $d\ge2$ the knots are strictly increasing by comparing adjacent monomial ratios. The case $d=1$ is immediate. Beyond the extreme knots one extreme term strictly dominates.

On $[s_j,s_{j+1}]$ put $u=B/A$, $u_0=u(s_j)$, $u_1=u(s_{j+1})$. Let $L$ be the sum below $j$ and $R$ the sum above $j+1$. Every exponent difference from the nearer active term is at least one. Consequently

$$
 L/A\le u_0(1-u_0)/u,\qquad R/A\le u^2 (u_1-1)/u_1^2\le u^2/4 .
$$

When $0<u\le1/2$ the first bound is at most $1-u$. For $1/2\le u\le1$ it is at most $1/2$. Both ranges give $L+R<A$. Reversing exponents by $t\mapsto1/t$ proves the other half. This establishes fact 1.

At a strict knot the sign of any signed polynomial is its coefficient sign there. The only possible exception at a weak knot is a word with that single sign opposed to all the others. If that word vanishes at the knot, the corresponding monomial never strictly dominates by the choice of knot. The zero is tangent, has multiplicity at least two and exhausts its two Descartes variations. In every other word with no vanishing knot, the intervals where adjacent signs differ already account for all allowed positive roots with multiplicity, so each has one simple crossing of the required orientation. The exceptional tangent word has exactly the one-sided signs in fact 2 on its two incident intervals. A knot radius is counted once.

Thus the upper bound is $F_{d+3}-2$ for arbitrary permutations and binary trees under weak dominance. For attainment one may take the increasing cyclic fold with $w_j=9^{j(d-j)}$ as in the manuscript. At $s_j=9^{2j-d}$ the competitors have relative sizes $9^{-m^2}$ at distances $m$, so their combined relative mass is at most $1/4$. Alternatively, at each higher exponent append a sufficiently small monomial on the next cyclic ray. Existing brackets with different endpoint rays persist. A bracket whose two rays differ from the new ray splits at an old zero into two such brackets. The new highest power gives one additional bracket near infinity. To see the count, track brackets by the unordered pair of endpoint rays. A split at the third ray produces the other two types, and a nonsplit preserves its type. These are exactly the missing-ray updates in Section 2. Every newly created outer bracket has the last two cyclic rays and is followed by the third, so each successive cohort contributes its Fibonacci maximum. At each finite stage the new weight can be taken small enough to preserve all prior strict knots and all nonzero endpoint rays, then the new highest degree eventually dominates.

## 4. Which octic orders reach 87 under weak dominance?

In a fold the capacities increase strictly toward the innermost pair. Equality in the forest argument forces the leaves of each nested prefix to be consecutive in exponent order. Every new leaf therefore adds a new low or high exponent. Equality for the innermost pair forces the missing-ray recurrence to use a largest entry at every step. After relabelling the rays and exchanging the first two leaves if needed the fold colours are $0,1,2,0,1,2,0,1,2$. A nonmaximal choice gives a strictly smaller total and a componentwise smaller or equal sorted vector, so it cannot catch up.

Number positions starting at zero. When position $k$ is inserted, let $i$ be the old position at the adjoining end. Their colours must differ. If a further position remains, its colour must be the third one to enable the first split. Equivalently $i\equiv k-1\pmod3$ for $k<8$, with only $i\not\equiv k\pmod3$ at the last insertion.

These tests leave **16 normalized orders**, or eight pairs under reversal of all exponents. The independent enumeration of all high-scoring orders in **paths.py** gives the same list. All 16 are realized. The certificates verify existence for particular weights and do not say that every choice of dominant weights achieves equality in a given order.

One example has exponents in fold order $(3,2,1,0,4,5,6,7,8)$ and integer weights $4^{b_i}$ in that same order, where

$$
(b_0,\ldots,b_8)=(105,105,102,96,90,72,51,27,0).
$$

All sixteen lists have consecutive ratios at least $4^3=64$ in exponent order. At the geometric mean of the two adjacent equality radii the two immediate neighbours are at most $1/8$ of the central term, and farther ratios decrease by factors of at least 64. This proves strict dominance. The file **brackets.csv** gives 87 disjoint intervals per polynomial with nonzero endpoint outputs on different rays. Continuity forces a zero in each interval. Direct integer evaluation of the endpoints suffices to verify the lower bound.

## 5. A family outside the dominance hypothesis

Assume all nine weights are positive and set

$$
 A_0=41/10,\qquad B_0=43/10,\qquad
 A_0\le q_j=\frac{w_j^2}{w_{j-1}w_{j+1}}\le B_0\qquad(1\le j\le7).
$$

No coefficient with index $2,\ldots,6$ can weakly dominate. At any argument its two nearest neighbours together have relative length at least $2/\sqrt{B_0}$, by their product. The next two together have relative length at least $2/B_0^2$. Their sum exceeds one. Nevertheless the number of distinct roots on one ray is at most **84**.

### Locating the active powers

The successive ratios $a_{i+1}/a_i$ decrease by factors $q_{i+1}>1$, so the largest and second largest lengths are adjacent. As $t$ increases their unordered pair changes at the ordered points $s_m=\sqrt{w_{m-1}/w_{m+1}}$, $1\le m\le7$. Indeed $s_{m+1}/s_m=\sqrt{q_m q_{m+1}}>1$ and the two neighbours of the largest term $a_m$ tie at $s_m$. At a tie of the two largest terms the active pair stays the same. Use the eight resulting intervals with exterior ends zero and infinity.

Normalize the largest length to one. By reflecting the indices if necessary, place the second length $v$ on the right. Write $u$ for the left neighbour, zero if absent. Then $u\le v\le1$, $u\le1/2$, and when present $uv=1/q_m$. For a neighbour of length $x$ the second length in that direction, if present, is between $x^2/B_0$ and $x^2/A_0$. Beyond the second, put

$$
 z=x/A_0^3,\qquad T(x)=\frac{x^3}{A_0^3(1-z)},\qquad
 H(x)=T(x)\left(3+\frac{z}{1-z}\right).
$$

The third length is at most $x^3/A_0^3$, and subsequent ratios are at most $z$. Thus $T$ bounds the remaining lengths and $H$ bounds their sum weighted by distance from the central index. The total excluding the largest two is at most $1/2+5/(4A_0)+T(1/2)+T(1)<1$. Fact 1 follows, and any vanishing signed polynomial has opposite signs on the two largest terms.

### A signed derivative certificate

Orient the largest sign positively and the right neighbour negatively. Write $s$ for the left sign, $d_2,e_2$ for the signed second lengths to the left and right. Missing terms are zero. Divide by the central monomial. The value and its derivative with respect to $\log t$ in this orientation are

$$
 1-v+su+d_2+e_2+E,\qquad
 -v-su-2d_2+2e_2+E'.
$$

Use $|E|\le T(u)+T(v)$ and $|E'|\le H(u)+H(v)$, omitting each side whose second term is absent. The exact calculation in **ratio.py** partitions $v\in[0,1]$ into 512 closed intervals $[l,h]$. If a left neighbour is present, enclose it in

$$
 \left[1/(B_0h),\ \min(h,1/(A_0l))\right]
$$

with the division by $l=0$ omitted. If it is absent, set $u=0$. For each allowed choice of signs and absent terms use the preceding length inequalities on this full interval. Discard a box only if the value enclosure excludes zero. Of 6,324 sign and interval boxes, 270 remain. On all of them the upper derivative bound is strictly less than $-7/50$. All endpoints, comparisons and tail bounds use rational arithmetic. No sampling of the weights is involved.

When the larger term is on the right in the original polynomial, reflection of the index direction and reversal of the overall sign cancel in the derivative at a zero. Thus the conclusion is a downward crossing whenever the lower exponent has positive sign. At $s_m$ the neighbours tie. If a zero occurred, both neighbours would have to be negative when the central sign is positive. Testing both directions then gives strictly opposite derivative requirements, a contradiction. No signed polynomial vanishes at those knots. This gives fact 2 and hence the 87 bound before any extra deductions.

### Excluding 85, 86 and 87

At the knot $s_j$ put the central sign positive. If **all available terms at distances one and two have negative sign**, the signed polynomial there is negative. Both immediate neighbours have length $1/\sqrt{q_j}>0.48$ after normalization, at least one second neighbour is present, and

$$
 1-2(0.48)-(0.48)^2/B_0+2T(1/2)<0 .
$$

This is the wrong initial sign at the left boundary of a possible crossing. With all signs reversed it is the wrong final sign at the right boundary. By continuity and the downward crossing property, a history forced to have either wrong sign cannot contribute a root. In this test unspecified signs are always left free.

Non-folds already have bound 84. In a fold let $P$ be the list of fold positions in increasing order of exponent. The gap at $P_j,P_{j+1}$ has at most $F_{10-\max(P_j,P_{j+1})}$ histories. Enumerating $P$ modulo reversal and exchange of the first pair leaves 224 orders whose sum can exceed 84. All put positions 0 and 1 next to each other. That innermost gap costs at most 34, leaving at most 53 from the rest by the capacity sum. Its two colours must differ, so normalize them to 0 and 1. Testing the $3^7$ colour continuations leaves two with more than 31 histories at that gap.

For each of the 224 orders and the two colour sequences, enumerate the exact histories in Section 1. Record the two signs at the active pair and the sign at every later sibling. Mark all other signs unknown. Of the combinations, 16 score 85, six score 86 and eight score 87. In all 30 combinations the boundary test leaves at most 84 histories. The test and its enumeration are in **paths.py**. This proves an upper bound and does not assert that 84 is attained.

## 6. Any eight terms with arbitrary positive weights

This test uses the signed orientation and grouped-equation arguments of the main manuscript. It is independent of weak dominance and the coefficient ratio interval.

For a sign word, tag each leaf with its ray and its algebraic sign. Identical tags combine to the same tag. Opposite signs on distinct rays can combine to either tag and can cancel. Other choices are forbidden. Take unions over allowed child tags. A word is retained if cancellation is possible at the root. Normalize by a common sign. A true zero has a retained word summing to zero. To see this, orient a nonzero subtree so its signed sum is its signed radius, using the tag of the actual winner. The opposite orientation is obtained by global negation. For a zero child one can use a cancelling pair's two distinct rays, choosing a ray different from the other child and orienting it oppositely as needed. This proves the assertion by induction. Count each actual root with one witness.

The program **sparse.py** enumerates unordered binary trees with three possible ray labels per leaf. For two through eight leaves it obtains $6,18,75,333,1620,8208,43188$ trees and maximum retained word counts $1,2,3,5,8,13,21$. With seven leaves or fewer the sum of variations is at most $6+6\cdot5+6\cdot4=60$, since modulo global sign only one word has six variations and only six have five. With eight leaves and at most eleven words it is at most $7+10\cdot6=67$.

### Local grouped bounds

For an exponent $p$ write $L_p=t\,d/dt-p$. It erases $t^p$ and multiplies other coefficients by their exponent difference. For a set of leaf positions $J$ let $L[J]$ be the product of their operators. Write $V$ for the variation of nonzero coefficient signs in increasing exponent order.

* For a single word $W$ use $V(W)$ by Descartes' rule.
* For a subtree $((a,b),c)$ on three different rays, normalize the sign of $c$ positively and fix all signs outside $a,b$. Two words differing on the pair combine into $S-|a-b|$, where letters denote lengths and $S$ collects the other signed terms. Split at the unique equality $a=b$. Applying the two erasing operators on each interval costs at most two zeros there by Rolle's theorem. The common terminal polynomial gives $4+V(L[\{a,b\}]S)$ in total.
* When the next leaf $d$ has the same ray as $a$, three words with common outside signs can occur, with prefixes $(-,+,+,-),(+,-,+,-),(+,-,+,+)$. Their joint cost is at most $7+V(L[\{d,a,b\}]W)$ for any one of the words. Incomplete groups are counted as pairs or singles.

For clarity, the constant seven follows by applying $L_{p_d},L_{p_a},L_{p_b}$ in order. The first expression is $S+c-|a-b|-d$ except where $b>a$ and $g=c+a-b<0$, when the sign of $d$ changes. Here $S$ collects the terms outside the four. The four entries consisting of this expression and its three successive transforms have at most three initial sign variations. On each open piece, the number of zeros of the first entry with multiplicity is bounded by the drop in sign variations plus the number of zeros of the terminal entry. This follows by applying the ordinary derivative sign rule to each consecutive pair, since $L_pF=t^{p+1}(t^{-p}F)'$. A zero of multiplicity $m$ of $F$ gives multiplicity $m-1$ of $L_pF$ and the adjacent comparison loses one variation. A zero of $L_pF$ alone can raise that variation by at most its multiplicity.

At $a=b$ the first entry is continuous and the last is common. With matching first and last signs the variation increase is even, at most two. A common terminal zero can pay for matching its signs out of its multiplicity. For a common first zero the left first comparison is unequal and the right one equal, so matching the initial signs to the left second sign frees at least one unit for that root. At either of the at most two zeros of $g$ only the first entry can change. Its cost is at most one including a possible assigned root, since a vanishing incident branch loses a first comparison on the left or has equal first comparison on the right. A tangency may add a single isolated point instead. In these switch estimates the common part of the chain can be truncated at its first shared entry. The adjacent comparison rule bounds the variation change along that part by the terminal multiplicity minus the multiplicity of this first shared entry, which pays for matching its two signs. Thus the total fixed charge is at most $3+2+2=7$.

### Finite enumeration

For each permitted grouping, collect the representatives that erase the same set $J$. For the remaining positions $i,j$ let $E_{ij}$ count representatives with different signs there. If a group has $m$ representatives, their combined variation along the surviving powers sums $E_{ij}$ on consecutive positions, replaced by $m-E_{ij}$ if an odd number of erased powers lie in between. Each such power reverses exactly one sign in the comparison. The fixed charges are added separately.

For a fast upper bound when $J$ is nonempty, use edge weight $\max(E_{ij},m-E_{ij})$. When $J$ is empty use $E_{ij}$. The maximum spanning tree bounds every path. Take the best valid grouping, including the ungrouped one. Only 18 coloured trees exceed 76 on this preliminary test. On each, enumerate all $8!/2=20160$ exponent orders up to reversal and use the true parity on each edge.

| Retained words | Trees needing this last test | Largest resulting estimate |
|---:|---:|---:|
| 18 | 6 | 71 |
| 19 | 6 | 73 |
| 21 | 6 | 77 |

Thus eight or fewer terms give at most 77 roots. Gaps between the powers do not affect any of the comparisons in this argument.

## 7. Reproduction and open cases

Extract the accompanying archive and run the following in its directory with a standard Python 3.10 or later interpreter and assertions enabled.

~~~shell
python -B check.py
~~~

The four modules are **paths.py**, **ratio.py**, **sparse.py** and **examples.py**. The file **verification.txt** contains the expected output. The last module reads **weights.csv** and **brackets.csv**. The columns $p_i,b_i$ specify the term of fold position $i$ as $4^{b_i}t^{p_i}$ on ray $i\bmod3$. The order string gives positions in increasing exponent order and must retain leading zeros. Each bracket endpoint is the integer in its numerator column multiplied by two raised to its signed shift column. Use exact integers. Spreadsheet imports may lose digits. The optional command below rebuilds both CSV files in place and rechecks them.

~~~shell
python -B examples.py --write
~~~

A counterexample to $B_8=87$ must have all nine terms and at least one index whose monomial never even ties the sum of all others. Its seven ratios cannot all belong to $[4.1,4.3]$. Outside the proved regimes, the signed equations may have roots with conflicting crossing directions in a single interval. Extending the sign-history count to that situation is the outstanding step. None of these tests lowers the unrestricted upper bound of 119.
