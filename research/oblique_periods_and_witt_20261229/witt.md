# A sharp 11D bound with just 36 prescribed sites every two units

Normalize the minimum distance to two. Use the horizontal torus $(\mathbb R/2\mathbb Z)^{10}$ and a real height coordinate. Each point represents a full horizontal coset. At every odd height keep the 36 words $O$ below. **Allow an independent permutation of the coordinates and an independent global bit complement at each of these heights.** All other sites may have arbitrary real positions and heights. There is no assumed vertical period. The two horizontal poles $0,\mathbf1$ are common to all levels.

**Theorem.** The upper center density is at most $577/16384$. The [four- and eight-level constructions](switches.md) attain it. In any vertically periodic equality case, the sizes of the even-level matchings and the run lengths obey the rule in that construction. This last assertion concerns the discrete choices and does not specify all the continuous offsets.

The earlier [71-site slab theorem](../witt_slabs_and_glides_20261229/SLABS.md) allows additions with no horizontal periods. Here horizontal periodicity permits a different tradeoff. We remove all the even rows from the hypotheses, including their 30 Witt words and all five matching words. The proof uses the earlier axial propagation estimates, with a different treatment of lateral motion.

## Frame and unit strips

Use [the cyclic Witt construction](../witt11_phase_slip_20261127/README.md) implemented in [frame.py](frame.py). Take the zero mask and the eleven cyclic shifts on bits $0,\ldots,10$ of the mask supported on $0,1,3,4,5,9$. Take all pairwise XORs of distinct masks and also their complements in twelve bits. Keep words with bit 11 zero. Split on bit 10 and project to the low ten bits. Bit 10 zero gives $Q$, 30 words of weight six. Bit 10 one gives $O$, 36 words of weight five. The supports of $\mathbf1\oplus Q$ are the tetrads $\mathcal T$ of a Steiner $S(3,4,10)$.

A slab centered at an even height consists of the two closed unit strips up to the neighboring odd heights. Write $y\in[0,1]$ for absolute height relative to its even plane. For a point in either strip, separation from the bounding odd row requires squared horizontal distance at least
\[
  4-(1-y)^2=3+2y-y^2.
\]
Use that odd row's coordinate frame. [witt.py](witt.py) checks the finite design properties below for both choices of sign. Permutations preserve them.

Round the horizontal position to a binary word $b$ with errors $x_j\in[0,1/2]$. For an odd word $w$ the squared horizontal distance is
\[
   \sum_j x_j^2 + |b\oplus w|-2\sum_{j\in b\oplus w}x_j .
\]
For any distribution on the 36 words, let $p_j$ be the probability of discrepancy in bit $j$. The minimum distance squared is at most the average, which is at most $\sum_j\max(1/4,p_j)$ by convexity.

For rounding weights 3 through 7 use the uniform closest shell. When the nearest Hamming distance is one, give the closest word weight eight and each distance-three word weight one, then normalize. The checker verifies a bound of at most three. Equality forces $y=0$, and strict convexity in each error forces each to be zero or $1/2$. Testing the tied endpoints leaves just

* a **pure site** at a tetrad or its complement, or
* four magnitudes $1/2$ on a tetrad relative to one of the poles and the other six zero.

The second case can be rounded to the pole instead. Consequently, every remaining site belongs to a pole with at most two of the ten horizontal magnitudes strictly above $1/2$. This assignment is unique for feasible nonpure sites by the cost bound below. A pure site at the even height must pass the test for both adjacent odd rows. It suffices to use the catalogue of either row.

## A bound for points assigned to a pole

Let $x_1\ge\cdots\ge x_{10}\ge0$ be the magnitudes relative to the pole, in $[0,1]$, and put $T=y^2+\sum x_j^2$. Define
\[
 p(t)=
 \begin{cases}
  2t^2 & 0\le t\le1/2,\\
  1-2(1-t)^2 & 1/2\le t\le1.
 \end{cases}
\]
We will show
\[
                    p(y)+\sum_j p(x_j)\le2. \tag{1}
\]
Equality requires two ones or four halves, with all remaining components zero. The opposite pole changes the horizontal sum to ten minus itself, proving uniqueness.

The odd pentads relative to either pole give the inequality
\[
  2(y+M)-T\le2,\qquad M=\max_{\text{pentad }B}\sum_{j\in B}x_j .
\]
Through the largest two coordinates there are eight pentads. On deleting those coordinates their triples contain each remaining position three times. The three triples through any given position use six distinct other positions. In particular with $S=\sum_{3\le j\le10} x_j$ we have
\[
 M\ge x_1+x_2+\max\left(\frac{3S}{8},\
 x_3+\frac{S-x_3-x_4}{3},\ x_3+x_5\right).
\]
If $x_1,x_2,y$ are all above $1/2$ then their contributions to $2(y+M)-T$ sum to more than $9/4$, with nonnegative remaining contribution by the first form. Hence at most two of the eleven entries exceed $1/2$.

Sort all eleven entries together, decreasingly. In each lower bound for $y+M$ replace the ten horizontal entries by the first ten sorted entries and $y$ by the last. This can only decrease the bound, since each horizontal order statistic increases weakly, the total increase equals the reduction in $y$ and every coefficient is at most one.

Let $k$ entries exceed $1/2$, let $E$ be the sum of their squared distances to one, and call the remaining entries $z$, with $s=\sum z_j^2$. Each large entry has coefficient one. After deleting them let $H$ be the maximum of the three remaining linear forms. With $c=1-k/2$,
\[
    0\le E\le k/4,\qquad 2H-s\le2c+E .
\]
The goal (1) is equivalent to $s\le c+E$.

Set $u=3c/2$ and $v=u+k/4$. The following three elementary polytope bounds use only the sorted small coordinates, $0\le z_j\le1/2$ and the three lower bounds on $H$.

| Range | Upper bound on $s$ |
|---|---:|
| $0\le H\le u$ | $c$ |
| $u\le H\le v$ | $H-c/2$ |
| $v\le H\le6$ | $2H-2c-k/4$ |

For the first line the result is immediate. The second gives $2H\ge 2s+c$, hence $s\le c+E$. In the third line feasibility requires equality and $E=k/4$. The only possible equality vertices in the table are $k=2,z=0,H=0$ and $4-k$ halves with the remaining entries zero and $H=v$. Equality in (1) at the latter vertices requires $E=k/4$. This proves the claimed patterns. Three horizontal halves together with an axial half are excluded by a pentad through the three horizontal positions.

[vertices.py](vertices.py) proves the table with rational arithmetic. Treat $H$ as a variable above the three forms, and subtract its interval lower endpoint. Express a decreasing nonnegative vector as a nonnegative combination of initial strings of ones. At a vertex having $q$ positive coefficients (including the new scalar), $q$ linearly independent further inequalities are tight on this support. The code checks all supports and all choices of tight rows. The seven nondegenerate cases have $53,77,38,70,60,19,43$ vertices. The square sum minus each proposed bound is convex, so checking those vertices suffices. By strict convexity in $z$ any tied points obtained by interpolation must have identical $z$.

## Counting at one pole

For magnitudes $a,b$ on a circle of circumference two the squared separation is at most
\[
          \min(a+b,2-a-b)^2\le p(a)+p(b).
\]
For $a,b\le1/2$ use $(a+b)^2\le 2(a^2+b^2)$. For $a+b\ge1$ use monotonicity and $p(a)+p(1-a)=1$. In the remaining case $a\ge1/2\ge b$ the difference is $(1-a-b)(3a-1-b)\ge0$. This bound also applies to the axial coordinate within a single half slab, since $|a-b|$ is at most the displayed minimum.

Consequently two points assigned to the same pole in the same closed half slab need equality throughout (1) and the coordinate bounds. They are either binary with disjoint two-element supports, or both have the same four half coordinates with opposite directions in each, at the even height. The latter pair admits no third point anywhere in the slab. Indeed a third must pair with each at the even height, forcing two contradictory signs.

If at least three points are present at that pole in the slab, two lie in one closed half and some point lies on the even plane. This follows because binary points with a nonzero axial component in the same half share that coordinate. The even point pairs with all others. Thus there are disjoint horizontal pairs at the even height and at most one singleton at each odd endpoint, avoiding all those pairs. With endpoints initially counted at half weight the contribution is at most five. An occupied pure tetrad relative to that pole forbids its six constituent pairs, since their Hamming distance to it is two.

## Which even levels need joint counting

Write $A,B\subseteq\mathcal T$ for the two sets of occupied pure sites, at tetrads relative to the respective poles. A cross pair conflicts precisely when the two tetrads are disjoint. The disjointness graph on $\mathcal T$ is 3-regular, so $|N(A)|\ge|A|$ and $t=|A|+|B|\le30$.

Call the slab **regular** if $t\ge29$ and all pure sites are at the same pole. The following bounds for all other slabs include their pure sites and both pole contributions, with half weights at the odd endpoints. They exclude the 36 prescribed words.

| $t$ | $\le25$ | 26 | 27 | 28 | 29 | 30 |
|---|---:|---:|---:|---:|---:|---:|
| Upper bound | 35 | 34 | 34 | 35 | 33 | 34 |

The first bound uses ten additional sites. For the other cases let $d(A)$ count the coordinate pairs covered by tetrads of $A$. Use
\[
 U(A)=\min(5,\max(2,1+45-d(A)))
\]
and bound the total by $t+U(A)+U(B)$. The function `mixed` checks the table by taking $|A|\le |B|$. The graph is bipartite with two sides of size 15. Enumerate the $2^{15}$ subsets of each side. Their two neighborhoods are disjoint, and the two nonnegative excesses $|N|-|\text{subset}|$ must sum to at most $30-t$. For every such union complete $B$ from the complement of the neighborhood by deleting exactly the surplus. There are $93990,9940,1155,30,2$ cases respectively after ordering by size and excluding regular slabs.

## Regular slabs and the free pole

In a regular slab call the pole relative to which the pure sites are tetrads the **free pole**. Call the other the **outer pole**. At the free pole write $R$ for the horizontal displacement norm and $M_4$ for the maximum sum of its magnitudes on the occupied tetrads. Separation gives
\[
  2M_4\le R^2+y^2,\qquad M_4\ge R.
\]
To see the second inequality, delete one tetrad if necessary to leave 29. Normalize $M_4=1$, with the zero case immediate by coverage. Sort the four magnitudes on the missing tetrad as $a\ge b\ge c\ge d$ and the others as $e\ge f\ge g\ge h\ge i\ge j$. Every triple involving an outside coordinate occurs in a retained tetrad, giving
\[
 a+b+e\le1,\quad a+e+f\le1,\quad e+f+g\le1.
\]
The three other tetrads through the first pair partition the six outside positions into pairs. Hence $3a+3b+e+f+g+h+i+j\le3$. All 63 vertices of this polytope have norm at most one by the same enumeration as before.

By (1), $R^2\le2-p(y)$ since $p(t)\ge t^2$. For $y<1$ this excludes $R\ge1+\sqrt{1-y^2}$. Indeed for $y\le1/2$ the proposed lower bound exceeds $\sqrt2$ and for $y>1/2$ we have $R^2\le1+2(1-y)^2$. For $y=1$ we get $R\le1$. With $b$ now denoting signed axial displacement from the bordering odd plane, $|b|=1-y$. Solving the quadratic yields
\[
 R\le f(|b|),\qquad f(s)=1-\sqrt{2s-s^2}.
\]
Thus every such point lies in the closed unit ball centered at the free pole on that odd plane. A boundary point is axial or is horizontally displaced by one in a single coordinate. This follows from $f(s)\le1-s$, with equality only at the endpoints, and equality of $p(t)$ and $t^2$ only at zero and one.

## Runs and endpoints

A run is a maximal string of $m$ consecutive regular slabs with the same free pole. Its free sites use $m+1$ odd-plane balls, including both ends. At a shared even midpoint assign the point to the higher of its two balls. Each ball receives at most one point. Two points at distance at least two in a unit ball must be opposite boundary points, and the horizontal opposites coincide on the torus. The tie rule separates axial opposites.

At an odd boundary of two regular slabs with different free poles, assign each extra point on the boundary entirely to its free side. Inside a run count free points just once and split outer points equally. At a boundary with a nonregular slab, give a point at the regular slab's free pole entirely to that side and split other points equally. These conventions do not increase the nonregular slab bounds. Points are identified by their assigned pole from (1), independently of the adjacent frames.

An end of a run is **backed** when the neighboring slab belongs to a run with the other free pole and has five outer matching edges at its even level. Each unbacked end can be paid for by a deficit of $1/2$ in its neighbor, simultaneously for all runs.

* A nonregular slab uses at most 35 sites, so it can pay for two ends out of an allowance of 36.
* In a regular slab with five outer edges no payment is needed. With fewer edges and $s$ neighboring regular slabs having the other free pole, the outer contribution is at most $5-s/2$. Indeed at most four edges and $2-s$ half endpoints count when there are at least three points. With at most two points the claim follows directly.

## Propagation from a backed end

Suppose all $m+1$ balls receive a point. Use the axis pointing into the run, starting at a backed end. Call the signed displacements $b_j$ and the horizontal norms $r_j$, starting with $j=1$. Necessarily $b_1\ge0$ and $b_{m+1}\le0$. The opposite matching carries at least $r_1/\sqrt5$ in absolute coordinate sum on some edge. Thus
\[
  (1+b_1)^2\ge 2+2r_1/\sqrt5-r_1^2 .
\]
This gives $b_1>.375$ and $r_1<.220$. Comparing squares on that interval refines this to $b_1\ge .414+.21r_1$ and $r_1\le.190$.

Use the [axial estimates](../witt_slabs_and_glides_20261229/SLABS.md) verified in `witt.arithmetic`. For a current lower displacement $x$ and upper norm $r$ the next displacement $z$ must satisfy
\[
       4\le(2-x+z)^2+(r+f(|z|))^2.
\]
The axial gap is nonnegative. For negative $z$ the upper bound is at most its value at zero. For positive $z$ it is convex. Checking the endpoints of the indicated intervals, also checking both extremes of $r_1$ at the first step, gives the following implications whenever those levels exist.

| Level | Necessary displacement | Horizontal bound |
|---|---|---|
| 2 | $b_2>.404$ | $r_2<.198$ |
| 3 | $b_3>.356$ | $r_3<.236$ |
| 4 | $b_4>.280$ or $b_4<.010$ | $r_4<.307$ in the first case |

For the last row the excluded interval is $[.010,.280]$. In our torus model the second possibility is impossible as well. If $b_4<.010$, the gap bound and $r_4\le1$ first imply $b_4>-.080$ and $r_4>.888$. Since $y>.920$, the horizontal sum of $p$ is at most $1+2(.080)^2$. Use
\[
  2r_4^2=\sum p(x_i)+4\sum (x_i-1/2)_+^2 .
\]
If two components exceed $1/2$ then both are below $.510$, incompatible with $r_4>.888$. Three are impossible. Hence a single component exceeds $.870$ and the norm of the others is below $.160$. Distance in that component is at most one on the torus. Squared distance to the third point is therefore at most
\[
    1.654^2+1+(.236+.160)^2<4,
\]
a contradiction. The rational checks are in `witt.arithmetic`.

One backed end now forces $m\ge4$ for a full run. Two backed ends force $m\ge8$. Indeed the two groups of four inward displacements cannot overlap, and if adjacent their squared separation is at most $1.440^2+(2\cdot.307)^2<4$.

## Density and equality

A run with $u$ unbacked ends has at most
\[
             m + m/8+u/2
\]
free sites. This follows from the preceding length bounds for full runs and the bound $m$ for all others. Pay $u/2$ from neighboring deficits. Each regular slab has at most 30 pure sites and at most five outer sites before these payments. Including the 36 prescribed odd sites gives an average at most $72+1/8$ per slab, hence center density at most
\[
          \frac{72+1/8}{2\cdot2^{10}}=\frac{577}{16384}.
\]
Over any finite interval the two cut runs, even if infinite, use at most one free point per ball, so cutting costs a bounded number of points. Horizontal periodicity gives the upper-density claim in expanding boxes or balls.

For a periodic equality case, no nonregular slab can occur. Even after paying two half units it falls $1/8$ short. Likewise $t=29$ incurs a strict loss. A constant free pole throughout would have density at most $72/2048$. Thus every run is finite and full, with $m=8$ for zero unbacked ends and $m=4$ for one. Two unbacked ends would give a strict inequality.

In each slab the outer count must meet the payment bound exactly. Consequently either there are five matching edges or there are four and every incident boundary internal to the run must carry an outer singleton. Such a singleton prevents five edges in the next slab of that run. It follows by propagation that the edge count $e_i$ is constant within each run. Its neighbors determine the length
\[
              m_i=4\big([e_{i-1}=5]+[e_{i+1}=5]\big).
\]
In particular two 4s separated by a single intervening run are impossible. [The explicit construction](switches.md) achieves every allowed itinerary of sizes.
