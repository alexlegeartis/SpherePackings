# Arbitrary transverse motion over a 66-site Witt core in 11D

## Statement

Take minimum separation two, ten horizontal coordinates and one real height. Write $u=\mathbf 1$. Binary words represent **all** translates by $2\mathbb Z^{10}$ when specifying the fixed sites. [frame.py](frame.py) constructs the two word sets $Q,O$. Use the zero mask and the eleven cyclic shifts of the subset $\{0,1,3,4,5,9\}$ in bits 0 through 10. Form pairwise XORs of distinct masks and also their complements in twelve bits. Keep words with bit 11 zero. Delete bit 10, putting the projections with that bit zero in $Q$ (30 words of weight six) and the others in $O$ (36 words of weight five).

* At every even height fix $Q$ or $u\oplus Q$. Write $v=0$ or $u$ respectively, so the fixed residues are $v\oplus Q$.
* At every odd height fix $O$ or $u\oplus O$. Both sign sequences are arbitrary and independent.
* Add any further centers in real space subject to minimum separation. In particular there are no periods imposed on the additions, no fixed matching edges, and no restriction to a grid.

**Theorem.** The upper center density is at most $577/16384$. [Construction](construction.md) gives examples attaining the bound, including one with no nonzero translational period.

The [previous arbitrary-additions estimate](../witt_slabs_and_glides_20261229/SLABS.md) required five complete matching cosets on every even level. The [odd-row estimate](../oblique_periods_and_witt_20261229/witt.md) freed the entire even row under horizontal periodicity. The result here keeps the 30 even Witt words and frees every copy of every other site individually. We use the free-ball argument of the first estimate. The main additional issues are counting off-grid points near incomplete matchings and comparing lateral excursions in neighboring columns with different matching defects.

## 1. Localization

A slab is centered at an even level, with the two adjacent odd levels as its boundaries. Its two unit strips have the same two horizontal pole lattices. The outer poles are $v+2\mathbb Z^{10}$ at the even height. The free poles are $u-v+2\mathbb Z^{10}$ at each bounding odd height.

Within a unit strip the distances to the two bounding rows can be computed modulo two also in the last coordinate. This uses only the fixed sites. Relative to the free pole the two rows form 66 binary words whose supports are the blocks of an $S(4,5,11)$. [poles.py](poles.py) checks this for both relative signs. The fixed sites are separated since distinct blocks intersect in at most three positions. Rows farther apart are separated by height.

Round a point modulo two to a binary corner $b$ with error magnitudes $x_j\in[0,1/2]$. Against word $w$ the squared distance is
\[
  \sum_j x_j^2+|w\oplus b|-2\sum_{j\in w\oplus b}x_j .
\]
For discrepancy probabilities $p_j$ from a distribution on words, the minimum is bounded by the average, which by convexity is at most $\sum_j\max(1/4,p_j)$. For every $b$ of weight 2 through 8, uniform choice among the nearest Hamming words gives strictly less than four, as checked by integer arithmetic. This leaves two regions.

### Free region, rounding weights zero and one

Use the magnitudes of displacement from a nearest free pole, with squared norm $T$ and sum $L$. For rounding weight zero, if $M$ is the largest sum on a five-block, then
\[
  2M\le1+T,\qquad M\ge5L/11,\qquad M\ge S_4,
\]
where $S_j$ denotes the sum of the $j$ largest magnitudes. Thus $T\le L/2\le11(1+T)/20$ and $T\le11/9$. With $t$ the fifth largest magnitude, the chord of the square on $[t,1/2]$ for the first four, and $x^2\le tx$ for the rest, give $T\le S_4/2+t(L-2)$. If $L\le2$, then $T\le1/3$. Otherwise $t\le S_4/4$ implies $80T\le11(1+T)^2$, impossible for $1/3\le T\le11/9$, and $L>2$ already forces $T>1/3$.

Single out any coordinate of magnitude $s$. For the other ten let $R$ denote their norm, $L'$ their sum, and $M_4$ the largest sum on a derived tetrad, obtained by deleting the distinguished position from a block through it. Then
\[
    2M_4\le (1-s)^2+R^2,\qquad M_4\ge R.
\]
For the latter bound normalize to $M_4=1$. The largest three sum to at most one by the derived triple design, and $L'\le5/2$ by averaging. The 32 vertices of this sorted polytope all have squared norm at most one.

In the weight-one case take the differing coordinate, so $s\ge1/2$. Then $R^2\le L'/2$ and $M_4\ge2L'/5$ imply $3L'/10\le(1-s)^2$ and $R<1$. Solving the quadratic gives
\[
                 R\le f(s)=1-\sqrt{s(2-s)}.
\]
Since $f(s)\le1-s$, the point lies in the closed unit ball. A point on its boundary has displacement one along a single axis. Now the same inequality $R\le f(s)$ holds in **every** distinguished coordinate for both rounding weights.

### Outer region, rounding weights nine through eleven

Use displacements from a nearest outer pole, including signed height relative to its even plane. Let $z_1\ge\cdots\ge z_{11}$ be the sorted magnitudes. They are at most one and $z_3\le1/2$. Set $T=\sum z_i^2$. Relative to this pole the support blocks are the six-element complements. If $M$ is the largest sum on one of them, then $2M\le2+T$.

The following inequality will control arbitrary lifts of the centers.
\[
 \boxed{\quad T+2(z_3+z_4)+\sum_{i=5}^{11}z_i^2\le2.\quad} \tag{1}
\]
Equality requires two ones and nine zeros. In particular the free and outer regions cannot overlap, since the horizontal lattices of poles are $\sqrt{10}$ apart.

Through the top three positions are eight complementary blocks. Deleting these three leaves eight triples on eight positions. Each position occurs three times and the triples through it use six distinct other positions. This is checked for every choice of three positions. Hence $M$ is at least the largest of the following forms, where $S_j=z_1+\cdots+z_j$.
\[
  S_3+\tfrac38(S_{11}-S_3),\qquad
  S_4+\tfrac13(S_{11}-S_5),\qquad S_4+z_6.
\]
For the second use the triples through position four and omit the largest possible unused coordinate. The third uses that one of positions five and six occurs with four.

Write $V$ for the left side of (1). In each of the first four intervals below maximize $V+\lambda(2+T-2M)$ subject to the three lower bounds on $M$, the interval, and the sorted coordinate bounds. In the last interval maximize $4+T-2M$ instead. The last test forces infeasibility there except at the indicated equality case.

| Interval for $M$ | $\lambda$ | Vertices |
|---|---:|---:|
| $[0,13/10]$ | 0 | 36 |
| $[13/10,3/2]$ | $6/5$ | 68 |
| $[3/2,7/4]$ | $17/10$ | 84 |
| $[7/4,2]$ | 3 | 96 |
| $[2,6]$ | separate test | 117 |

All maxima are at most two, with the only tying vertex $(z,M)=((1,1,0,\ldots,0),2)$. These objectives are convex. [vertices.py](vertices.py) gives an exhaustive rational check by writing the sorted vector as a nonnegative combination of initial strings of ones, adjoining $M$ minus its interval lower bound as another nonnegative coefficient. At a vertex with $k$ positive coefficients, $k$ independent additional constraints are tight on that support. All supports and choices of rows are tried. This also verifies the earlier 32-vertex calculation.

## 2. Local capacity at an outer pole

Fix one actual outer pole, with no quotient applied to distances between additions. Include each outer point for which this is a nearest pole, allowing ties. A **binary point** here means a signed pair of unit entries on distinct axes, possibly including the axial coordinate. Call all other points nonbinary.

For a point $x$ let $\delta_x=1-\|x\|^2/2$ and record the axes and signs of its two largest magnitudes, resolving ties arbitrarily. If two points are separated by at least two, then
\[
                      -x\cdot y\ge\delta_x+\delta_y .
\]
If one of them is nonbinary, their recorded signs must oppose on a common recorded axis. Indeed suppose they do not. Terms with both axes recorded give no positive contribution to the left side. For an unrecorded coordinate of $x$ against a recorded one of $y$ bound the contribution by $|x_i|$. When neither records it, use $(x_i^2+y_i^2)/2$. The part attributed to $x$ is at most
\[
                  z_3+z_4+\tfrac12\sum_{i=5}^{11}z_i^2
\]
since at most two unrecorded axes receive the linear bound, and $t-t^2/2$ is increasing. Apply (1) to both points, with at least one strict inequality.

Each recorded pair specifies a quarter of the sign cube $\{\pm1\}^{11}$. The quarters from nonbinary points are disjoint, and the quarter of every binary point avoids all of them. There are at most four nonbinary points. If there are three, at most one binary point fits. If there are four, none fits. In the cases of one or two, all binary pairs use one of two specified signed directions opposed to a nonbinary point. Any signed direction occurs in at most two binary pairs, since the other directions would have to be opposite. Thus there are at most four binary points in these cases.

### Sharing the count between adjacent slabs

Split a nonbinary point equally among the horizontally nearest poles when necessary. Each even binary pair is shared among four outer poles. An odd binary point is shared between two outer poles and, at an internal boundary between like slabs, between two slabs. It therefore also contributes $1/4$ per incidence. At changes of sign give each extra point on the odd plane entirely to its free side. Indeed each pole type on one side is the other type on the opposite side, and the pole separation prevents any other assignment. At like boundaries split outer points equally and count free points only once in their run.

We give each outer pole a budget of five sites. Each of the two faces of its slab may pass a charge $q/8$ to the adjoining run at a sign change. The following rules guarantee that the counted outer mass plus the two charges is at most five.

* With nonbinary points present, the mass is at most four from the sign-cube argument. If there are only one, two or three, the mass is at most $13/4$. Allow $q=4$ on either face, or $q=5$ if there are at most three nonbinary points.
* Otherwise let $N$ be the number of incident even signed pairs. Put $d=20-N$. Choose a uniformly random horizontal sign vector. Pairs matching the chosen signs have disjoint supports, so their expected count $N/4$ is at most five. At a fixed odd face let $S$ be the number of incident binary singletons, counting the horizontal part alone. They are either one direction or two opposite directions if present. With probability $S/2$ one matches the chosen signs, leaving room for at most four even pairs. Hence $S/4\le d/8$. On a like face this pays for the counted singletons. On a sign change allow a charge $q\le d$ instead.

The graph of the $N$ signed horizontal pairs has 20 vertices, one per signed axis. A vertex of degree two is adjacent to both signs of one axis. Therefore a component is an isolated vertex, a path on at most four vertices, or the full four-cycle on a pair of axes. Three consecutive internal vertices would close the cycle. Without any four-cycle there are at most 15 edges. For $N=20$ there are five four-cycles. For $N=19$ the graph consists of four such cycles and a path on four vertices, equivalently five cycles with one edge deleted. These facts give the seam estimates below.

## 3. Propagation along a free column

A run consists of $m$ consecutive slabs of one even sign, maximal in both directions. Its free pole lattice is constant horizontally. Over each horizontal pole $v$ there are $m+1$ free balls, centered at successive odd heights, including the two ends. This is one column. An axial midpoint belongs to two balls and is assigned to the higher one. Split a horizontal midpoint equally between its two balls. The assigned mass at a ball is $0,1/2$ or $1$. Indeed two points of a unit ball at distance two are opposite boundary points. Thus a full ball either holds one assigned point or has two opposite horizontal midpoints.

At a run end, the very same $v$ is an outer pole of the neighboring slab. Take the positive direction into the run and call the first signed axial displacement $b\ge0$ and horizontal displacement $x$, with $r=\|x\|\le f(b)$. For every incident horizontal signed pair $e$ in the neighbor,
\[
                 2x\cdot e\le (1+b)^2+r^2-2 . \tag{2}
\]
A full four-cycle makes the maximum dot product nonnegative. Then $b=0,r=1$ or $b\ge.4$, by substituting $r\le f(b)$. The former is a horizontal midpoint.

For two successive assigned positions, if the first has inward displacement at least $a$ and horizontal norm at most $r$, the second displacement $t$ must satisfy
\[
             4\le (2-a+t)^2+(r+f(|t|))^2. \tag{3}
\]
The gap is nonnegative. The upper bound for negative $t$ is at most its value at zero. For $t\ge0$ the right side is convex. Endpoint tests below are exact in [axial.py](axial.py). All displayed decimals used as bounds are rational.

### Charges zero through two

Use the following rules when the first ball is full with $b\ge.4$.

* For $N=20$ take $q=0$. Some signed pair has $x\cdot e\ge r/\sqrt5$. From (2), $b\ge.4142+.235r$ on $[0,.2]$ in $r$. Equation (3), testing both endpoints also in $r$, forces the next displacement above $.4045$, followed by one above $.35765$.
* For $N=19$ take $q=1$. The next displacement exceeds $.3825$ by the calculation below.
* With a full four-cycle and $N\le18$ take $q=2$ unless the slab is using the nonbinary rule. With only $b\ge.4$ and $r\le.2$, the next displacement is above $.35$ or exactly zero with horizontal norm one. The latter is a half-mass ball, because the two opposite midpoints cannot both be separated from the preceding point. This exceptional alternative is used only for the charge-two case.

Every such implication is conditional on the ball in question being occupied. At a positive forced step a half-mass ball is impossible. A gap in occupancy stops the propagation. If the first ball is empty, take charge zero and use no propagation. If it has mass $1/2$, take charge two and use no propagation. The latter is allowed by the singleton estimate on the facing outer pole, or by the nonbinary allowance.

### Detail for one missing signed pair

Suppose $N=19$. Let $M_4(x)$ denote the derived tetrad maximum on the absolute entries of $x$. The norm calculation in Section 1 gives
\[
   M_4(x)\le ((1-b)^2+r^2)/2\le f(b).
\]
Use any upper bounds $M,E$ for the first quantity and for $((1+b)^2+r^2-2)/2$, respectively, with $0\le E\le M$. If the upper bound $E$ is negative there is no feasible point. By (2) all magnitudes outside the incomplete pair are at most $E$. The two magnitudes within it differ by at most $E$. Hence the largest magnitude is at most $(M+E)/2$ and the third largest at most $E$.

For any second displacement vector $y$ in the ten horizontal coordinates, order its magnitudes as $s_i$. Rearrangement and $\sum_{i\le3}s_i\le M_4(y)$ give
\[
 |x\cdot y|\le \tfrac{M+E}{2}(s_1+s_2)+8E s_3
 \le H M_4(y),\qquad H=\max\{(M+E)/2,(M+8E)/3\}.
\]
In particular $r^2\le HM$.

The verifier divides $[.4,.46]$ into 1200 closed intervals $[a,b']$. Start with $R=f(a)^2$ bounding $r^2$. Seven times form $M=((1-a)^2+R)/2$ and $E=((1+b')^2+R-2)/2$, then replace $R$ by $\min(R,HM)$. Here $M-E\ge0$ since $b'\le.46$. Of the intervals, 164 are discarded by $E<0$. For each of the others at least one of the following convex upper bounds is below four at **both** $t=0$ and $t=.3825$.
\[
 (2-a+t)^2+(f(a)+f(t))^2,\qquad
 (2-a+t)^2+R+f(t)^2+2H f(t).
\]
For $b\ge.46$ the first alone suffices. The computation rounds square roots in the direction giving an upper bound on $f$. It covers real displacements.

### A lateral move

After the first three forced steps for charge zero, the next full ball has inward displacement above $.28$ or below $.005$. After the first two for charge one, the corresponding alternatives are above $.325$ or below $.005$. These follow from (3) on the two excluded intervals. The small branch includes negative displacements.

In the small branch the horizontal norm exceeds $.90050$, since the preceding displacement is at least $.35765$ and its norm at most $.23359$, and
\[
               1.64735^2+(.23359+.90050)^2<4.
\]
There is a horizontal component above $.899$ in magnitude and the norm of the remaining components, including the axial one, is below $.0055$. To see the first large component, recall that rounding to zero would have given squared norm at most $1/3$. Apply the free bound in the large coordinate, first at $.5$ and then at $.887$. The same calculation for total norm above $.898$ gives a component above $.897$ and residual below $.0055$. A pair of opposite horizontal midpoints cannot realize the small branch in a full ball, since the preceding point would be too close to at least one of them. We call this branch a **lateral move**.

### A charge of four or five

When the first ball is full and the preceding estimates are unavailable, one may take charge four with no propagation if the endpoint cannot itself realize a lateral move from the other end. This covers two opposite midpoints, for which the facing outer pole has two signed singletons. A charge of five permits an unrestricted full endpoint.

Here is why these options always suffice. With no nonbinary outer points and $d\le3$ there is a full four-cycle, and two singletons would require $d\ge4$. With $d=4$ there is still a full four-cycle, so a first position with $b\ge.4$ cannot be a lateral move from the opposite end either. Larger $d$ pays five. In the nonbinary case only the possibility of four nonbinary points needs additional care.

Suppose a lateral move reaches this end. Relative to the facing outer pole its axial component is $1+b$. Its largest horizontal magnitude is $1-a$ with $0\le a<.101$. The other horizontal components have norm $R$. By the free bound in the large coordinate, $b,R\le1-\sqrt{1-a^2}\le a^2$. Denote the resulting eleven-vector by $w$. If $b=0$ and this point is itself one of the four nonbinary points, it is counted entirely as free at the sign change. The outer mass is then at most three and five is available. Otherwise, among four disjoint quarters of the sign cube one agrees with the signs of $w$ on its two large axes wherever recorded. Call the corresponding nonbinary vector $x$. For its sorted magnitudes $z$, (1) gives
\[
 -x\cdot w\le z_3+z_4+b+\sqrt2 R <\delta_x+b+\sqrt2 R .
\]
But $1-\|w\|^2/2=a-a^2/2-b-(b^2+R^2)/2\ge b+\sqrt2R$, using $0\le a\le.101$. This contradicts separation. Thus an actual lateral move at an endpoint always permits the unrestricted charge when needed.

## 4. Transfers between columns

A lateral move sends a transfer at its level to the adjacent column two units away in the direction of its large horizontal component. If one point satisfies both lateral tests it sends just once.

Relative to the receiving ball, the incoming point has longitudinal distance in $[1,1.101]$ and residual below $.0055$, hence norm below $1.102$. Incoming points on different axes have distance at most $\sqrt2\,1.101+.011<2$. At most two transfers can arrive at an empty ball, necessarily from opposite directions if there are two.

An occupied receiving ball has a point of norm above $.898$ by separation. It has a component above $.897$ and residual below $.0055$. This component must point along the incoming axis away from the source, since a different axis would give distance at most $\sqrt{1.101^2+1}+.011<2$. The incoming point is distinct from any point of the receiving ball, since a shared midpoint could not send from a full ball. Thus there can be at most one incoming transfer at an occupied ball. A forced positive step or a sending ball cannot receive. In the sending case this follows also from the next paragraph.

An occupied ball cannot receive if the preceding step from either end is inward by at least $.325$. That preceding point has horizontal norm at most $.2622$. Its coordinate on the incoming axis lies between those of the incoming and receiving points. To one of the two, its difference along this axis is at most $1.0505$. The resulting squared distance is at most
\[
        (2-.325+.0055)^2+1.0505^2+(.2622+.0055)^2<4.
\]
This test uses the previous position in the **receiving** column. It does not require the two columns to have the same matching.

## 5. Finite accounting and density

For $1\le m\le7$ use these nonnegative transfer amounts in eighths of a site, in order from one end to the other.

| $m$ | Amounts at the $m+1$ levels |
|---:|---|
| 1, 2, 3 | all zero |
| 4 | 0, 0, 2, 0, 0 |
| 5 | 0, 0, 2, 2, 0, 0 |
| 6 | 0, 0, 1, 2, 1, 0, 0 |
| 7 | 0, 0, 1, 1, 1, 1, 0, 0 |

Let $W$ denote the total assigned mass in one column, and $q_L,q_R$ its two endpoint charges. The verifier [columns.py](columns.py) checks
\[
         m+q_L+q_R-8(W-m)+\text{sent}-\text{received}\ \ge0. \tag{4}
\]
It enumerates the $3^{m+1}$ lists of masses in $\{0,1/2,1\}$ and the two independent lists of consequences from Section 3. An inward step cannot occupy the far endpoint or coincide with an opposite inward step or a lateral move. Adjacent steps pointing inward from opposite ends are impossible by $1.44^2+(2f(.28))^2<4$. The remaining cases are tested using the largest possible incoming amounts allowed by Section 4. A half-mass ball is treated as occupied and may receive. The counts for $m=1,\ldots,7$ are $24,106,348,1081,3277,9857,29583$ admissible cases. For $m\ge8$ the bound $W\le m+1$ suffices with no transfers.

Sum (4) over the horizontal poles. Transfers cancel except at a spatial boundary. Each endpoint charge is paid by the facing outer pole in the neighboring slab as in Section 2. Thus the free and outer contributions combined are at most $1+1/8+5$ sites per horizontal cell per slab on average. Together with the prescribed 66 this gives
\[
                    \frac{66+5+1+1/8}{2^{11}}
                     =\frac{577}{16384}.
\]

For a box of side $L$, counting poles instead of their nearby points and ignoring transfers across its sides costs $O(L^9)$ per level, uniformly. The two runs possibly cut by the top and bottom, including infinite runs, have at most one site per ball, so cost only $O(L^{10})$ in total beyond their ordinary allowance. All other boundary terms are of the same or smaller order. The resulting box estimate is uniform in translation and gives the same upper density in large balls by partitioning into boxes of side tending to infinity and small compared with the radius.
