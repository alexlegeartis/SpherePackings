# A sharp bound for Cohn's 11-dimensional slab construction

At minimum distance 2, the center density is at most **577/16384** in
the family below. The bound allows arbitrary run lengths, different
matchings, and an arbitrary set of additional centers in real space,
including nonperiodic choices with no transverse periods. Equality uses
runs of length eight. A positive frequency of shorter runs costs density.

The comparison is [Cohn's construction of 27 November 2026](https://dspace.mit.edu/handle/1721.1/153311),
entry `dimension_11.2`, based on Kravatskiy's
[Witt construction](../witt11_phase_slip_20261127/PHASE_SLIP_11D.md).
The [single-core enclosure](../witt11_phase_slip_20261127/README.md)
is the starting point. The new issue is counting at changes of core,
where an extra site becomes available. All finite inputs and the rational
inequalities below can be replayed with `python3 slabs11.py`.

## Family and sharpness

Use ten horizontal coordinates and one height. The fixed part consists of
complete horizontal translates of $2\mathbb Z^{10}$ at integer heights.
Build the 132 hexads in the checker by the cyclic order-12 Hadamard
construction. Shorten coordinate 11 to zero and split on bit 10.
The low ten bits give 30 words $Q$ of weight six and 36 words $O$ of
weight five, respectively.

* At each even height use $Q$ together with the five weight-two words of
  **any** perfect matching of the ten coordinates, or complement the whole
  set. Call the choice of complement the sign.
* At each odd height independently use $O$ or its complement.
* Keep all these centers. Add any further centers at mutual distances
  and distances from this fixed set at least two.

The two orientation checks show that within each integer strip the
five-element difference supports about the free corner form a Steiner
system $S(4,5,11)$. This also verifies separation of the fixed rows,
since any two distinct blocks meet in at most three positions and
matching complements have weight nine and mutual distance four.
Nonconsecutive rows separate by height alone.

A run consists of $m$ consecutive even rows of the same sign, maximal
in both directions. Count it in the interval between the two adjacent
odd heights. Per transverse volume $2^{10}$ the fixed contribution is
$71m$ and the following bounds hold for the additional contribution.

| Run length | Upper bound on additional centers |
|---:|---:|
| 1 through 5 | $m$ |
| 6 | $m+2/3$ |
| 7 | $m+4/5$ |
| 8 and above | $m+1$ |

Thus the total is at most $(72+1/8)m$ per volume $2^{11}m$.
The verifier realizes equality by alternating length-eight runs, with
nine extra centers in Cohn's axial pattern, a glide by the all-ones
vector every 16 in height, and the explicit Witt frame above.
It checks all 577 representatives against all potentially short translates.
Any glide index of absolute value at least two already separates by height.
The horizontal period has minimum two.

## Localizing an extra center

In a unit strip the torus distance to the two bounding rows is the same
as if those rows repeated with axial period two. Relative to the free
corner at the odd height (horizontal all-ones for the uncomplemented
even row and zero for the other), the 71 forbidden residues are the
66 five-blocks and five words of weight nine missing the matching edges.

For completeness, round on this torus to a binary corner $b$. With
rounding errors $0\le x_i\le1/2$, the distance squared to residue $c$ is
$\sum_i x_i^2+|b\oplus c|-2\sum_{i\in b\oplus c}x_i$.
If a distribution on residues has discrepancy probabilities $p_i$,
the minimum is at most $\sum_i\max(1/4,p_i)$ by convexity.
For weights 2 through 8 of $b$, the closest shell of five-blocks gives
a strict bound below four, checked exhaustively. For weight nine, if
the missing two positions are a matching edge, the residue itself
suffices. Otherwise take an incident matching edge and put half the mass
on its weight-nine complement, half uniformly on the 18 blocks avoiding
the missing pair. The checker verifies the strict bound for every such
choice. For weight ten use the complementary edge through the missing
position, giving distance in one bit. If that position is the unmatched
axial bit, average all five matching complements, giving one certain
discrepancy and ten probabilities $1/5$. For weight eleven the same
average gives only probabilities $0,1/5$.

Write $L=\sum x_i$, $T=\sum x_i^2$ and let $M$ be the largest error sum
on a five-block. For $b=0$, $2M\le1+T$, $M\ge5L/11$ and $M$ dominates
the sum $S$ of the four largest entries. Thus $T\le L/2\le11(1+T)/20$,
so $T\le11/9$. With $t$ the fifth largest entry, the chord on $[t,1/2]$
for the first four squares gives $T\le S/2+t(L-2)$. If $L\le2$, this
forces $T\le1/3$. Otherwise $t\le S/4$ would imply
$80T\le11(1+T)^2$, impossible on $[1/3,11/9]$, and $L>2$ would already
give $T>1/3$ by the bound on $L$.

A useful estimate applies in **any** distinguished coordinate. Write $s$
for its absolute displacement from the free corner, $R$ for the Euclidean
norm of the remaining displacements and $M_4$ for the maximum sum of their
absolute values on the derived $S(3,4,10)$ through this coordinate.
For displacements of magnitude at most one in each coordinate,
$$
 2M_4\le (1-s)^2+R^2,\qquad M_4\ge R .
$$
For the second inequality normalize $M_4=1$. The sum of the three
largest entries is at most one and the sum of all ten at most $5/2$
by averaging. The sorted nonnegative cone has rays given by initial
strings of ones. At a vertex of the truncated cone at most two rays have
positive coefficients. The checker tests all one-ray endpoints and
two-ray intersections for squared norm at most one.

If $b$ has weight one, use the differing coordinate, so $s\ge1/2$.
The other errors are at most $1/2$, hence $R^2\le L'/2$ for their sum
$L'$, and $M_4\ge2L'/5$ yields $3L'/10\le(1-s)^2$. In particular $R<1$.
Solving the displayed quadratic gives
$$
 R\le f(s)=1-\sqrt{2s-s^2}.
$$
Since $f(s)\le1-s$, every extra center belongs to a closed unit ball
around a lift of the free corner, with equality in radius possible only
at a coordinate midpoint. Now the same bound $R\le f(s)$ holds for
every distinguished coordinate of every extra center.

## Counting along a column

At a change of sign no extra center can lie exactly in the intervening
odd plane, since the two candidate sets of ball centers there are
$\sqrt{10}$ apart. In a run there are $m+1$ odd levels of balls,
including the two ends. A column fixes the horizontal ball center across
all these levels. Assign a center to its ball, assigning shared
midpoints to the positive endpoint of the corresponding edge. At most
one center is assigned to any ball. Indeed two points of a unit ball
at distance at least two must be opposite boundary points, and the
tie rule assigns them to different balls.

Suppose a column is full. Measure axial displacement $b_j$ from its
$j$th odd level, positive into the run from the left. Write $r_j$ for
its horizontal displacement norm. The following propagation works
from either end, reversing the axis at the right.

1. $b_1\ge .414+.21r_1$ and $r_1\le .190$. The opposite matching
   across the seam has a pair carrying at least $r_1/\sqrt5$ in
   absolute sum. Hence $(1+b_1)^2\ge2+ .894r_1-r_1^2$.
   First $r_1\le1$ gives $b_1>.375$, so $r_1\le f(.375)<.220$.
   Comparing squares on $[0,.220]$ gives the claim.
2. $b_2>.404$ and $r_2<.198$.
3. $b_3>.356$ and $r_3<.236$.
4. Either $b_4>.280$ or $b_4<.010$.

Use each step only if that level exists. For details, if the current
axial lower bound is $x$ and horizontal bound $r$, the next displacement
$y$ must satisfy
$$
 4\le (2-x+y)^2+(r+f(|y|))^2 .
$$
The axial gap is nonnegative. On negative $y$ the right side is at most
its value at zero. On positive intervals it is convex in $y$. In step 2
take $x=.414+.21r$ and use convexity also in $r$. The checker tests the
endpoints for steps 2 and 3 on $[0,.404]$ and $[0,.356]$, and step 4
on $[.010,.280]$. The two ends thus overlap or conflict for $m\le5$.
Even for $m=6,7$ they conflict if both fourth steps exceed $.280$.
For adjacent inward-pointing levels the squared-distance upper bound is
$1.440^2+(2\cdot .307)^2<4$.

## Lateral escape and its cost

For $m=6,7$ each full column must therefore have a fourth step from
one end with $b_4<.010$. Its horizontal displacement exceeds $.888$
because $1.654^2+(.236+.888)^2<4$. It has a component of magnitude
greater than $.880$ and the norm of the rest, including the axial
component, is below $.009$. Indeed rounding to zero would have given
norm at most $1/\sqrt3$. For the large component use $f(.5)<.134$
to obtain magnitude greater than $.870$, then use $f(.870)<.009$.

Charge the neighboring column two units away in the direction of this
component. **That column cannot be full.** Relative to its corresponding
ball the incoming point lies within $1.121$ of the center, at longitudinal
distance in $[1,1.120]$ along the chosen horizontal axis and with
perpendicular residual below $.009$. A point assigned to that ball would
need norm greater than $.875$ and hence a component above $.860$ with
residual below $.011$. It must continue on the same axis away from the
incoming point. Any other axis gives distance at most
$\sqrt{1.120^2+1}+.009+.011<2$, and the reverse direction is even closer.
But the charged column's third point from that end would then have
axial gap at most $1.655$ to each of these two points. Its component on
the chosen axis lies between theirs. To at least one, the difference
there is at most $(1.120+1)/2=1.060$, and the other horizontal
components differ in norm by at most $.236+.011$. The resulting squared
distance is strictly below four.

Two incoming charges at the same level must come from opposite directions
by $\sqrt2\,1.120+2\cdot .009<2$. Thus each nonfull column receives at
most two charges when $m=6$ and at most four when $m=7$. The fractions
of full columns are at most $2/3$ and $4/5$ respectively, proving the table.

In a box of side $L$ a one-column boundary enlargement costs $O(L^9)$
per level. The at most two cut runs, including infinite runs, are counted
directly by one center per ball and at most two extra levels apiece.
All errors total $O(L^{10})$, uniformly in the sequence. This proves an
upper-density statement without assuming any period of the additions.
Changing the fixed rows or their spacing is outside the result.
