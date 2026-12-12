# A local obstruction for 19D Coxeter–Todd layers on E7

This excludes a class of packings, without changing either 19D lower bound.

Use the Coxeter–Todd lattice of squared minimum 4 and covolume 27.
At each point of the seven-dimensional lattice $\sqrt{s}E_7$ choose a vacancy
or a complete layer with any one of the 729 discriminant shifts.
Require squared minimum 4 overall. No period or additivity of these choices is needed.

**For every $s\ge 2/5$, the center density is less than $1/\sqrt{128}$.**
This is already below the laminated lattice. The
[19D antipode packing](https://arxiv.org/abs/2505.02394) has center density
$13^{19/2}/(3^9 5^{21/2})$, about 0.0889581.
The argument leaves open other metric shapes, smaller $s$, other shifts,
partial layers and a change of horizontal scale.

## Geometry

Use the [Coxeter–Todd phase calculation](../coxeter_todd_7d_exterior_optimum_20261126/)
in which the shifts form $\mathbf F_3^6$, with $q(x)=\sum x_i^2$.
The squared depths for differences with $q=1,0,2$ are respectively
$4/3,2,8/3$, apart from the zero difference which has depth zero.
For $2/3\le s<1$, distinct sites at unscaled squared distance 2 must differ by
a color of norm 2, and sites at squared distance 4 must have different colors.
These two necessary conditions suffice for the exclusion.

Realize $E_7$ as the vectors of sum zero in eight coordinates that are
either all integral or all half-integral. Consider the following sites in a translate,
all of coordinate sum 1.

* Eight ordinary unit vectors $e_i$, forming a simplex.
* For every triple $T$ of indices, the vector $v_T$ equal to $-1/2$ on
  $T$ and $1/2$ elsewhere. There are 56 of them.

The squared distances from $v_T$ to $e_i$ are 4 on the triple and 2 elsewhere.
Two different triples have squared distance $|T\mathbin{\triangle}U|$.
A simplex of eight occupied sites is impossible. Taking one color as zero,
the other seven would have Gram matrix $I+J$ over $\mathbf F_3$,
of rank seven. Here $J$ is the all-ones matrix.

## Seven occupied vertices force at least 23 vacancies among the 56 triples

Take the missing vertex to be the eighth. In the color space use instead
the sum-zero subspace of $\mathbf F_3^7$ with the ordinary dot product.
By an affine isometry the seven colors are $e_i-\mathbf1$ on this chart.
Indeed the six differences from the seventh color form a basis with Gram
$I+J$ in both realizations.

Enumerate the 729 colors in this chart. A color for $v_T$ must differ from
all seven occupied colors and be at squared distance 2 from all colors
indexed outside $T$. Exactly 378 pairs of a triple and an allowed color
remain. In every case there are exactly two indices $i,j$ among the seven
at which the distance is not 2. Call this the pair for the choice at $T$.
It is contained in $T$. The checker also verifies that if two triples share
two indices, compatible choices have intersecting pairs.

Orient the edges on the eight indices. A chosen triple with pair $i,j$
and third index $r$ requires $i\to r$ and $j\to r$. These requirements
are consistent. Opposite directions for one edge would come from distinct
triples sharing that edge with disjoint chosen pairs. All edges incident
to 8 may point toward 8. Complete any unused edges arbitrarily and relabel
the first seven vertices by nondecreasing outdegree. Permuting these indices
also permutes the corresponding seven color coordinates, preserving every
condition.

[The verifier](verify.cpp) checks all 11,559 such orientations. For each
of the 21 possible pairs it enumerates all compatible choices, including
the empty choice, and directly checks that no three choices sharing a pair
can coexist. The remaining recursion takes one assignment per pair, filtering
out conflicts with all previous assignments and pruning only by upper bounds
from the sizes of remaining assignments. No orientation permits 34 occupied
triples.

## Averaging

Let $a$ be the upper fraction of occupied sites and average over translates
in expanding boxes along a subsequence realizing it. The frequencies of
every fixed translate of a site approach $a$ since the boundary has negligible
size. Let $p$ be a subsequential frequency of simplices with seven occupied
vertices. We have
$$
8a\le 6+p,\qquad 56a\le 56-23p.
$$
Thus $a\le97/120$. Center density is $a/(27\sqrt2\,s^{7/2})$.
At $s=2/3$ the fraction needed to match the lattice is $\sqrt{2/3}>97/120$,
and larger $s$ only increases the required fraction.
For $2/5\le s<2/3$ there is at most one occupied simplex vertex, so use
$a\le1/8$ at $s=2/5$. For $s\ge1$ use $a\le1$ at $s=1$.
All three final inequalities are checked with integers.

## Replay

Run from this directory with assertions enabled.

```sh
g++ -O3 -std=c++17 verify.cpp -o /tmp/e7-cover
/tmp/e7-cover
```
