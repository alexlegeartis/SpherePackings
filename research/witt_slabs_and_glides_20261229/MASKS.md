# Four pointwise half-shifts on three blocks

This settles the specific [three-offset proposal](../dim13_two_binary_stocks_exact_20261127/README.md)
at the end of the earlier two-code calculation, with room for a fourth
offset. The argument allows a different shift at every point.

Partition 12 coordinates into three blocks of four. A mask in
$\{000,011,101,110\}$ adds $1/2$ throughout its marked blocks.
Take any collection of binary words with masks and repeat the resulting
points with period $2\mathbb Z^{12}$. At minimum distance 2, there are
at most **144 points** per period.

Thus in 13D at heights zero and one modulo two there are at most
**288 points** per $2\mathbb Z^{13}$ period, with center density
at most $9/256$. Each height may independently use any common translate,
coordinate permutation and choice of mask parity. Indeed, odd masks
are obtained from even masks by a common all-half translation and
absorbing integer shifts in the words. The 13D bound is sharp with
the 144-word code and masks 000 and 111 on the two levels. The argument
does not assert attainability with the *same* mask parity on both levels.

## Costs of a projection

Within each mask the code has binary distance four. Project it onto a
single four-bit block. A set $S$ of possible labels in that block
gives four upper-bound parameters, all nondecreasing under inclusion.

* $n=|S|$.
* $h$ is the largest distance-four subset of $S$, hence zero for the
  empty set, two if it contains an antipodal pair and one otherwise.
* $K$ is the smaller of 144 and the minimum cost of a partition of
  $S$ into singletons, cube edges and paths on three vertices, at
  costs 16, 20 and 32. Removing a vertex never increases this cost,
  since two leftover vertices cost at most 32.
* $t$ is zero if $S$ lies in a radius-one Hamming ball, one otherwise.

The first two partition costs and the overall bound follow from
$A(8,4)=16$, $A(9,4)=20$, and $A(12,4)=144$ in
[Brouwer's table](https://aeb.win.tue.nl/codes/binary-1.html).
For a path let $k$ be the number of words at the middle label.
At each leaf there are at most $\min(16,20-k)$ words. If a leaf has
13, 14, 15 or 16 words respectively, then $k\le4,2,1,0$ respectively.
To check this, translate its eight-bit suffix code to contain zero
and enumerate all such codes by growing in increasing order. There
are 16380, 3150, 450 and 30 choices, respectively. For each, the
middle suffix code has distance at least three to the leaf and four
internally. The checker computes its largest possible size by exact
clique enumeration. Substitution for every $0\le k\le16$ gives the
path bound 32.

Given the three profiles at one mask, its size is bounded by the
minimum of the three $K_i$ and the three products $h_i n_j n_k$ for
distinct $i,j,k$, by fixing blocks $j,k$. If two $t_i$ vanish, the
size is also at most 40. Fix the first ball label in at most five
ways. In the second ball each of the four leaves allows at most two
last-block labels. If its center is used, no adjacent label can be
doubled, since a word cannot be at distance at least three from both
members of an antipodal pair in four bits. This gives at most eight
words per fixed first label, including when the center itself is doubled.

## Combining the projections

Draw a complete graph on the four masks. Every pair differs on exactly
two blocks, contributing exactly two to squared distance modulo the
period. In the remaining block the two projected sets must therefore
be at binary cross distance at least two. The three edges at each
mask use three different blocks.

For each of the $2^{16}$ possible label sets $S$ at one end of an edge,
the other set is contained in the complement of the closed one-neighborhood
of $S$. Use the full complement by monotonicity. Discard profile pairs
dominated in every component. Exactly 14 ordered profile pairs remain.
Independently assign one such pair to each edge and sum the four
vertex bounds above. This relaxes any further consistency constraints,
including code realization. By vertex symmetry we can sort the three
choices incident to the first vertex. The remaining
$\binom{16}{3}14^3=1536640$ assignments have maximum sum 144.

Run **python3 masks.py** for the suffix enumeration, partition costs,
dominance and final four-vertex calculation. The checker uses only
integer arithmetic.
