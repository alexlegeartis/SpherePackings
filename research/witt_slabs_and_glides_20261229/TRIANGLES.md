# Eleven horizontal coordinates and arbitrary half-grid masks

Here each layer has a binary distance-four code in 11 coordinates,
period $2\mathbb Z^{11}$, and one independently chosen shift by a half
on **any** subset of the 11 coordinates. Integer shifts are absorbed into
the code. We allow all cardinalities including zero. We get strict
shortfalls for two natural lifts at minimum distance two.

* In 13D the normals are the unit triangular lattice. Each unit triangle
  has total weight at most **172**. Thus center density is at most
  $2\cdot172/(3\sqrt3\cdot2048)<9/256$.
* In 14D the normals are the unit-edge FCC lattice. Each regular unit
  tetrahedron has total weight at most **216**. Thus center density is
  at most $54\sqrt2/2048<25/(384\sqrt3)$.

Average over translates of any one such simplex, with zero weights at
omitted sites. Boundary errors vanish for growing boxes. These are upper
bounds with no claim of sharpness. Compare the
[earlier integral-phase and full-row analysis](../2026-11-26-13d-obk-planar/README.md).

## Rules for a unit simplex

The weight of a vertex is the number of words, at most $A(11,4)=72$.
Within a simplex combine vertices with identical masks into a group.
A group has binary distance at least three, so weight at most
$A(11,3)=144$. Here and below we use the exact binary-code bounds in
[Brouwer's table](https://aeb.win.tue.nl/codes/binary-1.html).

If masks differ in $h$ positions, their squared horizontal distance
modulo the period has contribution $h/4$ on these positions. Therefore
their projection on the common coordinates has cross Hamming distance
at least $3-\lfloor h/4\rfloor$.

**Single pairs of vertices.** For $h\notin\{0,4,8\}$ their sum is at
most 88. In fact for $1\le h\le3$ puncture one differing coordinate.
The union has distance at least three, giving $A(10,3)=72$. For
$5\le h\le7$ keep six common coordinates, adding back arbitrary
discarded coordinates if necessary. The two projection sets have
cross distance at least two. Each label occurs at most $A(5,4)=2$
times per vertex. If the first set has size $s$, the second has size
at most $64-v_6(s)$ by the [cube recursion](GLIDES.md). The maximum
of $\min(72,2s)+\min(72,2(64-v_6(s)))$ is 88.
For $9\le h\le11$ retain two coordinates including the common ones.
Since the projected sets are disjoint, the sum is at most $4A(9,4)=80$.

For $h=8$ the three common coordinates likewise give the bound
$8A(8,4)=128$ for a pair of vertices or $8A(8,3)=160$ for a pair of
groups. For $h=4$ the single-pair bound is also 128. Pair the seven-bit
labels along one cube direction. Each label has at most two words,
and a double has antipodal four-bit suffixes. A neighboring label in the
same vertex cannot carry a suffix at distance three from both. The
other vertex must avoid the entire closed neighborhood. Each of the 64
label pairs therefore contributes at most two. The same proof gives
$2^d$ with $d\ge1$ common coordinates and four differing coordinates.

**Two groups with $h=4$.** A common label has at most $A(4,3)=2$
words. For a face of dimension $d$ in the common cube, record the
numbers $s,t$ of labels used by the groups and an upper pair of word
counts. At dimension zero the possibilities are $(0,0;0,0)$,
$(1,0;2,0)$ and $(0,1;0,2)$. Combine two child faces with counts
$s,t$ and $u,w$. Keep only
$$
 s+w,t+u\le2^{d-1},\qquad
 s+u+v_d(t+w),\ t+w+v_d(s+u)\le2^d .
$$
The first condition follows from the edges between children. The
second follows from the closed neighborhoods at the parent. Sum the
two upper pairs componentwise, capping each entry by $A(d+4,3)$.
For fixed resulting label counts discard dominated bounds.
The upper bounds on the sum for $d=1,\ldots,7$ are
$4,8,16,22,44,86,172$.

## Three distinct masks with all distances 4 or 8

At each nonconstant coordinate exactly one of the masks differs from
the other two. Call it a coordinate of that mask. Pairwise distances
are sums of two of these three block sizes. There are just three cases,
also treated when one of the three masks occurs twice in a tetrahedron.

* **4,4,4.** There are three blocks of two bits and five common bits.
  Fix the five common bits. If two groups occur, each must use a
  single label on the two-bit block of the third group, with opposite
  labels between the two. The remaining four bits give at most
  $A(4,3)=2$ words each. If all three occur, each has two blocks fixed
  and at most one word. If only one occurs, it has at most $A(6,4)=4$
  words for a single vertex, or $A(6,3)=8$ for a repeated mask.
  Thus three single vertices give at most $32\cdot4=128$.
  With a repeated mask, if the two singles together exceed 72 they
  occupy at least 19 labels, giving at most $19\cdot4+13\cdot8$.
  Otherwise the group bound gives at most $144+72$.
* **4,4,8.** The blocks have sizes 0, 4 and 4. Fix the three common
  bits. The two groups at distance eight cannot both occur, so at most
  two groups remain, at distance four. The four-common-bit estimates
  above give 16 for single vertices and 22 with a repeated mask,
  per label. These also cover one group alone by $A(8,3)=20$ and
  $A(8,4)=16$.
* **4,8,8.** Call the groups $X,Y,Z$ with $X,Y$ at distance four.
  Their blocks have sizes 2, 2 and 6. Fix the one common bit. On the
  block belonging to $Y$, let $Z$ use $s$ labels and on the block
  belonging to $X$, let it use $t$. Then $X,Y$ have at most $4-s,4-t$
  respective choices on those blocks. The sum per common bit is at most
  $$
    \min(P,x(4-s)+y(4-t))+\min(72,zst).
  $$
  Here $x,y$ are 16 for singles and 20 for a repeated group, by the
  remaining eight bits. For $Z$ the remaining six bits give $z=4$ for
  a single and 8 for a repeated group. The common bit already limits
  the group to $A(10,3)=72$. Use $P=64$ for two singles $X,Y$ and 86
  otherwise by the six-common-bit estimates. Maximizing over $s,t$
  from zero to four gives 80 for three singles and 94, 94, 104 when
  repeating $X,Y,Z$, respectively. Multiply by two.

## Putting the cases together

A triangle with any distance outside $\{0,4,8\}$ contributes at most
$88+72$. One or two groups give at most 172, and the remaining triples
give at most 160 by the preceding calculation.

For a tetrahedron a distance outside $\{0,4,8\}$ costs at most 88
on that pair. If the opposite masks differ, add at most 128. Otherwise
there is a repeated mask. Three equal masks already give at most
$144+72$. Two pairs of equal masks with that exceptional distance give
two disjoint bounds of 88. In the remaining case there are two singles
and a repeated group. If either single has exceptional distance to the
repeated group then the opposite masks differ. Otherwise combine the
larger single with the repeated group for at most 172, and add at most
44 for the smaller single.

If all distances are in $\{0,4,8\}$, one or two groups are already
covered, as are three groups by the repeated cases above. Four distinct
groups give at most $\lfloor4\cdot160/3\rfloor$ by summing the faces.

Run **python3 triangles.py** to replay the recursion and numerical
bounds. After XOR normalization of the first mask to zero, the other
three have eight possible column types. The checker enumerates all
$\binom{18}{7}=31824$ multisets of 11 columns and all triangular faces.
