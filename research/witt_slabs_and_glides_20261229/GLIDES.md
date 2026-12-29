# A sharp density bound with real glides and movable planar layers

Take radius one and split space into 12 horizontal coordinates and $d$
normal coordinates. At each occupied normal point $p$ use a single layer
$$
  (2\mathbb Z^{12}+C_p+u_p)\times\{p\},
  \qquad C_p\subset\{0,1\}^{12},\quad u_p\in\mathbb R^{12}.
$$
The code and translation can vary independently across layers. Write
$w_p=|C_p|$. Minimum distance two requires binary distance four, hence
$w_p\le144$. Densities here are upper center densities.

| Dimension | Hypothesis on normal points | Sharp upper bound |
|---|---|---|
| 13 | line, mutual separation at least 1 | $9/256$ |
| 14 | plane, mutual separation at least 1 | $25/(384\sqrt3)$ |
| 15 | subset of $D_3/\sqrt2$ | $1/(16\sqrt2)$ |
| 16 | subset of $D_4/\sqrt2$ | $1/16$ |

In the first two rows the separation hypothesis holds automatically
if each nonempty layer has **at least 94 words**. More generally, to
guarantee separation, only pairs at distance less than one need both
weights at least 94 or sum greater than 188. Thus an improvement in 14D
within this model would require a pair at distance less than one, with
one weight at most 93 and sum at most 188.

This extends the [two-phase triangular bound](../../constructions/dim14/THEOREMS.md)
to real offsets and arbitrary separated normal sets, including aperiodic
ones. See also the [earlier two-bank planar argument](../sphere156_witt_weighted_normal_and_saturated_20261127/README.md)
and [real-offset pair bound](../dim13_two_binary_stocks_exact_20261127/README.md).
The restrictions on the horizontal periods, on having a single glide
per layer, and on the normal points are part of the statements.

## Two layers

Use $A(n,d)$ for maximum binary code size. The inputs below are in
[Brouwer's table](https://aeb.win.tue.nl/codes/binary-1.html), using
$A(n,3)=A(n+1,4)$ by parity extension and puncturing. In particular
$A(12,4)=144$ and [$A(13,4)=256$](https://ir.cwi.nl/pub/6915/6915D.pdf).

Absorb the nearest integer vector to the relative glide into the second
code by XOR. Write the absolute residuals as $(1-a_i)/2$, with
$0\le a_1\le\cdots\le a_{12}\le1$ after permutation. The minimum
squared horizontal separation between layers is exactly
$$
 H=\tfrac14\sum_i(1-a_i)^2+f,\qquad
 f=\min_{x\in C,\,y\in C'}\sum_{i:x_i\ne y_i}a_i.
$$
This follows by minimizing in each coordinate modulo two. The squared
normal distance must be at least $4-H$.

### A criterion for unit separation

Suppose the two weights sum to more than 188 or are both at least 94.
Then $H\le3$.

* Fix the three heaviest coordinates and puncture coordinate 1.
  In each of eight cells each code has length eight and distance at
  least three. Total weight exceeds $8A(8,3)=160$, hence in some cell
  a cross pair differs on at most two of the eight bits. Therefore
  $f\le a_1+a_8+a_9$.
* Project instead onto the seven heaviest coordinates. Each occupied
  prefix has one or two suffixes since $A(5,4)=2$. A shared prefix gives
  $f\le a_1+\cdots+a_5$. Adjacent prefixes in opposite codes, one
  carrying two suffixes, give $f\le a_1+a_4+a_5+a_{12}$. Indeed,
  puncturing coordinate 1 leaves at least three suffixes in the two
  lists together. Since $A(4,3)=2$, a cross pair has remaining distance
  at most two.

To see that one of these alternatives applies, suppose both fail. Let
$S,T$ be the disjoint occupied prefix sets, of sizes $s,t$. A double
prefix in $S$ avoids the closed one-neighborhood of $T$, and conversely.
A lower bound $v_d(k)$ on the size of the closed one-neighborhood of a
$k$-set in the $d$-cube is given by $v_0=(0,1)$ and
$$
 v_{d+1}(k)=\min_{i+j=k}
 \big[\max(v_d(i),j)+\max(v_d(j),i)\big],\qquad 0\le i,j\le2^d .
$$
Split the cube on the last bit to get this recursion. The weight over
$S$ is at most $s+\min(s,144-s,128-v_7(t))$. Interchange $s,t$ for
the other weight. Over all $s+t\le128$ the maximum sum of these bounds
is 188 and the maximum of their minimum is 93, a contradiction.

With the first inequality and either of the alternatives for $f$,
the upper envelope for $H$ has maximum three, as checked below.

### A stronger bound for a heavy pair

Suppose the sum exceeds 256. Then $H\le3$, with equality only if every
residual is a half. Moreover
$$
 \sum_i a_i\ge4 \quad\Longrightarrow\quad H\le31/12.
$$
Use the following three simultaneous inequalities.

1. $f\le a_{11}+a_{12}$. Otherwise the cross distance is at least three
   and adjoining opposite marker bits contradicts $A(13,4)=256$.
2. $f\le a_3+a_4+a_5$. Some prefix on the seven heaviest coordinates
   carries more than two suffixes in total. Apply $A(5,4)=2$.
3. $f\le a_1+a_2+a_3+a_{12}$. Project onto the heaviest nine bits.
   This projection is injective within each code. If all cross
   distances here were at least two, each occupied vertex of the
   9-cube would have at most one occupied neighbor. Any such neighbor
   must be in the same code and have the complementary three-bit
   suffix. Two of them would be at distance two with equal suffixes.
   Each empty vertex has at most eight occupied neighbors, since the
   suffixes of its neighbors within one code have distance at least
   two and $A(3,2)=4$. Counting edges between occupied and empty gives
   at most 256 occupied vertices, a contradiction.

The exact finite calculation in **glides.py** works for both pair
estimates. The ordered $a$ form a simplex with vertices given by strings
of $j$ trailing ones, $0\le j\le12$. Split according to which linear
bound is least and intersect with the optional halfspace $\sum a_i\ge4$.
On each piece the objective is strictly convex, so any maximizer is a
vertex. With $k$ nonzero barycentric weights and one variable for the
least linear bound, a vertex needs $k$ independent tight constraints
besides normalization. The checker enumerates all choices and solves
the systems over the rationals. The unique maximizing vector in the
unrestricted heavy case is zero.

## Movable planar layers

Extend the normal points to a maximal one-separated set in the plane,
giving extra points weight zero. Triangulate by Delaunay triangles,
resolving cocircular faces by any triangulation. Saturation gives
circumradius at most one, so angles are at least $\pi/6$ and the largest
angle $\gamma$ is between $\pi/3$ and $2\pi/3$. Normalize area by
$A_0=\sqrt3/4$. For sides $p,q$ at $\gamma$, set $m=pq$. The area ratio is
$R=2m\sin\gamma/\sqrt3\ge1$.

Charge a triangle $\sum_i w_i\theta_i/(2\pi)$ using its three interior
angles. At the target weighted intensity $800/(3\sqrt3)$, the required
area in units of $A_0$ is
$$
 B=\frac{3}{400\pi}\sum_i w_i\theta_i\le27/25 .
$$

**Nonobtuse triangles.** If $\sum w_i\le400$, the deficits from 144 sum
to at least 32. Each angle is at least $\pi-2\gamma$, so
$$
 B\le 1+\tfrac{12}{25}(\gamma-\pi/3)/\pi
 \le 2\sin\gamma/\sqrt3\le R .
$$
The middle inequality follows from the chord of sine on $[\pi/3,\pi/2]$.

If $\sum w_i>400$, every pair is heavy. In each horizontal coordinate,
the three pairwise shortest distances between the glides modulo one sum
to at most one, by ordering the three points around the circle. Thus
the three sums of $a_i$ together are at least 12. Some pair has sum
at least four. By the heavy pair bound the longest side $c$ satisfies
$c^2\ge 4-31/12=17/12$. If $R\le27/25$ then $m\le27/25$ and
$|\cos\gamma|>7/20$. Since $p,q\ge1$, $p^2+q^2\le1+m^2$.
In the nonobtuse case
$$
 c^2\le1+m^2-\tfrac7{10}m<17/12 ,
$$
a contradiction.

**Obtuse triangles.** A deficient one has $R<B\le27/25$, so
$\cos\gamma<-7/20$ and $c^2>27/10$. Transfer its deficit of at most
$2/25$ to the neighbor across $c$. The opposite angle $\theta$ in that
neighbor satisfies $\theta\le\pi-\gamma$ by the Delaunay condition,
and $\sin\theta\ge c/2$ by its circumradius. The product $m'$ of its
two enclosing sides exceeds $8/5$. Otherwise
$c^2\le1+(m')^2-7m'/10\le 61/25$. Its area ratio therefore exceeds
$(8/5)\sqrt{(27/10)/3}>33/25$. This pays for its own charge and up
to three incoming deficits, since $27/25+3(2/25)=33/25$.

Summing recovers the weight of each interior point. All edges have
length at most two and all transfers cross one edge, so a square of
side $L$ costs only $O(L)$ in boundary errors by unit separation.
Dividing the weighted intensity by $2^{12}$ proves the 14D claim.
The [triangular Hamming–Witt construction](../../constructions/dim14/README.md)
attains it.

## Other normal dimensions

On a line, unit separation immediately gives the claimed bound.
Alternate the 144-word code with its all-half translate at integer
heights for equality.

In a regular unit tetrahedron order the four weights
$w_1\le w_2\le w_3\le w_4$. If the sum exceeds 512, then
$w_3+w_4>256$. We must have $w_2+w_3\le256$, since three pairwise
all-half glides modulo one are impossible. Thus $w_1+w_4>256$.
The top layer has all-half glide to all three others. Those three
can therefore be placed on the same binary grid after integer shifts.
Their binary radius-one balls are disjoint by distance at least three,
so the total is at most $\lfloor4096/13\rfloor+144=459$, impossible.

Average over translates of the tetrahedron with vertices
$000,110,101,011$ divided by $\sqrt2$, padding with zero in dimension
four. Give absent sites zero weight. The mean is at most 128, including
in the limit over growing boxes. The two normal site intensities are
$\sqrt2$ and $2$. Equality examples are given for
[15D](../../constructions/dim14/THEOREMS.md) and
[16D](../witt_and_perfect_banks_20261127/README.md).
