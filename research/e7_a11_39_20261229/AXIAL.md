# Arbitrary stacks over 708 selected sections of dimension 38

Use the 40-dimensional lattice $L$ in the [adjacent atlas](../nonisometric_packing_atlas/dim39_42_20261229/) with Gram matrix $G$ and $J=3G^{-1}$. Write dual vectors as integer rows of pairings. Their Gram matrix is $J/3$. For each of the 118 normals $u$ from `sections.json` and each $k=0,\ldots,5$, choose the lexicographically first signed shortest dual vector $v$ with $uJv^\mathsf{T}=k$. Both normals have squared length 10 in $J$. Put
$$
K=L\cap u^\perp\cap v^\perp,\qquad
B=\begin{pmatrix}10&k\\ k&10\end{pmatrix},\qquad D=\det B=100-k^2.
$$

**Result.** Fix any of these 708 choices. Place arbitrarily many full translates of $K$ at arbitrary real heights in one more dimension, using horizontal shifts from $K^*$. Distinct translates can have equal heights. For squared minimum $\mu\ge109/20=5.45$ the upper center density is at most the [39D reference](README.md). No periodicity or constant layer spacing is assumed. The 708 tests are a sample of normal pairs. They need not be mutually inequivalent.

## Geometry

The two normals span a primitive rank-two sublattice of $L^*$. Otherwise an extra point in their span can be reduced to coefficients in $[-1/2,1/2]$, with $J$-norm at most $15/2$, below the minimum 10. Consequently the pairing map from $L$ onto $\mathbb Z^2$ is surjective. A basis of its kernel and lifts of the two unit vectors form a basis of $L$. The orthogonal projections of these lifts onto the normal space have Gram $3B^{-1}$. This gives
$$
\det K=3^8 D/9=729D.
$$
The driver exhibits a vector of squared norm six in each section, so $\mu\le6$. For a stack to improve the reference, the asymptotic mean height increment would have to be below
$$
g=g_k(\mu)=\sqrt{30/D}\,(\mu/6)^{39/2}.
$$
Indeed $(\mu/4)^{39/2}/(27\sqrt D\,g)=\delta_0$. An estimate that every $p+1$ consecutive layers span at least $pg$ gives at most $T/g+O(1)$ layers in any height interval of length $T$. Counting lattice points in horizontal boxes with uniform boundary error gives the asserted upper density.

## Exhausting the shifts

Every element of $K^*$ lifts by orthogonal projection from $L^*$ because $K$ is primitive. Describe a lift $w$ by
$$
c=(wJ)_{0:8}\bmod3,\qquad (x,y)=wJ(u,v)^\mathsf{T},
$$
using the first eight entries for $c$. They determine all of $wJ\bmod3$. The code verifies the matrix identity using $J_{0:8,0:8}^{-1}$ modulo three. Thus the label determines $(x,y)$ modulo three. Two lifts with these same three data differ by an element of $L$ perpendicular to both normals, so their projections give the same translate of $K$.

By subtracting a closest integral combination of $u,v$ we can assume $|x|,|y|\le5$ and $|x-y|\le10-k$, using the inequalities for the three directions $u,v,u-v$. Keep one sign and retain boundary ties. The label and pair $(0,0,0)$ give the trivial class. The program treats **28,482,051 nontrivial cases**, including ties, over the whole sample.

Write $d$ for the squared distance of a projected translate from $K$ and $F=10(x^2+y^2)-2kxy$. Any witness $w$ with the required data gives
$$
3D\,d\le D\,wJw^\mathsf{T}-F.
$$
The verifier tries a signed shortest dual vector, then differences of two such vectors, using the label and the two pairings to index the second vector. For a difference the $J$-norm is $20-2w_1Jw_2^\mathsf{T}$. Every successful test thus gives an explicit upper bound on $d$ by integer arithmetic. The 30,240 signed shortest vectors are regenerated from the Gram matrix. The exact enumeration and its coefficient bounds are implemented by `shell.cpp` and `verify.py` in the atlas.

## Finite distance tests

The map from projected classes to the normal pair modulo $B\mathbb Z^2$ is additive. Multiplying the two entries by the adjugate of $B$ and reducing modulo $D$ provides keys for the group. For every depth threshold retain both signs of each key for which the witness search did not already prove the required upper bound. This gives a superset of the possible differences above threshold. The verifier checks that zero is absent and excludes a clique of the stated size in the corresponding graph. The first vertex can be fixed at zero. Thus in every collection of that size at least one pair has squared horizontal distance at most the stated threshold.

| $k$ | Number of layers | Threshold |
|---|---:|---:|
| 0 through 5 | 2 | $h=6-30/D$ |
| 0 | 3 | $27/5$ |
| 1 or 2 | 3 | $11/2$ |
| 1 through 5 | 4 | $16/3$ |

For $k=3,4,5$ the following extra checks sharpen the four-layer bound. Any difference of depth greater than $11/2$ has a representative with $c=0$ and pair in
$$
E=\{\pm(3,0),\pm(0,3),\pm(3,3)\}.
$$
For each sum of two elements of $E$ outside $E$, with label zero, the program verifies depth at most $26/5$. The zero sum is immediate. The check uses the displayed pairings directly, without reduction. The four-clique exclusion at threshold $16/3$ includes all keys of $E$ in its graph.

Take four consecutive layers. If an adjacent pair has depth at most $11/2$, their total span is at least
$$
\sqrt{\mu-11/2}+2\sqrt{\mu-h}
$$
when the radicands are nonnegative. Otherwise all three successive differences have representatives in $E$. If every pair had depth greater than $26/5$, then every two-step sum would again be in $E$, and hence also the three-step sum. This contradicts the four-clique check. In this case the span is at least $\sqrt{\mu-26/5}$ in the interval where this test is used.

## Covering the interval of radii

A threshold $b$ for $p+1$ layers gives the span test $\sqrt{\mu-b}\ge pg$. For each $k$ use the following breakpoints. The two-layer test applies from the upper breakpoint to 6.

| $k$ | Lower breakpoint | Upper breakpoint |
|---:|---:|---:|
| 0 | — | 5.77 |
| 1 | 5.6 | 5.765 |
| 2 | 5.6 | 5.755 |
| 3 | 5.6774 | 5.73 |
| 4 | 5.654 | 5.70 |
| 5 | 5.62 | 5.65 |

For $k=0$ use the three-layer test from 5.45 to the upper breakpoint. For all other $k$ use the four-layer threshold $16/3$ up to the lower breakpoint. Between the two breakpoints use the three-layer test for $k=1,2$ and both sharpened four-layer inequalities for $k=3,4,5$. Each left side is concave, and $pg$ is convex. [bounds.py](bounds.py) verifies both endpoints of every interval by integer and rational operations, including the comparison of the sum of two radicals. The [driver](axial.py) and [witness search](axial.cpp) verify the finite hypotheses. Run both commands from the [main note](README.md) to reproduce the argument.
