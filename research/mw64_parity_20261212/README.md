# Six lattice sections and a square grid over MW64

Two different subspaces of the same 22-dimensional binary quotient
give the packings below. All seven have **squared minimum exactly 16**.
The gains compare to the preceding verified bounds in the repository.
The 55D row is subject to the source qualification below. [Later sections](../bw64_layers_20261212/SECTIONS.md) improve the 53D and 55D rows and exceed even the printed 55D thesis value. The [triangular grid](../bw64_layers_20261212/) supersedes the square grid in 66D.

| Dimension | Construction | Exact center density | Occupied density at least | Lattice gain | Unrestricted gain |
|---:|---|---:|---:|---:|---:|
| 53 | Eleven normal vectors | $2^{17}/(3\sqrt{3})$ | 1.80721269818777e-10 | 8.7526% | 8.7526% |
| 55 | Nine normal vectors | $2^{17}\sqrt{2/3}$ | 8.75916486807448e-11 | 17.1743% | 16.0770% |
| 56 | E8 section | $2^{18}$ | 7.15476765664397e-11 | 33.6016% | 33.6016% |
| 57 | E7 section | $2^{19}/\sqrt{2}$ | 3.34470898293393e-11 | 68.9941% | 68.9941% |
| 58 | E6 section | $2^{20}/\sqrt{3}$ | 1.78997421060198e-11 | 75% | 75% |
| 59 | D5 section | $2^{20}$ | 1.00746782870387e-11 | 32.2875% | 32.2875% |
| 66 | Nine translates per period | $2^{27}$ | 3.93613508701810e-13 | — | 31.0956% |

All displayed gains are rounded down. The comparison constructions are
the [53D quaternionic extension](../p48n_hurwitz_20261122/),
the [55D lattice](../cross_coset55_20261116/PROOF.md) and
[55D periodic packing](../uneven_layers55_20261122/), Shioda’s MW56,
the [57D lift](../mw56_depth8_split_20261128/), the
[58D and 59D coupled sections](../mw64_jet_parity_20261204/DUAL_NORM2_COUPLED.md)
and the 66D rhombus packing of center density
$2^{30}/(3\sqrt{3}+2\sqrt{7})$. The new grid also improves the
[earlier six-layer packing](../mw64_jet_parity_20261204/LAYERS_65_66.md#66d)
by $100(\sqrt{7}/2-1)\%$, or over 32.28%.

**55D comparison.** Leterrier’s thesis prints a center density of
116783.149646… . The [construction audit](../tilted55_20261116/PROOF.md#external-source-correction)
exhibits a period vector of squared norm 6 where the displayed
construction needs 10. Our center density of roughly 107020 is below
the printed figure. We claim an improvement over the verified
constructions and keep 55D separate in record counts.

## Common parity calculation

Use the narrow Mordell–Weil lattice $M$ of
$y^2+y=x^3+t^{33}$ over $\mathbb F_{1024}(t)$. It has rank 64,
Gram determinant $2^{52}$, and every nonzero height is even and at
least 12. The [parent proof](../mw64_jet_parity_20261204/) gives the
normalization, field arithmetic, and the argument at infinity. See
also [Elkies (1994)](https://doi.org/10.1155/S1073792894000395) and
[Elkies (2001)](https://arxiv.org/abs/math/0011171).

Let $P_0,\ldots,P_{63}$ be the literal height-12 sections in the
parent verifier, with Gram $G$. Their span has odd index
$d=613351949165$, so they give a basis modulo two. For a point $P$
define the tag
$$
  \tau(P)_j=\langle P,P_j\rangle\bmod 2,\qquad 0\le j<22.
$$
The first bit is the least significant. The first 22 principal rows
and columns of G are nonsingular modulo two. The other 42 directions
in the kernel mod two are in the radical of the full Gram, and
$q(P)=\langle P,P\rangle/2\bmod2$ vanishes there. Thus q factors
through the tag. These are all direct matrix checks in [tags.cjs](tags.cjs).

### Excluding height 12

Every height-12 point has polynomial coordinates of degrees 12 and 18.
The parent proof reduces the curve equation by writing $x=A^2+B$
where the powers of B are odd. Write $a=a_6\ne0,c=a_5$ for
coefficients of A. Here the enumeration ranges over **all** 1024
values of c at each normalized a. The parent routines determine the
leading coefficients and solve the two remaining equations of the
form $u^4+u=v$ by complete lookup. All residual odd coefficients
and the trace test are checked. The verifier then recovers y and
checks the original curve equation. Replacing y by y+1 negates a
point, preserving its tag.

For clarity, the reductions in this search use only these symmetries.

* In the parent field notation let $\eta=\theta^{93}$ and
  $\omega=\theta^{341}$, of orders 11 and 3. Substituting
  $t\mapsto\eta t$ and multiplying x by $\omega$ acts on a
  through a multiplier of order 33. Thus exponents 0 through 30
  suffice for a. All 33 actions on tags are included.
* Translating t by $\beta$ changes $a_4$ by
  $a\beta^2+c\beta+a^{-2}\sqrt\beta$. This is a binary linear
  map, so one takes all representatives in a computed complement of
  its image. The required correction to y for $\beta=1$ is
  $\omega+t+t^2+t^4+t^8+t^{16}$. The action fixes the tags of
  the first 22 basis points, hence all tags, since the isometry
  preserves the radical. Conjugation by the order-33 map gives the
  shifts by powers of $\eta$, whose binary span has size 1024.
  This accounts for every translation up to sign.

The enumeration tests 63457 triples of leading coefficients after
these reductions and retains 5292 representatives up to sign. For
each representative, multiplying the 33 actions by the size of the
translation image counts all choices of the leading coefficients.
The total is 44706816 unsigned points and **43659 distinct tags**.
Call the set of those tags D.

In each witness the ten given binary rows span a space S of size
1024 with $q(S)=0$ and $S\cap D=\varnothing$. Then
$L=\tau^{-1}(S)$ has index $2^{12}$ in M and covolume $2^{38}$.
The excluded tags rule out height 12. The value of q rules out
height 14. Consequently the minimum of L is at least 16.

### Full coordinates and a common contact

The extra section $Q=(\omega x_1,y_1)$ has relation
$dQ=\sum_i a_iP_i$, checked against every basis point via the
height pairing. The gcd of d and all the coefficients is one.
Thus Q has order d modulo the literal span and completes it to M.
The [spanning data](spanning.json) also specify a point of height 16
as a sum of a multiple of Q and a combination of the basis points.
The checker verifies its tag is zero and its pairings with all eleven
normals below vanish. This supplies equality in every minimum claim.

## The sections in 53 and 55–59 dimensions

Use S in [normals.json](normals.json). The eleven rows of
`coefficients`, divided by $8d$, give the normal vectors in the
literal basis. Write X for the matrix of twice their pairings with
that basis. The verifier checks the pairings on the full lattice
including Q. The binary lifts of S and the 42 radical directions,
together with all twice-basis vectors, generate the preimage inside
the literal span. The pairings on these generators are integral, and
integer row operations show they generate $\mathbb Z^{11}$. The
preimage has odd index in L. Since twice the pairings on M are
integral, the pairings on L are integral too. They remain onto for
each prefix of the eleven rows.

The first eight normals form a simple-root basis of E8. The first
five, six and seven have types D5, E6 and E7. The ninth normal has
squared length two, with squared length $3/2$ after projection
away from the first eight. For $k=5,6,7,8,9$, the determinant of
the prefix normal Gram is respectively $4,3,2,1,3/2$.
By surjectivity, the orthogonal section of dimension $n=64-k$ has
Gram determinant $2^{76}$ times this normal determinant. Its
center density is therefore $2^{n-38}$ divided by the square root
of the normal determinant.

The search first found invariant subspaces by treating multiplication
of x by a cube root of unity as an action of the four-element field.
To improve the ninth normal, the search reversed the order. It found
E8 configurations among short dual vectors of the kernel of the tag
map, determined which tags they allowed, then searched for compatible
binary subspaces without the invariance condition.

### Three projected vectors for 53D

Project the final three normals orthogonally away from the first
eight. The three projected vectors and their three pair differences
all have squared norm $3/2$. This gives the Gram matrix

$$
\frac{3}{4}\begin{pmatrix}
2&1&1\\1&2&1\\1&1&2
\end{pmatrix},
$$

of determinant $27/16$. The replay checks those six squared lengths
by bordering the E8 Gram and taking ratios of determinants. The
first eight normals have determinant one, so the determinant of all
eleven normals is also $27/16$. The 53D section has Gram determinant
$27\cdot 2^{72}$ and squared center density $2^{34}/27$. The previous
P48n extension had squared center density $3^{53}/2^{55}$.

To find this triple, the search took 192 short dual vectors whose
projections have squared norm $3/2$ and joined two vertices when
their projected inner product was $3/4$. A triangle containing the
ninth normal gave the stated Gram. The 54D prefix falls below the
known 54D bound and is omitted.

## The 66D periodic packing

Use S and the two pairs of rows $(a_1,a_2),(b_1,b_2)$ in
[witness.json](witness.json). Put $a_0=b_0=0$. All fourteen input
rows are independent. At the square-grid site
$\sqrt{2}(i,j)$ place the entire translate with tags
$$
 S+a_{i\bmod3}+b_{j\bmod3}.
$$
Each adjacent-site difference has tag in one of six cosets, given by
the nonzero elements of either binary plane modulo S. All six avoid
D, so these edges contribute at least $14+2=16$. Every other
nonzero displacement to a different tag coset contributes at least
$12+4=16$. Repeating the same coset requires both differences to
be divisible by three, giving squared normal distance at least 18
for distinct sites. Within a site use the minimum of L.

There are nine translates per period of covolume $18\cdot2^{38}$.
The center density is $9\cdot2^{66}/(18\cdot2^{38})=2^{27}$.
Doubling any point over grid index $(1,0)$ gives tag zero, which
is absent at $(2,0)$. Thus the packing contains zero and fails
closure under addition.

## Replay

Run `node verify.cjs` with Node.js 20. The verifier uses the built-in
modules and the pinned parent script. It checks the source hash,
replays the parent and exposes two internal enumeration routines
without changing the original file. Add `--write` to refresh
[sections.json](sections.json) and [results.json](results.json).
The decimal floors use integer square roots and alternating bounds
on Machin’s formula.

For a separate reconstruction of the seven period Grams run
`python export.py DIRECTORY` with python-flint and Node.js available.
Each exported JSON file gives the Gram, a motif in row coefficients
of the period basis, and a vector attaining the minimum. The
reconstruction computes the seven determinants directly by integer
linear algebra.
