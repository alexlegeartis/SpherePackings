# A displaced Mordell–Weil layer in 81 and 82 dimensions

The same point of the 80-dimensional torus gives two lattices. Relative
to the preceding [81D half-period](../mw80_half_coset_81_20261123/) and
[82D A2 section](../l80_a2_section_20261122/), the density gains are
**4.42987904%** and **5.79774476%**, rounded down.

| Dimension | Squared minimum | Gram determinant | Occupied density at least |
|---:|---:|---:|---:|
| 81 | 14 | $41^{12}h$ | 3.11676686777472220e-17 |
| 82 | 14 | $41^{12}3h^2/4$ | 9.70200425175655943e-18 |

Here
$$
h=\frac{4579174090717082502073273949270688}
{1248465982684631656274363363363249}=3.6678404972\ldots
$$
and the exact squared center density is $(7/2)^n$ divided by the Gram
determinant. The exact values and search counts are in [results.json](results.json).

## Construction

Use row coefficients in the Gram matrix $G$ of the
[parent certificate](../mw80_half_coset_81_20261123/) for the curve
$y^2=x^3+t^{42}+1$ in characteristic 41. The parent lattice $L$
has squared minimum 14 and Gram determinant $41^{12}$. The replay
verifies the polynomial sections, their intersection pairings, the row
span and determinant. The lower bound 14 follows from the height
formula for a nonzero section, as explained in the parent certificate
and [Schütt and Shioda](https://arxiv.org/abs/0907.0298).

Write $u$ for the row in [shift.json](shift.json) divided by its
denominator, and $J$ for the integral rotation in [basis.json](basis.json).
The checks $JGJ^T=G$ and $I+J+J^2=0$ make it a lattice isometry
of order three. In an orthogonal two-plane take $e,f$ of squared lengths
$h$ and inner product $-h/2$. Adjoin $(u,e)$ and $(uJ,f)$ to
the parent. Omitting the second new generator gives the 81D lattice.

For integers $a,b$, the normal squared length is
$h(a^2-ab+b^2)$. The six vectors at value 1 of this integral form
give the shifts $\pm u,\pm uJ,\pm uJ^2$ modulo the parent. Value 2
is impossible modulo 3. The six at value 3 give the orbit of
$u-uJ$ under sign and rotation. The two exact searches certify

$$
\operatorname{dist}(u,L)^2=14-h,\qquad
\operatorname{dist}(u-uJ,L)^2\ge5.
$$

Since $3h+5\ge14$ and $4h\ge14$, every nonzero displacement has
squared length at least 14. Equality already holds in the parent.
Orthogonal projection gives the stated determinants. The verifier
also computes both determinants directly from the full rational Grams.

## Search and proof

An order-41 isometry suggested torus classes with unusually few close
points. Starting from a class of squared depth 10 with 246 nearest
points, the search displaced the shift in directions where these
contacts impose weak constraints. Successive linear programs included
nearby points of squared distance 12 as they became relevant. Local
perturbations improved the best trial. Solving the resulting system
of equidistance equations gave a rational center with 81 affinely
independent nearest points. The proof uses the final rational data
independently of these numerical steps.

The two 40-row matrices $P,M$ in the basis file have orthogonal
spans. Their integral row lattices together have index $2^{40}$ in
the parent. Modulo two their images coincide and have rank 40. Thus
all parent rows, exactly once, are
$$
 (xP+yM)/2,\qquad xP\equiv yM\pmod 2.
$$
Indeed these half-sums are integral and supply exactly $2^{40}$
cosets of the direct sum. The two quadratic costs in these coordinates,
with the projected shifts added, sum to four times the desired squared
distance. Subtracting an even integer row from a projected shift only
changes the choice of parent representative.

For a target $R$, at least one cost is at most $2R$. The code
tries both orders, enumerates that side first and indexes its possible
partners by the required parity. A prefix tree records the least
accumulated cost in each subtree. The partner search uses this as a
lower bound and retains all compatible pairs with combined lower
bound at most $4R$. All leaves are rechecked with rational arithmetic
in the original Gram. For the primary shift 104 pairs survive this
filter and exactly 81 are tight. For the second shift there are no
survivors at the chosen threshold.

### Arithmetic of pruning

[prepare.py](prepare.py) computes rational LDL decompositions and
checks the factorizations. For a half Gram $H$ and reduced shift $c$,
Cauchy gives $|x_j+c_j|^2\le46(H^{-1})_{jj}$ whenever the full
cost of this half is at most 46. Since $|c_j|\le1$, the computed
integer bounds on $|x_j|$ suffice. Each is at most 127.

With $S=2^{19}$, the intercept and off-diagonal coefficients
of each LDL linear form are rounded to the nearest multiple of
$1/S$. The diagonal coefficient is exactly one. The error in the
scaled form is at most half of one plus the sum of the later
coordinate bounds, rounded up to an integer $E$. For a computed
scaled form $a$ and pivot $d$, the integer lower bound is
$$
  \lfloor 2^{12}d\rfloor\max(0,|a|-E)^2,
$$
in units of $2^{-50}$. All pruning compares lower bounds to
downward-rounded scaled targets, retaining equality. The candidate
coordinates are visited by increasing absolute value of the scaled
form. The break at $11S$ is safe since $d\ge1/2$, $E<16384$,
and $(11-16384/S)^2/2>46$. The running centers fit signed 32 bits
by $32S+39\cdot127 S/2<2^{31}$. The largest individual product
$(11S)^2\cdot32\cdot2^{12}$ fits signed 64 bits. Partial sums
are bounded by the scaled target.

## Replay

From this directory run

```sh
python verify.py --threads 16
```

Use Python 3, NumPy, python-flint and g++ with C++20 and OpenMP.
Allow several GB of RAM. Keep Python assertions enabled for the
parent replay. The scripts use a temporary directory, read the
existing parent archive and compile [enumerate.cpp](enumerate.cpp).
Add `--write` to refresh the checked summary, or
`--export DIRECTORY` to write the two full Gram matrices with exact
rational entries. A successful replay ends with both rows and status
`PASS`. The construction gives lower bounds and makes no optimality claim.
