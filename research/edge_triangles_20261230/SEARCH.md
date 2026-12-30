# Search design and selection

All steps on this page are exploratory. [verify.py](verify.py) needs
only the local witnesses, the previous project code and the arithmetic
libraries. The comparison uses the [previous December 30 endpoints](../weighted_lines_20261230/bounds-1-96.csv).
The scope of the experiment is exactly the 48 unrestricted dimensions
with a matrix harmonic seed in that directory.

## Proposing the spherical certificates

The normalized zonal basis gives a tridiagonal matrix $J$ for
multiplication by $t$ in orthonormal coordinates in dimension $N=n+1$.
Its off-diagonal entries are

$$
 \sqrt{\frac{(j+N-2)(j+1)}{(2j+N-2)(2j+N)}}.
$$

Let $b$ be the vector of basis values at 1. Its squared coordinates
are the harmonic dimensions. At cap threshold $c$ consider the leading
block of $H=J-cI+\ell(J^2-cJ)$ with $\ell=0$ or $1$. Compute the square
before truncating the last row and column. The stationary direction
$H^{-1}b$ comes from varying the constant coefficient of
$(t-c)(1+t)^\ell g(t)^2$ at fixed $g(1)$. Search nearby degrees, round
in zonal coordinates, and keep only polynomials that pass the exact
sign and coefficient checks. At each smaller radius we can also try
the next larger radius's polynomial.

The grid denominator is 400. For each of the three weight types in
[the proof](PROOF.md), try exponents $L$ from $\lfloor0.08n\rfloor$
through $\lfloor0.24n\rfloor-1$. Compute the smallest required coefficient
of $(2-d)^L$ for the grid bounds, comparing the shapes at $d=1.21$.
Conservative extra cells in this proposal are optional. The proof
covers all edge cells independently of how the exponent was chosen.

## Angular and radial search

The [numerical search](search.py) starts from the old rational witness.
It uses the original scale, support, powers, three Chebyshev coordinates
and harmonic degrees. The [previous search notes](../weighted_lines_20261230/SEARCH.md)
give the basis conversion. The control arm enforces a nonpositive cyclic
sum on every triangle. The relaxed arm adds up to ten nonnegative price
coefficients. In the taper coordinate $u$ the first two price shapes are

$$
 u^2(1-u)^6(u-u_*)^2,\qquad u^2(1-u)^6.
$$

Both apply to weight type $(0,0)$. For $(12,0)$ and $(0,8)$ add
$u^p(1-u)^2(u-u_*)^2$ and $u^p$. Here $u_*$ estimates the first
nearly active interior radial constraint of the seed on a 601-point
grid, with fallback 0.34. A squared factor lets the charge vanish
near a tight radial constraint.

We normalize $H(0)=1$. Together with the matrix blocks and the Laguerre
coefficients, prices enter linearly when their coefficients include the
mass. Clarabel solves a sequence of semidefinite problems with a linear
density objective times $\beta$ and a quadratic penalty for motion from
the seed. We rescale the price variables by their radial coefficients.
We refine local maxima of the angular tests on the cube, including a
separate negative cosine grid. Further cuts come from radial maxima
on the two half-lines. A second projection corrects the angular
blocks at fixed prices. [radial_fit.py](radial_fit.py) then varies the
Laguerre coefficients, mass and center by HiGHS with successive tangent
cuts for the Schur complement. This stage includes the full radial
cost of the selected prices.

The old cyclic sign is tested again without the charges. If no useful
violation is found, the candidate can enter as **harmonics** only by
passing the old full proof after removing all charges. To enter as
**shared edge** it must pass the new proof and supply a strictly positive
rational triangle. Failed signs in the initial trials led to additional
searches around the offending points, larger safety margins, and repeated
radial fits. Numerical tolerances can differ between these repairs.

## Retained comparisons

The [paired table](pairs.csv) reports both arms, including losses, for
every retained pair. The arms share the same starting witness, basis
and radial degree. A trial produced by the relaxed arm may finish with
an ordinary harmonic certificate. The method column records that
distinction. This is a deterministic search with follow-up choices made
after inspecting results. Counts of wins are descriptive.

| Series | Dimensions | Search settings |
| --- | --- | --- |
| main | 46–93 | $\beta=0.2$, up to 22 or 23 steps |
| short | 47, 58, 73, 79, 82 | $\beta=0.016$, up to 24 steps |
| long | 47, 58, 73, 79, 82 | $\beta=0.72$, up to 24 steps |
| local | 58 | $\beta=0.003$, up to 23 steps |
| fine | 50, 71, 72 | Same angular matrices as main, smaller radial margin |

The five follow-up dimensions are precisely those where neither main
arm beat the reference. The fine fits address small gaps when comparing
the radial limits. They use a radial margin of $2.8\cdot10^{-9}$.
The main series used an initial angular margin of $2.4\cdot10^{-8}$
below 73D, $9\cdot10^{-9}$ in 73–81D and $4\cdot10^{-9}$ above.
The first batch included 73, 79 and 82 with the larger margin.
These are proposal settings. The files preserve the accepted coefficients
and the replay does not rely on reconstructing solver iterates. Pilot
runs, including alternative degrees, are outside this comparison.

For each dimension, take the best retained certificate of each proof
method and repeat the radial fit at degree 151. This gives another
48 ordinary and 28 shared-edge witnesses. Each file in degree151
specifies the parent file, proposal margin and only the four radial
fields that change. The replay verifies the parent choice and repeats
the mathematical checks with the new coefficients.

The dual nodes come from physical and Fourier constraints active in
radial linear programs. For one extra node, the linear equations leave
a one-parameter family of weights. Moving to a feasible endpoint can
eliminate one node. The exact [dual proof](CONTROL.md) reconstructs all
the weights from the retained nodes and rational target. Targets were
selected after the primal searches. They are sufficient for separation
and have no claim to be optimal.

## Optional reproduction of the search

Use the proof environment plus SciPy, highspy and clarabel. Versions
used here were 1.18.1, 1.15.1 and 0.11.1 respectively.
Use a local checkout of [J. Urban's sp2](https://github.com/JUrban/sp2/tree/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/sprint/a18)
at revision fcd7f658e7b1b15bf1811608e59fe8775300dc1a.
The earlier helper checks hashes of the Fekete projector and its check
module. The following examples require unused output paths.

~~~bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python search.py 51 --sp2 /path/to/sp2 --iterations 23 --out /tmp/edge51.json
python search.py 51 --sp2 /path/to/sp2 --iterations 23 --control --out /tmp/control51.json
python search.py 76 --sp2 /path/to/sp2 --start main/relaxed/n76.json \
  --degree 151 --radial-margin 1.3e-8 --out /tmp/edge76.json
~~~

The command writes a complete certificate only after proof checks.
Search paths and solver outcomes can depend on the numerical libraries.
For a stable reproduction of all claims use the [replay](README.md#replay).
