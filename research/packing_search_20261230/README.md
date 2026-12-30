# Searching for gains above 1% in dimensions 1–96

30 December 2026 · [Original research log](https://github.com/alexlegeartis/SpherePackings/blob/9eb9ca66d7c6a0ad017e519c9a32eb2ab6613f1c/research/packing_search_20261230/README.md) · [Research catalog](../CATALOG.md) · [Current bounds](../../BOUNDS.md)

This search found no denser packing. The benchmarks are the [general chronology](../../records/chronology.csv) and [lattice table](../../records/lattice-lower.csv) at 6d671bb. The target ratio of squared densities in one dimension is above $10201/10000$.

| Dimensions | Result and scope |
|---|---|
| 78 | [Occupancy at most 9/13](E6.md) and density at most 12/13 of the reference for full $\Gamma_{72}$ layers on scaled $E_6^*$ with integral phases or small perturbations, for arbitrary omissions and periods |
| 1–96 | [Volume screen](screen.csv) excludes 1,005 of 4,560 transitions for the simplex diameter guarantee in codimension $k$ with $k+1$ layers |
| 20–21, 44–46, 68–71 | [Formula ceiling](PROJECTIONS.md) reached from the specified even unimodular parents of dimensions 24, 48 and 72 with affinely independent labels |
| 86–89 | [Best ratio one](replay.txt) within eight MW92 orbits, with extra product restrictions in 86–87D |
| 86–87 from 90–91 | [No 1% gain](sections.txt) from the tested projections of those orbits onto sections |
| 83 | [Thirty shift triples](layers.txt) and neighborhoods excluded under the edge restrictions below |
| 49–52 | [5,048 coefficient tuples](layers.txt) fail the first test for a common shift formed from five known shifts |

The [39D model](../mixed_neighbors39_20261229/A11.md) needs 5,814 occupied sites at the given scales. The later [level test](../packing_alternatives_20261230/LEVELS.md) tightens its ceiling from 7,080 to 6,977. See the [expanded orbit search](../packing_alternatives_20261230/MW.md) for 86–89D.

## Free shifts in 83D

For ten extensions of one edge in the [finite model](../packing_outlook_20261230/targets.py), try three starts each. Linearize six distances and the normal determinant in 240 horizontal coordinates. [t83.npz](t83.npz) contains rationalized shifts and one MW80 point per edge. Exact exclusions use only those witnesses.

Let $G$ be the MW80 Gram matrix, $c_0=0$ and $c_i=(10^9\,\mathrm{phase}_i+\mathrm{tilt}_i)/(41\cdot10^9)$. Take $p_{ij}$ from `points` in lexicographic pair order. Squared minimum fourteen requires

$$q_{ij}\ge h_{ij}=14-\|c_j-c_i-p_{ij}\|_G^2.$$

Any witness suffices. Put $M_{ij}(q)=(q_{0i}+q_{0j}-q_{ij})/2$ with $q_{ii}=0$. Matching the record requires $\det M(q)\le26.35188894955\ldots$. To improve by more than 1%, with reference squared center density $R_{83}$, require

$$\det M(q)<\frac{(7/2)^{83}}{41^{12}R_{83}(101/100)^2}=25.83265263166\ldots.$$

* If $M(q)^{-1}$ has nonpositive off-diagonal entries and nonnegative row sums, $\operatorname{tr}(M(q)^{-1}M(h))$ has nonnegative coefficients in the edge variables and is at most three. All thirty matrices $M(h)$ are positive definite. AM–GM on the eigenvalues gives $\det M(q)\ge\det M(h)\ge27.28456545796\ldots$, at most 98.276% of the reference density.
* For arbitrary angles with $q_{ij}\le6$, check all 64 corners of each box $h_{ij}\le q_{ij}\le6$. All are positive definite, with minimum determinant $26.71958319\ldots$. Convexity of the positive definite cone and concavity of log determinant extend the bound throughout each box.
* With each shift perturbed by at most $r=0.003$, subtract $4(13/4)r+4r^2$ from the lower bounds since each witness length is below $13/4$. For $q_{ij}\le23/4$ the 1,920 corners now give minimum determinant $26.45070965\ldots$.

Six of ten starting quadruples have another dependence modulo 41. At $q_{ij}=3.7$ a combination of two positive shifts and one negative has total square below 8.937 in all eighteen associated tests. Unrestricted shifts remain open.

## Fractional combinations in 49–52D

Take five rows $P$ from the last [quaternionic entry](../p48n_hurwitz_20261122/results.json). Test $t=aP/(2d)$ with $0\le a_i<d$. For sixteen denominators between 5 and 41 sample 320 tuples each with fixed seed. The gcd filter leaves 5,071 trials and deduplication leaves 5,048 distinct $(d,a)$, possibly representing coincident points on the torus.

For the witnesses in [p48.npz](p48.npz) the maximum squared distance is $86/25$. The triangle inequality keeps depth strictly below four within radius $29/200$ of each sampled shift. The [common construction](../packing_outlook_20261230/README.md) requires depth above four. Unsampled combinations and other gluing rules remain open.

## Reproduction

Run here with assertions enabled, NumPy, SymPy, python-flint, Node.js and G++ with OpenMP. `bounds.py` rewrites `screen.csv`. `e6.py` runs two parent checks in a temporary directory. `layers.py` checks the saved witnesses independently of the optimizer.

~~~bash
python -B bounds.py
python -B layers.py
python -B e6.py
python -B sections.py
OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=5 python -B scan.py
~~~

The default scan covers 88–89D. For all four dimensions the following version needs tens of gigabytes of memory. Use `--parts 8` to reduce peak memory by revisiting triples.

~~~bash
OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=5 python -B scan.py --wide --parts 1
~~~

See the logs for [bounds](bounds.txt), [layers](layers.txt), [E₆](e6.txt), [sections](sections.txt) and the [scan](replay.txt). The search uses [recovered isometries](../packing_outlook_20261230/normals.py) and adjacent project files.
