# A survey of possible improvements in 1–96D

30 December 2026 · [Original research log](https://github.com/alexlegeartis/SpherePackings/blob/9eb9ca66d7c6a0ad017e519c9a32eb2ab6613f1c/research/packing_outlook_20261230/README.md) · [Research catalog](../CATALOG.md) · [Current bounds](../../BOUNDS.md)

The [nested construction](CHAIN.md) recovers fifteen known densities in dimensions 53–67. The [family-specific bounds](LIMITS.md) constrain several alternatives. The gains below are conditional targets. See the later [Barnes–Wall](../bw_nonlinear_20261230/README.md), [depth and projection](../packing_search_20261230/README.md) and [alternative layer](../packing_alternatives_20261230/README.md) studies for follow-up tests.

## Scope of the comparison

The [96 rows](dimensions.csv) compare the [general lower catalog](../../LOWER_BOUNDS_1_96.md) with the [chronology](../../records/chronology.csv). The survey used revision d9d967a. The generated upper column follows [upper.csv](../../records/upper.csv). A `project_credit` of one means that the final chronology entry credits Alexey Kravatskiy, in 54 dimensions at the survey date. Comparisons are within one dimension. A 1% increase multiplies squared center density by $1.01^2$. The 26D reference uses the lower endpoint of a [narrow interval](../kummer26_20261225/). A strict new claim must beat its upper endpoint.

[Henry Cohn's MIT archive](https://dspace.mit.edu/entities/product/d8a88a76-3fa7-4b75-89ef-ea71a0e05b77) covers 1–48D. The [25 December snapshot](../cohn_listing_20261225/) credits this project in 14, 29, 31 and 33–38D. For 49–96D see the [source review](../covering_and_deep_cosets_20261115/PRIORITY.md) and subsequent certificates. Independent priority remains outside this comparison. The [upper table](../../records/UPPER.md) records equality in 1–4, 8 and 24D, subject to the [4D dating note](../../records/METHODS.md#exact-values).

## Shared code for 53–64D

A replacement of 1,024 labels by 1,035 compatible ones would gain 1.0742% throughout. Seventeen cosets of a six-dimensional space would gain 6.25%. The [65,536-vertex graph](graph.json) checked in [switches.py](switches.py) provides a finite starting point. The [proof](CHAIN.md) explains the distance criterion, minimum number of replacements and separate coloring problem in dimensions 65–67.

## A tetrahedron over MW80 in 83D

Use squared depth $d_L(x)=\min_{p\in L}\|p+x\|^2$. For [MW80](../mw80_tilt_20261212/) the shifts $0,u,-uJ$ with $I+J+J^2=0$ give three differences of depth $d_0=10.3321595027\ldots$. Set $h=14-d_0$. With $c_0=0$ and edge squares $h_{ij}$ require $d_L(c_i-c_j)\ge14-h_{ij}$ and positive definite $M_{ij}=(h_{0i}+h_{0j}-h_{ij})/2$. For a gain above 1% require

$$\det M < \frac{(7/2)^{83}}{41^{12}2^{81}\,1.01^2}=25.83265263166\ldots.$$

For every nonzero integer $z$ with $z^TMz<14$ test $d_L(\sum z_ic_i)\ge14-z^TMz$. It suffices to enumerate $z_i^2<14(M^{-1})_{ii}$. With equal edges $a$ the determinant is $a^3/2$, requiring depth above 10.2755141105 on all six edges. At $a=3.70$ the next two shells require 6.60 and 2.90. Conditional gains are 2.00% here, 3.35% for six edges at depth $d_0$, and 1.2844% for five edge squares $h$ and one 4. [targets.py](targets.py) lists the checks. The choice $-uJ^2$ fails at $z=(-1,1,1)$, with horizontal sum zero and vertical square below 14.

## A common shift in 49–52D

Use the [quaternionic certificate](../p48n_hurwitz_20261122/) with $2U=I+X+Y+XY$. Try real $t$ and shifts $t,tU,tX,tY$ with normal Gram matrix

$$s\begin{pmatrix}2&1&0&0\\1&2&1&1\\0&1&2&0\\0&1&0&2\end{pmatrix},\qquad s=39/40.$$

The doubled quaternion coordinates are $(2z_0+z_1,z_1+2z_2,z_1+2z_3,z_1)$. The normal square is $2s$ times the quaternion norm. Norms at least four already exceed six in normal square. The unit symmetries leave six tests.

| Shift | Count | Required depth |
|---|---:|---:|
| $t$ | 1 | 4.05 |
| $t(I+X)$ | 1 | 2.10 |
| $t(3I+X\pm Y\pm XY)/2$ | 4 | 0.15 |

A successful shift gains $s^{-k/2}-1$ in $48+k$ dimensions, or 1.27%, 2.56%, 3.87% and 5.19%. In 52D alone take $s=0.995$ and test depths $6-2sj$ at norms $j=1,2,3$. In 49D a 1% gain requires depth above 4.0394079. [Quarter periods](../p48_quarter_depth_20261127/) have depth at most four. The 2,400 closest vectors at a half period of depth four form an antipodal spherical 2-design. Some projection in any unit direction is at most $-1/\sqrt{12}$, so depth after moving distance $r$ is at most $4-r/\sqrt3+r^2$. This excludes $r\le1/\sqrt3$.

## Limits of a projection guarantee

For two adjacent layers, parent squared minimum $m$, squared covolume $D$ and maximum loss $b$, the guaranteed squared center density is $4b((m-b)/4)^n/D$, maximized at $b=m/(n+1)$. In codimension two with three affinely independent labels the parallelogram area is at most $\sqrt3 b/2$, so replace $4b$ by at most $27b^2/4$, maximized in the product at $b=2m/(n+2)$.

| Dimension | Parent | Maximum gain from this guarantee |
|---:|---|---:|
| 23 | Leech | 0% |
| 46 | $P_{48}$ | 0.69636% |
| 47 | $P_{48}$ | 0% |
| 71 | $\Gamma_{72}$ | 0.27191% |
| 79 | MW80 | 0.000038% in the continuous relaxation |
| 90 | MW92 | 0.00523% |
| 91 | MW92 | −0.17943% |

See the [discrete 79D maximum](../scoped_density_obstructions_round16_20261124/78-79-mw-phase/PROJECTION.md). Actual short-vector geometry, more labels or other constructions can change the conclusion. Additional targets include 5,814 sites in 39D and over 75.75% occupancy on scaled $E_6^*$ in 78D. See also the [14D triangle bound](../../constructions/dim14/THEOREMS.md) and the [limits in 33D, 35D and 86–96D](LIMITS.md).

## Reproduction

Run here with assertions enabled, Python 3, NumPy, Node.js 18+, C++17 and OpenMP. Keep the adjacent certificate packages available.

~~~sh
python3 -B ../lower_bounds_1_96_20261122/verify_table.py
python3 -B atlas.py
python3 -B targets.py
python3 -B chain.py
python3 -B switches.py
python3 -B bw.py
python3 -B mw92.py
python3 -B normals.py
g++ -O3 -march=native -std=c++17 -fopenmp -Wno-return-type depth.cpp -o /tmp/packing-depth
OMP_NUM_THREADS=12 /tmp/packing-depth
python3 -B banks.py
~~~

See the [run log](replay.txt) and the separate [MW92 replay](../mw92_cyclic_93_96_20261128/). The 96-row comparison checks agreement of source tables. Geometric proofs have their own verifiers.
