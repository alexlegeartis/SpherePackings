# Discovery and selection

This study had three questions. Can a single moment improve the weight assigned to common neighbors? Can the four-point separation improve it again? How much survives retraining the angular matrices in both packing problems? The reported experiments are exploratory. We selected settings and targets after seeing earlier outcomes. The rigorous statements use [independent arithmetic checks](replay.py) on the retained certificates.

## Fixed comparisons

For each of the 48 unrestricted cases with a harmonic seed we read the previous winner from the [shared-edge table](../edge_triangles_20261230/bounds-1-96.csv). In 24 cases that winner used an ordinary cyclic sign. We refitted its radial variables once as a comparison. The other 24 cases each give a three-way comparison.

* **Count.** Reuse the spherical polynomial table and the original polynomial majorants of the edge sums.
* **Moment.** Use the same polynomials and the first lifted coordinate. Set the parameter $\theta$ of Proposition 2 to zero.
* **Tetrahedron.** Use the additional term from the pairwise height difference in Lemma 1. Set $\theta$ to the certified positive value.

For each weight keep the same envelope exponent $L$. Both new stages use the same integer $b$ and layer mesh. The interval upper bounds for the weights are those of the previous study. We hold fixed the short support and the edge prices including their coefficients. In all three fits the variables are the Laguerre coefficients, the column at the origin and the mass. We recompute the Schur cost as a rational number.

[The layer data](caps.csv) give the ratios $C_{\rm moment}/C_{\rm count}$ between 0.4454 and 0.5857. The ratios $C_{\rm tetrahedron}/C_{\rm moment}$ are between 0.9823 and 0.9977. These describe the edge term alone. The gains in overall density are much smaller. We do not extrapolate them to other degrees or dimensions.

## Transfer across dimensions

The [weighted-lines directory](../weighted_lines_20261230/) supplied 48 unrestricted and 54 lattice seeds with the required matrix blocks. We used one paired experiment per seed. The trial and control share scale, support, powers, spherical harmonic degrees, initial matrices and Laguerre degree. We retain the previous sparse degree lists for lattices. The common-neighbor polynomials still live on the sphere in ambient dimension $n+1$ for both scopes.

The numerical model extends the [preceding search](../edge_triangles_20261230/SEARCH.md). The trial has up to ten nonnegative price terms with weights $(0,0),(12,0),(0,8)$. The angular test evaluates the difference between the two sides of equation (4) in the note. For a lattice, only even angular degrees occur, so the nonnegative cosine interval suffices. The radial model uses the factor 2 for a line and 4 for an oriented displacement. Both arms use 21 cut iterations, with proximal parameter 0.42 in the unrestricted case and 0.15 for lattices. The initial margin is $1.5\cdot10^{-8}$ below dimension 72 and $5\cdot10^{-9}$ otherwise.

The model projection and spherical polynomial search are numerical. After projection we rationalize the matrices. If the search finds no positive uncharged triangle, it drops the charges and the verifier requires the ordinary cyclic sign everywhere. When charges are used, the verifier checks both the adjusted sign everywhere and a strictly positive uncharged sum at a specific triangle.

The exact angular checker rejected nine initial unrestricted candidates. We reran the angular projection with added samples at the troublesome cells in the controls for 69, 81 and 92, and in both arms for 87, 88 and 89. These samples are in the hints function of [discover.py](discover.py). The margin used for that projection was $2\cdot10^{-8}$. The 89D trial needed another projection at $5\cdot10^{-8}$. Each replacement passed the full angular and radial checks. The extra samples do not enter the proof. The paired comparisons consequently measure achieved performance under adaptive numerical repair.

## Radial precision and dual nodes

All retained fits have radial degree 151. A first linear program uses the Fekete projector, norm-scaled rows, point separation and supporting planes for the quadratic perspective. A second linear program uses variables $m(z-z_0)$ centered at the preliminary solution. Scaling the residuals allows much tighter feasibility targets. The conversion stores dyadic Laguerre coefficients with denominator dividing $2^{290}$ or $2^{500}$. Coefficients of the angular blocks, center and mass are rational. The arithmetic replay can reject candidates even when the solver reports convergence.

The fixed comparisons were sensitive enough to require several choices of residual tolerance and correction scale. Some attempts gave a solver error or failed the strict ray proof. For each stage we retain the smallest verified endpoint among the completed variants, including trials where the improvement was marginal. The numerical settings can differ between stages. In the trained experiment 202 files use a successful correction. Both lattice fits in 84D retain the first degree-151 solution after correction failures. The same selection rule applies to the final table across verified candidates and the previous endpoint.

Active constraints suggest dual nodes. Given 152 proposed nodes, we test an exact rational target inside the gap and reconstruct the weights. With 153 nodes a one-dimensional null space allows us to set an endpoint weight to zero and remove its node. We tried different targets, active sets and mixtures of the two comparison matrices where appropriate. A failed search is inconclusive. The finite check needs only the nodes, the rational floor and the specified generator matrices and edge costs. There is no assumption of strong duality, no use of floating-point weights and no claim that the floor is optimal.

## Optional regeneration

[search-settings.csv](search-settings.csv) records the settings of the retained numerical proposals. Each row supplies the dimension, mode, additional command arguments and the endpoint to check. These arguments do not affect proof replay. Some intermediate projection and solver histories are omitted. Library versions, threading and pivot choices can change a generated witness.

Use a local checkout of [J. Urban's sp2](https://github.com/JUrban/sp2/tree/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/sprint/a18) at revision fcd7f658e7b1b15bf1811608e59fe8775300dc1a. The earlier refit module verifies both imported file hashes. Alongside the proof environment we used SciPy 1.18.1, highspy 1.15.1 and clarabel 0.11.1. Use unused output paths outside the proof directory.

~~~bash
python -m pip install scipy==1.18.1 highspy==1.15.1 clarabel==0.11.1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
python discover.py 73 tetrahedron --sp2 /path/to/sp2 --out /tmp/fixed73.json
python discover.py 71 trial --lattice --epsilon 1.6e-11 --sp2 /path/to/sp2 --out /tmp/line71.json
~~~

The output includes the full verified candidate and possible dual nodes. The modes count, moment, tetrahedron and harmonics refit the previous unrestricted kernel. The modes control and trial retrain the matrices. The latter two accept --lattice. A complete distribution can be rebuilt with the [bundle script](bundle.py) and an unused output path.
