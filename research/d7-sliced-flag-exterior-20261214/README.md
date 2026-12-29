# Sliced penultimate Voronoi flags in dimension seven

**Unrestricted density:** \(\Delta_7<0.318601781967\). This improves the
reported Hashimoto bound \(0.3186119621983869\) by more than \(10^{-5}\);
see the [7D benchmark history][benchmark] and [Hashimoto's preprint][hashimoto].
The comparison uses the reported endpoint; it does not assert an independent
replay of Hashimoto's package. The [Li pointwise Voronoi crop][li] at
\(R^2=8/5\) is the explicit imported input.

## Orthogonal last-coordinate credit

Use unit balls, saturate the packing, and partition each Voronoi cell by
nearest-point flags as in the [full 6D flag proof](../d6-full-flag-exterior-20261214/).
For barycentric weights \(\lambda_0,\dots,\lambda_7\) of each flag, the
squared norm of an actual point is at least that of the corresponding reference
point. The reference flag has orthogonal increments of squared length
\(a_j-a_{j-1}\), \(a_j=2j/(j+1)\).

Put \(Q=a_6=12/7\), \(G=a_7-a_6=1/28\), \(w=\lambda_7\), and
\(S=\sum_{j=0}^5(Q-a_j)\lambda_j\). The reference component along the unit
vector in direction \(v_6\) is \((Q-S)/\sqrt Q\).
The orthogonal last increment contributes the separate squared term \(Gw^2\).
Consequently the squared norm is at least
\[
  (Q-S)^2/Q+G w^2.
\]
We take credit for both terms on the same cells; we do **not** add the old
projection-only exterior fraction to this new fraction.

## Exact volume by slices

Partition \(w\in[0,1]\) into 2,048 equal intervals. On a slice \([s,s']\)
choose a rational \(\delta>0\) such that
\[
   \delta<Q,\qquad (Q-\delta)^2>Q(R^2-G s^2).
\]
The replay obtains \(\delta\) by subtracting a strictly upper rational
rounding of the square root from \(Q\); its exact inequality is checked for
every slice. Set \(z_j=\lambda_j\) for \(0\le j\le5\). Throughout this slice
the region \(z\ge0,\ \sum z_j\le1-s',\ \sum (Q-a_j)z_j\le\delta\)
belongs to the barycentric simplex and is strictly exterior. It can therefore
be counted across the full slice width.

To integrate the region, set \(x_j=\delta/(Q-a_j)\) and \(b=1-s'\).
The auxiliary simplex with intercepts \(x_j\) has volume
\(\prod_j x_j/6!\). The linear function \(\sum z_j\) takes the seven
distinct values in \(X=\{0,x_0,\ldots,x_5\}\) at its vertices. Its
normalized upper tail above \(b\) is
\[
 \rho(b)=\sum_{x\in X} \frac{(x-b)_+^6}{\prod_{y\in X,\ y\ne x}(x-y)}.
\]
Indeed this is the sixth divided difference of \((x-b)_+^6\). The
integral representation for divided differences is obtained by iterating the
fundamental theorem of calculus on the standard simplex; the sixth derivative
here is \(6!\,\mathbf 1_{x>b}\) almost everywhere. Equivalently one can
smooth the positive-part power first and pass to the limit by bounded
convergence. The divided difference is then the normalized tail volume.
The arithmetic replay independently evaluates each tail both by the product
formula and by the nested divided-difference table.

Thus the certified exterior fraction in a 7D flag is at least
\[
 f=7\sum_{[s,s']}(s'-s)(1-\rho(1-s'))\prod_{j=0}^5 x_j
  =0.0004380039650961465241\ldots .
\]
The normalization uses the standard barycentric 7-simplex volume \(1/7!\).

## Conversion

Li's pointwise certificate gives cropped-cell volume at least
\(\omega_7/B\), \(B=0.318741391960\). The exterior fraction gives cropped-cell
volume at most \((1-f)\) times the cell volume. Thus every local ratio of
ball to cell volume is at most \(B(1-f)\). Uniform boundedness of the cells
in a saturated packing transfers the same bound to upper density. The exact
fraction satisfies
\[
  B(1-f)=0.3186017819664812550\ldots<0.318601781967.
\]
Run <code>python verify.py</code> (standard library only). The script checks
all slice inequalities and both evaluations of the simplex tails, then
compares the final density with the ceiling and the reported Hashimoto
endpoint using exact rational arithmetic.

[benchmark]: https://leapsinbounds.org/constants/sphere-packing-7/
[hashimoto]: https://doi.org/10.5281/zenodo.25161938
[li]: https://github.com/Felpix-Studios/sphere-packing/tree/c575eb63575aa1634cbf98afc3a47627136a9fce/preprints/D5-D7
