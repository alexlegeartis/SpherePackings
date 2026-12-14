# A full Voronoi flag exterior bound in dimension six

**Unrestricted upper bound.** The density of every packing of congruent balls in
\(\mathbb R^6\) is strictly less than **0.400340437136745**. This improves the
reported value **0.4003404371814636** attributed to Hashimoto, Zenodo v1.0.1,
[doi:10.5281/zenodo.25161938](https://doi.org/10.5281/zenodo.25161938), in the
[6D benchmark history](https://leapsinbounds.org/constants/sphere-packing-6/).
The comparison is against the reported upper bound, not a replay of Hashimoto's
certificate. The [Li pointwise Voronoi crop bound][li] is an explicit input,
as in our [earlier projection certificate](../voronoi_flags_6_7_20261202/).
No lattice hypothesis is used.

## Flag geometry

Work with a saturated unit-ball packing. For a flag of nested closed Voronoi
faces of codimensions \(0,\dots,6\), let \(p_i\) be the nearest point of the
\(i\)-th face to the cell's centre \(p_0=0\). Nestedness and the closest-point
inequality give \(p_i\cdot p_j\ge |p_i|^2\) for \(i\le j\).
On the \(i\)-th face, \(i\) independent active Voronoi bisectors give
\(i+1\) packing centres, including the origin, at common distance \(|p_i|\)
from \(p_i\). All pair distances are at least 2, so the centroid identity
gives \(|p_i|^2\ge a_i=2i/(i+1)\). Coning each face from its chosen point
over its facets partitions the cell into the nondegenerate flag simplices
up to null boundaries. If the chosen point lies on a facet, the corresponding
cone lies in that facet and does not contribute full volume.

Choose reference vectors \(v_i\) having mutually orthogonal increments of squared
length \(a_i-a_{i-1}\), with \(v_0=0\). For all nonnegative barycentric weights
\(\lambda_i\) with sum one, the above entrywise Gram comparison gives
\[
  \left|\sum_i\lambda_i p_i\right|^2\ge
  \left|\sum_i\lambda_i v_i\right|^2 .
\]
Thus any reference volume fraction outside the \(R^2=167/100\) crop works
uniformly on every flag. We now retain the full quadratic form rather than
replacing the norm by one projection.

## The full reference exterior fraction

Let \(Q_0=a_6=12/7\), \(D_j=Q_0-a_j\) for \(0\le j\le5\), and \(L=Q_0-R^2\).
Use \(y_j=D_j\lambda_j\), \(S=\sum_j y_j\), \(w_j=y_j/S\). The squared norm of
the reference vector is
\[
 Q_0-2S+S^2K(w),\qquad
 K(w)=\sum_{i,j=0}^5 \frac{w_iw_j}{\max(D_i,D_j)}.
\]
Let \(\delta(w)=L/(1+\sqrt{1-LK(w)})\), the smaller positive solution
of \(2S-K(w)S^2=L\). Here \(K(w)\le 1/D_5\) and \(L<D_5\).
For \(0\le S<\delta(w)\) the reference vector is strictly outside the crop.
This entire radial interval is in the original barycentric simplex, since
\(\sum_j\lambda_j\le S/D_5\le\delta(w)/D_5<1\). Under \(y_j=D_j\lambda_j\),
the normalized fraction of the original flag simplex certified exterior is
therefore at least
\[
 f=\frac{\mathbb E[\delta(w)^6]}{\prod_{j=0}^5D_j},
\]
where \(w\) is uniform on the standard simplex \(\sum w_j=1\). This follows by
integrating \(S^5\) in the \(y\)-orthant and dividing by the barycentric
simplex volume \(1/6!\).

Write \(b_0=1/D_0\) and \(b_j=1/D_j-1/D_{j-1}>0\) for \(1\le j\le5\).
Then \(K=b_0+\sum_{j=1}^5 b_j T_j^2\), with \(T_j=\sum_{i=j}^5w_i\).
The \(T_j\) have joint constant density \(5!\) on \(1\ge T_1\ge\cdots\ge T_5\ge0\).
For the unnormalized integral of the \(k\)-th power of \(\sum_{i\ge j}b_iT_i^2\)
on \(0\le T_5\le\cdots\le T_j\le1\), denote the value by \(C_{j,k}\).
Scaling the inner integration to \(T_j\) gives the finite recurrence
\[
 C_{6,0}=1,\quad C_{6,k}=0\ (k>0),\qquad
 C_{j,k}=\frac{\sum_{m=0}^k\binom{k}{m} b_j^{k-m} C_{j+1,m}}{2k+6-j}.
\]
It follows that \(\mathbb E K^k=5!\sum_{m=0}^k\binom{k}{m}b_0^{k-m}C_{1,m}\).

Finally set \(x=LK/4\). Then \(\delta=(L/2)c(x)\), where the Catalan series
\(c(x)=1+x c(x)^2\) is the branch with \(c(0)=1\). All its coefficients are
nonnegative, and \(0\le x<1/4\). Truncating \(c(x)^6\) at degree 45 supplies
a rational lower bound \(f_{45}\le f\) without any numerical tail estimate.
The exact rational replay checks these coefficients both by convolution and
by their closed formula, and independently checks the low moments by
integrating monomials on the \(w\)-simplex. It gives
\[
 f_{45}=2.8254413271898957813\ldots\cdot10^{-7}.
\]

## Conversion to density

Write \(\omega_6\) for the unit-ball volume. The pinned Li certificate bounds
the cap union in every cropped Voronoi cell, giving
\(|P\cap B_R|\ge \omega_6/B\) with the outward constant
\(B=0.400340550250618\). Our exterior bound instead gives
\(|P\cap B_R|\le (1-f_{45})|P|\). Hence \(\omega_6/|P|\le B(1-f_{45})\)
for every saturated cell. Summing over the cells and letting the observation
window grow gives the same bound on packing density: cells have uniformly
bounded diameter, so the boundary loss is negligible. Any packing can be
extended to a saturated one without decreasing its upper density.

Run <code>python verify.py</code> (Python standard library only). It checks
\[
 B(1-f_{45})=0.40034043713674443719\ldots<0.400340437136745
\]
using fractions throughout. The decimal shown is for readability; the last
inequality and the strict comparison with the published Hashimoto decimal are
checked as exact rational inequalities. This replay covers the new exterior
argument and its endpoint; it does not rerun Li's large pointwise checker.

[li]: https://github.com/Felpix-Studios/sphere-packing/tree/c575eb63575aa1634cbf98afc3a47627136a9fce/preprints/D5-D7
