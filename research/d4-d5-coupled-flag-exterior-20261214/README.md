# Full and coupled Voronoi flag bounds in dimensions four and five

For arbitrary packings of congruent balls, the certified density bounds are
\[
  \Delta_4<0.627821923471,\qquad
  \Delta_5<0.504437298991825.
\]
They improve the reported Hashimoto bounds \(0.6278220686657682\) and
\(0.5044372989922310\), respectively. See [the preprint DOI][hashimoto] and
the reference histories for [4D][table4] and [5D][table5]. The numerical
comparison is against the reported upper bounds, not a replay of Hashimoto's
certificate. The [Li pointwise crops][li] are explicit external inputs.
Both refinements concern unrestricted density, not lattice-only density.

## 4D: evaluate both flag classes with the full comparator

Use the ordinary nearest-point flag partition of a saturated Voronoi
cell. As shown in our [ridge-weighted flag proof](../d4-ridge-weighted-flags-20261202/),
at least \(43/243\) of each cell's volume belongs to flags with terminal
squared radius at least \(817/500\). The ordinary comparator's squared
terminal radius is \(8/5\). For both classes keep the whole nested Gram
comparator, whose entries are \(a_{\min(i,j)}\) with \(a_i=2i/(i+1)\)
before the terminal index. For a terminal squared radius \(Q\), write
\(D_j=Q-a_j\), \(L=Q-R^2\), with \(R^2=3/2\).
Here \(L=D_{n-1}\), \(n=4\), for each of the two values of \(Q\).
In deficit coordinates \(y_j=D_j\lambda_j=S w_j\), the exterior radius is
\[
 \delta(w)=\frac{L}{1+\sqrt{1-LK(w)}},\qquad
 K(w)=\sum_{i,j=0}^{n-1}\frac{w_iw_j}{\max(D_i,D_j)}.
\]
The entire radial interval \(S<\delta(w)\) is feasible because
\(\delta(w)\le L\le \min D_j\). As in the
[6D full flag calculation](../d6-full-flag-exterior-20261214/), this certifies
the exterior fraction \(\mathbb E[\delta(w)^n]/\prod_jD_j\). The same
ordered-simplex moment recursion works with \(n-1\) order statistics;
we truncate the nonnegative \(n\)-fold Catalan series at order 45.
This remains a lower bound when the series is evaluated at its convergence
endpoint, by monotone convergence. Exact replay gives the two lower
bounds \(p=0.00033353353506518894\ldots\) and
\(q=0.00069109079821187700\ldots\).
The cell exterior fraction is thus at least \(p+(43/243)(q-p)\),
substituting the better bound on long flags without double counting.
Multiplication by Li's 4D crop constant \(0.628071145232134\) gives the
strict ceiling above.

## 5D: bound the two transition radii jointly

Start with the exact geometric result in the [sharp-square proof](../d5-sharp-square-hinge-20261202/):
on a two-face of a 5D saturated Voronoi cell with a short vertex
(\(|v|^2<17/10\)), all short turns lie in \((72^\circ,90^\circ)\).
There are at most four short vertices, at least two short–long transition
edges, and the ordinary pivots on that face and on its transition edges
are the affine feet. This also establishes the area-to-cell transfer for
each fixed initial flag. Use the same threshold \(Q=17/10\).

We strengthen the radius estimates used to pay for each transition.
For \(h\) affinely independent sites, take one at the origin and use the Gram
matrix \(G\) of the \(h-1\) edge vectors from it. Let \(d\) be the vector of their
squared lengths. Their squared circumradius equals
\[
  \frac14d^\top G^{-1}d=\sup_{u\in\mathbb R^{h-1}}(d^\top u-u^\top G u).
\]
Both \(d\) and \(G\) are affine in the squared edge excesses above 4. The
radius is therefore convex in these excesses. On the simplex of nonnegative
excesses with sum at most \(e\), its maximum is at the regular metric or at a
metric with one stretched edge of squared excess \(e\).
For \(h=4,5\) and \(e\le6/5\) these endpoint Gram matrices are positive
definite: realize the stretched pair at distance \(2\sqrt{x}\) on an axis,
\(x=1+e/4\), with the other \(h-2\) points forming a regular simplex of
squared circumradius \(z=2(h-3)/(h-2)\) in transverse coordinates. Displace
its centroid in one further orthogonal direction by \(\sqrt{4-x-z}>0\).
All unstretched squared distances are then 4. The entire Gram simplex
is positive definite by convexity. The squared circumradius at this endpoint
is \(x+(2-x)^2/(4-x-z)\) by equating squared distances from the centre on the
centroid displacement axis. For \(h=4,5\), respectively, this gives the
increasing upper bounds \((12-e)/(8-e)\) and \(4(8-e)/(20-3e)\).

For a transition edge, let \(b\) be the squared radius of its parent's
dual tetrahedron and \(c\) the squared radius of its dual five-site
simplex. Let \(e\) be the tetrahedron's own edge excess. Both simplices are
subsets of the same short six-site configuration, whose total excess
is \(\le6/5\). The improved upper bounds and the centroid lower bound give
\[
  \frac32\le b\le\frac{12-e}{8-e},\qquad
  \frac85+\frac e{25}\le c\le\frac{68}{41}.
\]
In particular
\[
 2c-b-Q\ge\frac{e(7-4e)}{50(8-e)}\ge0,
 \qquad
 \frac12\le\frac{c-b}{Q-b}\le\frac{65}{82}.
\]
The upper bound follows by maximizing in \(c\) and minimizing in \(b\).
For \(x=(c-b)/(Q-b)\), this implies \(\sqrt{x(1-x)}>0.405\).
The long half-triangles at the two transitions thus have total area
at least \(0.405(Q-b)\), while the at most eight short halves have total area
at most \(2(Q-b)\), exactly as in the original area argument. Therefore
at least \(81/481\) of each cell's flag volume is long. A face with no short
vertex has all its flag volume long and needs no transition argument.

On long 5D flags, apply the full comparator formula above with \(Q=17/10\),
\(R^2=169/100\), \(n=5\). Here \(L<\min D_j\), so there is no clipping.
The rational exterior fraction on those flags exceeds
\(3.6942710147937195\ldots\times10^{-10}\). The proof gives no credit on short
flags, and the long fraction already counts the whole contribution
on its disjoint flag simplices. Multiplying the resulting crop-to-cell
factor by \(0.504437299023206166\), the [pinned Li endpoint][li5], yields
the stated strict ceiling.

<code>python verify.py</code> (standard library only) verifies the moment
arithmetic and both rational endpoint comparisons. The proof does not rerun
the imported pointwise crop drivers. Saturation and uniformly bounded cells
justify passing from the cell inequalities to all-packing upper density.

[hashimoto]: https://doi.org/10.5281/zenodo.25161938
[table4]: https://leapsinbounds.org/constants/sphere-packing-4/
[table5]: https://leapsinbounds.org/constants/sphere-packing-5/
[li]: https://github.com/Felpix-Studios/sphere-packing/tree/c575eb63575aa1634cbf98afc3a47627136a9fce/preprints
[li5]: https://github.com/Felpix-Studios/sphere-packing/blob/c575eb63575aa1634cbf98afc3a47627136a9fce/preprints/D5-D7/data/D5/endpoint-2026-11-25.json
