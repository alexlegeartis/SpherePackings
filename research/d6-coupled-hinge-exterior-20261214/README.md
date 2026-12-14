# Coupling Voronoi hinges and full flag volume in dimension six

**Unrestricted density:** \(\Delta_6<0.400340361025\). This improves
[our previous 6D upper bound](../d6-full-flag-exterior-20261214/)
by \(7.61\times 10^{-8}\) and the [reported Hashimoto bound][benchmark]
\(0.4003404371814636\) by more than \(7.61\times 10^{-8}\).
It changes the geometric comparator on a forced positive fraction of each
cell's volume rather than increasing the order in the previous exterior
integral. The [Li pointwise Voronoi crop][li] is still the explicit
external input.

## Shared ridge geometry

Take a two-face \(F\) of an actual saturated 6D Voronoi cell; let
\(Q=26/15\). A terminal vertex of \(F\) with squared distance to the central
packing centre below \(Q\) is **short**, and all other vertices are **long**.
At a short vertex exactly seven affinely independent sites are at the common
radius, including the central site. There are at least seven by the active
rank. There cannot be eight: translated to the vertex, any pair has strictly
negative dot product since their distance is at least 2 and \(Q<2\).
A nontrivial affine dependence would give the same vector as positive sums
on disjoint sides, with strictly negative cross dot product.

If \(F\) has a short vertex, it is dual to five affinely independent sites.
An incident edge of a short vertex is similarly dual to six sites, and the
two remaining normals at the short vertex are the in-plane projections of
the two off-hinge sites. The sum of squared edge excesses above 4 in the
seven-site simplex is at most \(49Q-84=14/15=:E\), by the centred distance
identity. Let \(b\) be the squared circumradius of the five hinge sites and
\(c\) the squared circumradius of the six sites on a transition edge.

The [convex circumradius argument](../d4-d5-coupled-flag-exterior-20261214/)
bounds each circumradius by the single-stretched-edge metric with the same
total excess. For five and six sites these metrics give, respectively,
\(4(8-e)/(20-3e)\) and \((20-3e)/(2(6-e))\) for excess \(e\).
Thus \(b\le212/129<5/3\), \(c\le129/76<12/7\), and the corresponding
circumcentres are the actual nearest-point pivots on the face and the
edge: any additional site tying or beating the radius would violate the
centroid bound for six or seven sites, respectively.
The five-site circumcentre is also in the primal hinge simplex. In
centred coordinates the imbalance vector of squared lengths has norm at
most \(\sqrt{6/5}\,E/5\), and the Gram on the sum-zero hyperplane is
at least \((2-E/2)I\). The coefficient offset of the circumcentre
from the barycentre therefore has norm at most
\(\sqrt{6/5}E/[10(2-E/2)]<1/5\), so all its barycentric coordinates are positive.

## Short turns lie strictly between 72° and 90°

An off-hinge site with distance \(\rho\) from the five-site circumcentre
satisfies \(\rho^2\ge4-b\): take a hinge site with nonnegative dot
product relative to that circumcentre and use separation. Its projected
cutting line in the hinge plane has distance at least
\((2-b)/\sqrt{4-b}\) from the circumcentre. If the two outward unit
normals make an angle of at least 90°, their sum has norm at most
\(\sqrt2\); the squared vertex radius is at least
\(b+2(2-b)^2/(4-b)\). This function increases for \(8/5\le b<2\)
and is \(Q\) at \(b=8/5\), contradicting shortness.

For the other angle direction, let \(F_0\) be the internal edge excess
of the hinge, \(A,B\) the incident excess sums of the two remaining sites,
and \(C\) their mutual excess. The two raw squared norms about the hinge
centroid have the form \(12/5+A/5-F_0/25\), and the raw dot product is
\(2/5+(A+B)/10-F_0/25-C/2\), by averaging the distance identities.
The squared norm of either projection into the hinge span is at most
\(P=(0.45E)^2/(2-E/2)\). Indeed the vector of scalar products with
the five centred sites has norm at most
\((\sqrt{4/5}/2)A+(\sqrt{6/5}/10)F_0\le0.45E\) (use \(B\) for the other site).
This follows by centring the incident-edge vector and the internal
edge-incidence vector, respectively. Divide its squared norm by the
centred Gram lower eigenvalue \(2-E/2\).
After orthogonal projection out of that span, each squared norm is at least
\(12/5-E/25-P>0\) and their dot product is at most \(2/5+E/10+P\).
The ratio is below \(0.3<\cos(72^\circ)\), checked exactly. Hence the
outward turn exceeds 72°.

## Long-flag volume

The turns sum to 360°, so at most four vertices are short and at least one
is long; when both types occur there are at least two transition edges.
A half-triangle on any short edge endpoint has area at most \((Q-b)/4\).
This follows from the actual orthogonal-foot area
\(\frac12\sqrt{(c-b)(|v|^2-c)}\) and AM–GM. There are at most eight such halves.

For a transition edge, let \(e\) be the internal excess of its common
five-site hinge. Then \(b\le4(8-e)/(20-3e)\), while the centroid bound gives
\(c\ge5/3+e/36\). Thus
\[
 2c-b-Q\ge\frac{e(28-15e)}{90(20-3e)}\ge0,\qquad
 \frac12\le\frac{c-b}{Q-b}\le\frac{111}{152}.
\]
The right inequality follows from \(b\ge8/5,\ c\le129/76\).
Writing \(x=(c-b)/(Q-b)\), we obtain \(\sqrt{x(1-x)}>0.443\).
The two long transition halves have total at least \(0.443(Q-b)\) out of
at most \(2(Q-b)\) short area plus the long area. Thus the guaranteed
long fraction is \(443/2443\). A ridge all of whose vertices are long
has fraction one. For each fixed initial chain down to the two-face,
the determinant of its flag simplices has a constant factor times the
two-dimensional half-triangle area (expand in the last two tangent
directions). Hence the area fraction is also a whole-cell flag-volume share.

## Density and replay

Compute the ordinary exterior fraction at terminal radius \(12/7\) and the
long exterior fraction at terminal radius \(26/15\) by the exact full-Gram
moment method of the preceding 6D note, both at \(R^2=167/100\).
For both radii \(Q-R^2\) is below the smallest deficit \(Q-5/3\), so there
is no radial clipping. At order 45 the certified ordinary and long
fractions are \(2.82544132718\ldots\cdot10^{-7}\) and
\(1.33098000313\ldots\cdot10^{-6}\). Replace the ordinary credit by the
larger one on the guaranteed \(443/2443\) fraction, never add both.
Li's pointwise crop constant \(0.400340550250618\) yields the full-cell
bound \(0.40034036102499363257\ldots\).

Run <code>python verify.py</code> (standard library only). It checks the hinge
arithmetic, Dirichlet-moment calculation, exterior and exact decimal endpoint.
It does not rerun Li's native pointwise crop drivers. No lattice hypothesis
is used.

[benchmark]: https://leapsinbounds.org/constants/sphere-packing-6/
[li]: https://github.com/Felpix-Studios/sphere-packing/tree/c575eb63575aa1634cbf98afc3a47627136a9fce/preprints/D5-D7
