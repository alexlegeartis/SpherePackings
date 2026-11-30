# Sphere-packing upper bounds in dimensions 4–7: recovering exterior Voronoi volume

**30 November 2026.** These strict ordinary density bounds apply to all packings, not only lattices.

| Dimension | Kevin Li, as displayed by Cohn | Strict upper bound from the present argument |
|---:|---:|---:|
| 4 | 0.6280711452321331 | **0.628067445** |
| 5 | 0.5044372990232062 | **0.5044372990232055** |
| 6 | 0.4003405502506179 | **0.400340550238716** |
| 7 | 0.3187413919584358 | **0.318741391215996** |

The external comparisons are the unrestricted rows of [Henry Cohn's table](https://cohn.mit.edu/sphere-packing/#31), checked directly on 30 November. These improvements are small, especially in 5–7D. They establish neither any exact optimal density nor independent replacements for Li's certificates. We import Kevin Li's **truncated-cell** theorems from his [29 November release](https://github.com/Felpix-Studios/sphere-packing/tree/9f99d46e7a8e2e9417181bc82629c93f575b9539/preprints), and independently check the new analytic passage and endpoint arithmetic. We do not claim to have rerun his full drivers. The exterior-cone and separated-direction technique in 4D originates in [Bhattacharjee et al., v12, §7.10](https://doi.org/10.20944/preprints202606.0856.v12); the additional Delaunay hinge argument raises one tip in 4D and crosses the certified crop in 5D.

## 1. Which volumes can be added

Scale the packing to minimum centre separation 2. Write `k_n` for the volume of the unit n-ball and `V` for a centre's Voronoi cell translated to that centre. Li bounds `vol(V ∩ B_R) ≥ k_n/u_n`, where safe rational upper enclosures of his explicit truncated-volume quotients are:

| n | R squared | u_n |
|---:|---:|---:|
| 4 | 3/2 | 0.628071145232134 |
| 5 | 169/100 | 0.504437299023206166 |
| 6 | 167/100 | 0.400340550250618 |
| 7 | 8/5 | 0.318741391960 |

See Li's [D4 method and explicit cap quotient](https://github.com/Felpix-Studios/sphere-packing/blob/9f99d46e7a8e2e9417181bc82629c93f575b9539/preprints/D4/README.md) and [D5–7 method and enclosures](https://github.com/Felpix-Studios/sphere-packing/blob/9f99d46e7a8e2e9417181bc82629c93f575b9539/preprints/D5-D7/README.md); the tighter input for 5D uses [his bundled Arb endpoint](https://github.com/Felpix-Studios/sphere-packing/blob/9f99d46e7a8e2e9417181bc82629c93f575b9539/preprints/D5-D7/data/D5/endpoint-2026-11-25.json). The endpoint estimates below are strictly smaller than the underlying exact Li quotients, not just smaller than his rounded advertised ceilings.

It is enough to work with periodic saturated packings: any density can be approached by copying a large cube patch with a fixed-width separation strip, and a periodic packing can be saturated on a sufficiently large period torus. We may enlarge the period before saturation. In the Euclidean lift every Voronoi cell then lies in the closed ball of radius 2 and contains the closed unit ball. If we prove that `vol(V ∖ B_R) ≥ e_n k_n` uniformly, disjointness and averaging over a period give the upper bound `u_n / (1 + u_n e_n)`. In particular, we never add exterior volume already counted by Li.

At any vertex of a bounded n-dimensional Voronoi cell there are at least n independent active bisectors. The n corresponding neighbours and the centre lie on a sphere about the vertex, and all mutual distances are at least 2. The identity for the sum of squared distances of m points on a sphere of radius r, with centroid g and sphere centre o, is `m²(r² − |g-o|²)`. With m=n+1 it gives the ordinary vertex radius lower bound `sqrt(2n/(n+1))`.

## 2. The Delaunay hinge lemma

For n=4,5 every saturated Voronoi cell has a vertex of radius greater than `sqrt(817/500)` or `1.3015`, respectively. Here is the proof, including nonsimplicial Delaunay polytopes.

Triangulate each full-dimensional Delaunay polytope by pulling its vertices in one compatible order (for example lexicographic order on the Euclidean points). On common faces the pulling triangulations agree. Each full-dimensional simplex inherits the circumsphere of its Delaunay polytope; that sphere centre is a genuine Voronoi vertex for every simplex vertex. Choose any simplex incident to the specified packing centre, then any codimension-two face (hinge) of that simplex containing that centre. A transverse two-plane at a relative interior point of the hinge shows that the dihedral angles of its incident simplices sum to 360 degrees. We prove that if all the sphere radii were at or below the claimed threshold, every one of these angles would be strictly between 72 and 90 degrees, which no integer number of angles in that open interval can sum to 360.

Let h=n−1 be the number of hinge vertices, m their centroid, and a,b the two other vertices. For each squared edge length write 4 plus a nonnegative excess. Denote by F the sum within the hinge, by A and B the sums from a and b to the hinge, and by C the excess between a and b. Write E=F+A+B+C. The centroid identity gives `E ≤ (n+1)²r² − 2n(n+1)`; under the two hypothesized radius ceilings this is E≤0.85 for n=4, and E≤0.980481<1 for n=5.

The unprojected squared length `|a-m|²` is `2+2/h + A/h − F/h²`; the dot product of `a-m,b-m` is `2/h+(A+B)/(2h)−F/h²−C/2`. For the dihedral angle project both onto the orthogonal complement of the hinge span. To bound the removed projections, apply the centring matrix `P=I−11^T/h` to the hinge squared-distance matrix. On the zero-sum subspace its centred Gram matrix is at least `(2−F/2)I`, because the matrix for each edge excess has operator norm 1 before multiplying by −1/2 and compressing. The vector of inner products of `a-m` against the centred hinge vertices is one half of `P(row-sums of hinge excess/h − excess-vector from a)`. Thus, since a centred single coordinate has norm `sqrt((h−1)/h)` and a centred two-coordinate edge incidence has norm `sqrt(2−4/h)`, the removed length is at most
`
[ sqrt((h−1)/h) A + sqrt(2−4/h) F/h ] / [2 sqrt(2−F/2)].
`
The bound for b uses B.

* **4D:** removed lengths are at most `(A+F/3)/sqrt(6(2−F/2))` and the analogous expression for B. Their product is at most `(0.85−F/3)^2/[24(2−F/2)] ≤ 0.85²/48` (differentiate on 0≤F≤0.85). Each remaining squared length is at least `8/3−F/8`: at A=0 this follows from `F²/[54(2−F/2)]≤F/72`; the difference as a function of A is increasing. The remaining inner product is at least `2/3−0.85/2−0.85²/48>0`, and at most `2/3+0.85/6+0.85²/48−F/4`. Divide by `8/3−F/8`; the quotient is decreasing in F and at F=0 it is less than 0.309. This is smaller than `cos(72°)=(sqrt(5)−1)/4`.
* **5D:** removed lengths are at most `(sqrt(3) A/4+F/8)/sqrt(2−F/2)` and the analogous expression for B. Their product is at most `(F+A+B)^2/32` by AM–GM, and either squared length at most 1/8. Set H=F+A+B. The remaining inner product is greater than or equal to `(1−E)/2+7H/16−H²/32>0`, and at most `1/2+1/8+1/32=21/32`. Each remaining squared length is at least `5/2−1/16−1/8=37/16`. The angle cosine is at most `21/74 < 3/10 < cos(72°)`.

The dihedral contradictions prove both claims.

## 3. Exterior mass

A Voronoi cell containing the unit ball and an axial point at norm q contains the straight cone from that point to the unit ball's section at axial height 1/q. At heights z∈[R,q] with R≥1, the section radius is `(q−z)/sqrt(q²−1)`. Integrating gives volume at least
`
k_(n−1) (q−R)^n / [n (q²−1)^((n−1)/2)].
`
This portion is exterior to the crop, up to a null boundary, because its axial height is at least R. Its directions have angular distance at most `atan((q−R)/(R sqrt(q²−1)))` from the tip direction. A tip can always be shortened along its ray.

For n=4,6,7 use a maximal separated collection of vertex directions, at separation s=0.1, 0.04, 0.11 respectively. Start with the hinge tip for n=4. For any unit direction w some vertex v has w·v≥1 (the cell contains the unit ball); because |v|≤2, some selected vertex direction is within angle `π/3+s` of w. Here `cos(π/3+s)>1/n` (indeed it is at least `(1-s²/2)/2 − s`). Thus the convex hull of the selected unit directions contains a centred ball of radius >1/n. There must be at least n+2 selected directions: if there are n+1, they form a simplex containing the origin; a barycentric coefficient at most 1/(n+1) implies that the opposite facet is at distance at most 1/n, by taking the facet-normal inner product in the barycentric relation. Fewer points cannot enclose a ball.

* **4D:** use one tip at 1.27828 and five at `sqrt(8/5)`. Their cone direction bounds are <0.055 and <0.043 respectively (use the slope bound above), so the cones are disjoint away from boundaries. The summed exterior volume is greater than 0.0000463: in `π/3 [(q−R)^4/(q²−1)^(3/2)]` per tip use `π>3.14159`, `R<1.224745`, and for ordinary directions `q>1.264911` and denominator <0.465. For the distinguished tip the denominator is <0.634·0.797. These rational substitutions give >0.00004633039. For the normalized exterior bound use `π<355/113` in `k_4=π²/2`.
* **5D:** use the hinge tip 1.3015, crop R=1.3 and `k_4/(5 k_5)=3/16`. A single cone suffices.
* **6D:** choose q=1.3093 and restrict to z≥1.2923, which is above the crop. These tips are available at every vertex by the ordinary radius bound. The slope of each restricted cone is <0.02, and their angular separation is at least 0.04, so use 8 disjoint cones. For the lower bound on volume use `sqrt(q²−1)<0.846` and `k_5/k_6=16/(5π)>1`.
* **7D:** similarly choose q=1.322870 and z≥1.264912. Each slope is <0.055, so use 9 disjoint cones. Here `k_6/(7 k_7)=5/32`.

## 4. Exact comparisons

These calculations use only integer arithmetic after the displayed analytical inequalities. The snippet checks the rational volume bounds and final outward ceilings; it does not verify the imported Li certificates.

```python
from fractions import Fraction as F
assert F("1.27828")**2 < F(817,500)
assert F("1.224745")**2 > F(3,2)
assert F("1.264911")**2 < F(8,5) < F("1.264912")**2
assert F("1.3093")**2 < F(12,7)
assert F("1.2923")**2 > F(167,100)
assert F("1.322870")**2 < F(7,4)
assert F("0.846")**2 > F("1.3093")**2 - 1
assert F("0.775")**2 > F(3,5)
assert F("0.797")**2 > F("1.27828")**2 - 1
assert F("0.634") > F("1.27828")**2 - 1
R = F("1.224745")
outside4 = F("3.14159")/3 * (
    5*(F("1.264911")-R)**4/F("0.465")
    + (F("1.27828")-R)**4/(F("0.634")*F("0.797"))
)
assert outside4 > F("0.0000463")
e = [
    2*F("0.0000463")/(F(355,113)**2),
    F(3,16)*F("0.0015")**5/(F("1.3015")**2-1)**2,
    8*F("0.017")**6/(6*F("0.846")**5),
    9*F(5,32)*F("0.057958")**7/(F("1.322870")**2-1)**3,
]
u = list(map(F, [
    "0.628071145232134", "0.504437299023206166",
    "0.400340550250618", "0.318741391960",
]))
ceil = list(map(F, [
    "0.628067445", "0.5044372990232055",
    "0.400340550238716", "0.318741391215996",
]))
li_lower = list(map(F, [
    "0.62807114523213309", "0.5044372990232061652",
    "0.4003405502506178682", "0.3187413919584357675",
]))
for U, E, C, B in zip(u, e, ceil, li_lower):
    assert U/(1+U*E) < C < B
```
