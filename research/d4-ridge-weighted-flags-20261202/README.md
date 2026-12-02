# 4D: all actual Voronoi ridges carry a fixed volume fraction of long flags

## New strict unrestricted endpoint

For each actual full Voronoi cell of a saturated unit-ball packing in 4D, use the ordinary nearest-point face flags and short crop R² = 3/2. At least **43/243** of its volume belongs to flags whose terminal Voronoi vertex has squared norm strictly above Q = 817/500. This is a volume-weighted statement, not a count of vertices or Delaunay simplices. It holds for every continuous shell configuration including all 24–27-neighbor cases, with no lattice assumption, radial pins, or predetermined near directions.

The long flags have an exterior fraction **>.0006661** from the self-contained exact bound below. Replace Li's ordinary exterior fraction on the long simplices by this larger conditional floor. This proves **Δ₄ < .627824700** for arbitrary packings using only Li's released pointwise crop and ordinary regular flag fraction at [Felpix c575eb6](https://github.com/Felpix-Studios/sphere-packing/commit/c575eb63575aa1634cbf98afc3a47627136a9fce). It is strictly better than Li's released .627861660809877 by about 3.6961e−5 absolute, and below the stronger potential .627861314291 from his reported unspent interior slack. The new result does **not** spend that alternate credit, the previous project graph gain, or the older cone/wedge credits. D4 density π²/16 ≈ .616850275068 remains lower, far from exact closure.

## 1. Every ridge with a short vertex is dual to an actual triangle

Fix a central center 0 and actual Voronoi cell P in a saturated packing. Voronoi and Delaunay polytopes give the ordinary dual, face-to-face tessellations of the center set. Consider any 2-face F of P. A vertex v is called short if ||v||²≤Q and long otherwise. If all vertices of F are long, all its terminal flags are long, and no further room condition is needed. Otherwise fix a short vertex of F.

A short Voronoi vertex is equidistant to exactly five centers including 0, and they are affinely independent: the active bisectors at a vertex have rank four, and, on a radius-√Q sphere with Q<2, centers at pair distance ≥2 have strictly negative mutual inner products after translating to the sphere center. Six such vectors in R⁴ would have an affine relation; its two positive sides would have negative mutual inner product while representing the same vector. This gives the upper count. Because every tied center of any face attaches to each of its vertices, the actual ridge F ties exactly three independent sites (the rank of the bisector affine span is its codimension, two), and every edge incident to a short vertex ties exactly four sites. The Delaunay dual of F is thus a true triangle, and every short vertex of F is dual to a full Delaunay 4-simplex incident to that triangle.

The turning-angle proof is direct, so no regularity of the long Delaunay cells is needed. At a short vertex, the two extra sites in its five-site set project to independent outward normals of the two actual polygon edges in the plane parallel to F: each cutting inequality is x·y≤||y||²/2 and its normal in that plane is the orthogonal projection of y. They are independent because the two extra sites raise the active rank from two to four; no other site ties at the short tip. The hinge-plane calculation in §2 measures exactly the positive exterior turning angle between these two normals. It is between 72° and 90°. The sum of positive exterior turning angles around the convex polygon F is 360°, so there are at most four short vertices and at least one long (otherwise at most four angles <90° cannot fill 360°). Since both classes occur, at least two distinct polygon edges go from a short to a long endpoint.

## 2. Exact short-simplex angle and proper face-radius bounds

For five points on a sphere of squared radius ≤Q, with mutual distances ≥2, the sum E of squared-edge excesses above 4 is ≤25Q−40=17/20. This follows from the five-point centered squared-distance identity. For any h-point subface (h=3 or 4) with its own excess e≤E, put m its centroid, write centered vectors w_i, and note:
- The average ||w_i||² equals 2(h−1)/h+e/h².
- The centered imbalance vector (||w_i||²−mean)_i is (1/h) Σ_{j<l} e_jl (e_j+e_l−(2/h)1), of Euclidean norm ≤e√(2−4/h)/h. Here e_j and e_l in parentheses are standard basis vectors, not edge excesses.
- The centered Gram on 1-perp is at least (2−e/2)I, since each edge excess contributes −e_jl t_j t_l to the quadratic form.
- The circumcenter offset z in the h−1-dimensional span solves 2z·w_i=||w_i||²−mean. Therefore its squared norm is at most e²(2−4/h)/[4h²(2−e/2)] and the squared circumradius is at most the average squared radius plus this number.

At e=17/20 these bounds give B₃=1.436272780717225161… <3/2 for the dual triangle and B₄=1.560292658730158730… <8/5 for the dual tetrahedron. The angle bound itself is the previous exact Delaunay-hinge estimate, directly reproduced next to ensure independence of scope.

For a 4-simplex hinge of h=3 sites, write F₀ for the sum of excesses inside the triangle, A and B for the sums to each of two other centers a,b, and C for their mutual excess; E=F₀+A+B+C. In centered coordinates on the triangle, the raw squared norm of a is 8/3+A/3−F₀/9, and raw dot of a,b is 2/3+(A+B)/6−F₀/9−C/2. The norms of the triangle-plane projections are bounded by (A+F₀/3)/√[6(2−F₀/2)] and (B+F₀/3)/√[6(2−F₀/2)]: the vector of dots with the centered triangle sites is −(1/2) times the centered incident excess vector (norm ≤√(2/3)A) plus (1/6) times the centered edge-incidence vector (norm ≤√(2/3)F₀), and the centered Gram lower bound applies. Subtract these in-span projections to obtain the dihedral angle between the two orthogonal components.

With H=F₀+A+B, the projected dot is at least
    2/3−E/2+(7/18)H−H²/[24(2−F₀/2)] >0.
Each projected squared norm is ≥8/3−F₀/8: its lower expression 8/3+A/3−F₀/9−(A+F₀/3)²/[6(2−F₀/2)] increases in A and the assertion follows at A=0. The projected dot is at most
    2/3+E/6−5F₀/18 +(E−F₀/3)²/[24(2−F₀/2)]
    ≤ 2/3+E/6+E²/48−F₀/4 .
For the last use 1/(1−F₀/4)≤1+F₀/(4−E). At E≤17/20 the exact comparisons show the upper dot is <.309(8/3−F₀/8), and .309<cos 72°=(√5−1)/4. Hence the short dihedral is indeed in (72°,90°).

## 3. Transfer the two transition edges to a true volume share

Write p₂ for the nearest point to 0 of the affine span of the actual 2-face F. It is the circumcenter of the three dual sites in their affine span. Because F has a short vertex, the bound b=||p₂||²≤B₃<3/2 applies to that triangle. If any additional packing site ties or beats those distances at p₂, four centers would lie in a sphere of squared radius b<3/2, impossible by the centroid identity for four sites. Thus p₂ belongs to the relative interior of F and is precisely its ordinary closest-point flag pivot.

For any edge e incident to a short vertex, its dual tetrahedron is a proper face of that short Delaunay simplex. The foot p₃ of 0 on the affine line of e is its circumcenter, with c=||p₃||²≤B₄<8/5. An additional site tying or beating at p₃ would put five centers in a ball of squared radius <8/5, again impossible. Thus p₃ is in the relative interior of e and is the ordinary flag pivot there, with the two endpoints on opposite sides of it. As lower bounds, b≥4/3 and c≥3/2 are the elementary triangle and tetrahedron centroid inequalities.

For an endpoint v of e, the flag half-triangle in the 2-face has exact area
    A(e,v) = (1/2) sqrt[(c−b)(||v||²−c)].
This uses orthogonal projections of 0 to nested affine planes, so p₂p₃ is perpendicular to the edge line. If v is short, AM–GM gives A(e,v)≤(Q−b)/4. There are at most four short vertices, each with its two edges, so the total short half-area is at most 2(Q−b).

For either of the two short–long transition edges, apply the same c bound (inherited from its short endpoint) to its long endpoint v. The exact intervals 4/3≤b≤B₃ and 3/2≤c≤B₄ imply
    .32 < x=(c−b)/(Q−b) < .755 ,
since this fraction decreases in b and increases in c. On the whole interval sqrt[x(1−x)] >.43 (check both endpoints, using concavity of x(1−x)). Thus each long transition half-area exceeds .215(Q−b). The two distinct transition triangles are disjoint up to edges in the ordinary triangulation of F, so the long half-area exceeds .43(Q−b). Dividing long area by long + short area gives a ratio at least .43/(2+.43)=43/243. For a ridge with all long vertices it is 1.

This ratio transfers to actual 4-volume without presuming equal simplex volumes. Fix any facet F₁ containing F; in its complete flags with these two initial faces, p₀=0,p₁,p₂ are fixed and the last half-triangle conv{p₂,p₃,v} lies in F. Four-volume is its area multiplied by one constant from the normal projection of p₀−p₂,p₁−p₂ to the complement of the plane parallel to F: expand the determinant along the last two tangent directions. The constant is nonnegative and may vanish for a degenerate family; zero-volume families do not matter. For all other families the same fraction 43/243 holds. Summing over facet/ridge pairs proves the claimed 4-volume ratio. This is genuinely a joint topology-and-packing argument across neighboring Delaunay cells at each hinge; it does not assign independent volume deficits to adjacent Voronoi centers.

## 4. Improved exterior within rather than alongside each long flag

Nearest-point flags partition any Voronoi polytope up to null simplices/boundaries by recursive coning of a face from its pivot over its facets. When the pivot is on the boundary, cones over containing facets are degenerate and are ignored. For nested faces the ordinary inequality p_i·p_j≥||p_i||² (i≤j) follows by testing p_j in the closest-point condition for p_i. The rank plus centroid bound gives ||p_i||²≥a_i=2i/(i+1) for i=0,…,3. For a long flag strengthen a₄ to Q. Thus a barycentric combination with nonnegative weights has squared radius at least the regular comparison quadratic with Gram G_ij=a_min(i,j).

Put D_i=Q−a_i (i=0,…,3), Δ=Q−R²=D₃, z_i=λ_i (i<4), w_i=D_i z_i, S=Σw_i, and u_i=w_i/S. The reference squared radius at nonzero S equals
    Q−2S+S² E(u),   E(u)=Σ_{i,j}u_i u_j / max(D_i,D_j).
The u lie on the standard 3-simplex. Since 0<E≤1/Δ, the smaller threshold root is
    S_*(u) = Δ / (1+√[1−Δ E(u)]) ≤ Δ.
Every S<S_* proves exterior. This entire region lies inside the barycentric domain because Σz_i≤S/Δ≤1. The relative volume on a nondegenerate flag is therefore
    E_u[S_*^4] /(D₀D₁D₂D₃),
with u uniform on the 3-simplex (radial Jacobian S³ and diagonal change from w to z). The function x↦(1+√(1−Δx))^−4 is convex: the square-root expression is concave and positive, and the outer y^−4 is convex decreasing. Thus Jensen applies; the mean of E(u) is Σ_{i=0}^3(4−i)/(10D_i), by exact Dirichlet moments E[u_i²]=1/10, E[u_i u_j]=1/20 for i≠j. The checker gives S_*(Ebar)>.072614 by an exact squared comparison, so the relative exterior exceeds .0006661 on every nondegenerate long flag.

For any flag, Li's pinned ordinary regular flag gives p₀=833840337387141/2500000000000000000 as an exterior fraction. We use max(p₀,.0006661) on long flags and p₀ on the rest, **within the partition into mutually disjoint simplices**. This replaces the baseline on the relevant simplex; nothing from the two exterior areas is added for the same simplex. The total exterior fraction is consequently at least
    p_mix = p₀+(43/243)(.0006661−p₀) = .0003923848847365073251…
and the original pointwise crop fraction u=.628071145232134 yields full density
    u(1−p_mix)=.6278246996082057629481… < .627824700.
No earlier graph payment or outside-volume gain is included. Saturation and bounded cells make the density passage valid for all arbitrary packings. Independently of Li's numerical ordinary flag exterior, the same exact Jensen argument with Q₀=8/5 in place of Q yields an ordinary floor >.0003221 (use the directed lower root .0535898). Replacing p₀ by this self-contained floor yields the weaker but still improving bound **<.627830612**, requiring from Li only the pointwise short-crop certificate.

## Provenance and benchmark

- Pinned base: [Li's 4D all-packing pointwise crop](https://github.com/Felpix-Studios/sphere-packing/blob/c575eb63575aa1634cbf98afc3a47627136a9fce/preprints/D4/README.md) blob 76559c18949eb9536f04fee62e1b826215bab30e; [regular flag endpoint](https://github.com/Felpix-Studios/sphere-packing/blob/c575eb63575aa1634cbf98afc3a47627136a9fce/preprints/D4/data/flag-endpoint.json) blob f6a5f0c7ca8fb23df0e9a5c82573a0d34fba34ec. The prior full 30-row release replay is checked in by Li. We did not rerun the old huge native proofs.
- D4 at unit-ball separation 2 has literal Voronoi volume 8, circumradius √2, and every terminal vertex is long here. In coordinates its Voronoi constraints are |x_i±x_j|≤√2, giving vertices ±√2 e_i and all sign vectors with entries ±1/√2; all norms are √2. The exact lower packing density stays π²/16. This illustrates that a flag-volume guarantee here is much weaker than characterizing optimality.
- All steps above cover each continuous packing and impose no extra contact-shell restriction. In particular the 24–27 non-lattice configurations do not have to satisfy any angular strong matching. The new universal result is still not .620 or exact.
- Run `node verify.mjs`; it independently replays 24 exact arithmetic comparisons, no external input beyond the pinned crop and ordinary flag premises.
