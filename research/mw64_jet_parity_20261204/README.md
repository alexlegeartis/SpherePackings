# MW64: an exact 64-dimensional lattice packing with centre density 2^26

This exact certificate uses the narrow Mordell–Weil lattice of Elkies' curve y²+y=x³+t^33 over k=F_1024, and is entirely separate from the earlier finite-place specializations. The ambient MW64 has rank 64, squared-norm form h(P)=deg(x(P)) in rational-function degree and Gram determinant 2^52. See [Elkies 1994, Proposition 2, Theorem 1 and p. 360](https://doi.org/10.1155/S1073792894000395), [Elkies 2001, pp. 468–469](https://arxiv.org/abs/math/0011171), [Leterrier, Remark 3.3.5](https://infoscience.epfl.ch/record/307330/files/EPFL_TH10417.pdf#page=177), and [MW64 Gram determinant in the Nebe–Sloane catalogue](https://www.math.rwth-aachen.de/~Gabriele.Nebe/LATTICES/MW64.html).

The new lattice described below has exact index 2^12 in MW64, squared minimum 16, Gram determinant 2^76, and centre density 2^26 = 67,108,864. The actual occupied density is 2^26 π^32/32! = 2.06730267406205e−12 approximately. Before this result both separate live 64D rows are Nebe's Ne64, exact centre density 3^16 = 43,046,721, +55.8977372515783% for the new lattice. Unrestricted repo table blob 84066f560380a5045e507dfc36766d0d3b6c9796, lattice table blob d83debe76c53ad1d23dbcb56cbc1b2e407fcee8b. The [Nebe catalogue entry](https://www.math.rwth-aachen.de/~Gabriele.Nebe/LATTICES/CQ64b.html) is the named primary comparator. The one lattice proves both new lower bounds, not exact optimality.

## Tag and parity construction

Let s=t^−1, X=s^12 x, Y=s^18 y. The integral model is Y²+s^18Y=X³+s³, minimal at infinity. For completeness, a discriminant-reducing change with positive uniformizer valuation for u would have X=u²X'+r and Y=u³Y'+u²bX'+d. Its coefficients require v(r+b²)≥2, v(r²+s^18b)≥4 and v(r³+s³+d²+s^18d)≥6. If v(b)<0, the first relation forces v(r)=2v(b), contradicting the second. Otherwise the second forces v(r)≥2. Then the last has a unique term of lowest valuation: d² if v(d)≤1, and s³ otherwise. This is impossible.

The narrow lattice consists of points reducing to the smooth part of the special fibre. In this identity model, its smooth points are those whose pole order m of x at infinity is at least 12: for m=12 both X and Y are units, for m>12 the point reduces to the origin, and below 12 one cannot have nonzero unit X or smooth finite reduction. For nonidentity points in this group m is even, by looking at the leading term in the curve equation (m≥12, so x³ dominates t^33); every finite pole of x is also even. Hence the height is even. The normalized height identity also follows from the tangent formula x(2P)=x(P)^4 and the definition by iterated doubling.

Write z0+z1 s for X/Y modulo s², with the value (0,0) at the group origin. The smooth locus of the Weierstrass cubic over k[s]/s² is the smooth group of Y²Z=X³; on the patch Y invertible its additive coordinate is X/Y, including the origin. For instance the projective point of coordinate u is [u:1:u³] and collinearity of three generic points is u+v+w=0; the group law extends that identity. Smooth Weierstrass reduction therefore makes (z0,z1) a homomorphism on the narrow group. Set F(P)=z1^4+κ z0 where in the polynomial basis k=F2[θ]/(θ^10+θ^3+1), κ=155=1+θ+θ³+θ⁴+θ⁷. Fourth power is additive. Let K=ker F.

For an even lattice define B(P,Q)=<P,Q> mod 2 and q(P)=h(P)/2 mod 2. Both descend to L/2L and q(P+Q)=q(P)+q(Q)+B(P,Q). Let K' be the preimage in K of the radical of B restricted to ker F in L/2L. The exact finite verifier gives:
- A literal list of 64 height-12 points in L. It checks each polynomial pair on the original curve and computes G_ij=(24−h(P_i−P_j))/2. Ordinary affine chord slope gives x(P_i−P_j)=((y_i+y_j+1)/(x_i+x_j))²+x_i+x_j. Numerator/denominator are cancelled by exact polynomial gcd.
- Bareiss gives det G=1694256942975583536382137754141170073600=2^52·613351949165². The odd index therefore allows this literal list to serve as an exact basis of L/2L.
- F has rank 10, so K has index 2^10. On ker F (dimension 54), B has rank 2 and its radical q-value is identically zero. The displayed generator pair for the 2D symplectic quotient has q-values 1,1, so that quotient is anisotropic; q is zero on K precisely on the radical. Thus K' is a sublattice of index 4 in K, and no point of height 14 can belong to it.

## Complete height-12 exclusion in K

A height-12 point has x polynomial of exact degree 12, since its infinity pole already uses all 12 degrees, and y is polynomial of degree 18. Write x=A²+B, deg A=6, B odd (only odd powers of t). Set a=a6≠0 and c=a5. Modulo terms of the form U²+U,
  x³+t³³ ≡ R = A³+AB+A⁴B+B³+t³³.
Only odd exponents remain after replacing a term d t^(2j) by sqrt(d) t^j repeatedly; the constant must have trace zero. If deg B=11 then R has a nonzero leading odd degree 35. If deg B≤7 it has the uncancelled leading term t³³. Hence deg B=9. The even terms of R come only from A³ and AB and have degree at most 18; the high odd equations are actual coefficient equations, with no hidden even folds.
- The t³³,t³¹,t²⁹,t²⁷,t²⁵ equations give b9=a^−4, b7=0, b5=c⁴a^−8, b3=a^−16 and b1=(c⁴ b5+a4⁴ b9)/a⁴. In particular b3 is NOT zero: the term b9³ t²⁷ of B³ is essential.
- The t²¹ equation gives a3=c³/a²+a^−5. The t¹⁷ equation uniquely determines a2 through the term a2⁴ b9. The t¹³ equation is a1⁴ b9+a² a1 plus terms independent of a1, and the t⁹ reduced equation is b9(a0⁴+a0) plus terms independent of a0; both are solved by the explicit table of u⁴+u on k. All other residual coefficients and the trace are checked.
- From X=a²+c² s²+O(s³), Y=a³+a²c s+O(s²), the jet is z0=1/a, z1=c/a². The condition F=0 gives c⁴=κ a⁷, so c is fixed by a.
- The automorphisms t→ηt, η in μ11, and x→ωx, ω in μ3, preserve F=0 and move a by all of μ33, so the 31 powers θ^e, 0≤e<31, give a complete normalization of a. The t→t+β automorphism exists for every β in k: the difference in t³³ has an Artin–Schreier primitive, since (β³²t)^{32}=β t³² and the constant β³³ has absolute trace zero (it lies in F32). This changes a4 by aβ²+cβ+a^−2 sqrt(β) while fixing a,c. The verifier uses that exact additive image and constructs its F2 vector-space complement so the a4 representatives are complete. There are 59 a4 representatives across all 31 a, 236 surviving a1 tests, zero a0 candidates after the t11/t9 equations. Hence no h=12 in K.

Earlier attempts using only F, without B and q, always failed, including for κ=155: the kernel does contain h14 with one finite double pole. No exclusion of that shell by the tag alone is asserted. The mod-two Gram argument removes it universally without enumerating rational points.

## Literal equality witness and replay

Field elements below are decimal 10-bit coefficient masks, in ascending t exponent listed sparsely. A point at height 16 in the new lattice is
- x: (0,243),(1,849),(2,21),(4,565),(8,248),(16,356);
- y: (0,1016),(1,486),(2,165),(3,20),(4,179),(5,345),(6,362),(8,366),(9,21),(12,363),(16,654),(17,565),(18,248),(20,679),(24,249).

Direct polynomial arithmetic verifies the curve equation; at infinity X/Y=s² times a unit so F=0, and q=8 mod 2=0, placing it in K'. The exact index, shortest norm, Gram determinant and comparison thus have literal certificates. Run `node verify.cjs` or the separate `node verify_independent.cjs`. Both are standalone and use different literal bases and different height-12 enumeration schemes.

## 63D and 62D sections

The same explicit Λ=K' has covolume 2^38 and minimum squared 16. For every v in K=ker F, v/2 belongs to Λ*: by definition Λ mod2 is the radical of the pairing on K, so <v,x> is even for every x in Λ.

Use v on the elliptic curve defined by x=X/t², y=Y/t³ with literal low-to-high lists
  X=[141,0,287,447,71,1,228,155,421,0,639,1,692,0,1]
  Y=[179,232,193,136,932,270,565,927,983,479,11,152,586,875,557,822,332,123,0,452,456,1]
in GF1024 encoded by θ^10+θ³+1 as above. Its height is exactly 14 (infinity pole 12 and one double pole at zero). The script verifies its curve equation and F(v)=0 directly. Put w=(237x,y), with 237 a nontrivial cube root in GF1024. Again F(w)=0 and h(w)=14; exact rational chord arithmetic gives h(v−w)=42, so <v,w>=−7. The primitive rank-1 and rank-2 normal sublattices are spanned respectively by v/2 and by v/2,w/2. Indeed pairing the latter pair with the two lattice points 2P0,2P6 (literal height12 basis points of MW64 in the companion) gives rows (2,−3),(−1,2). They have determinant 1; in rank1 the latter row also gives −1.

The exact covolume of Λ∩N^⊥ for a primitive sublattice N⊂Λ* is covol(Λ)·covol(N): the orthogonal projection of Λ equals the full dual N*, since its pairing with N surjects onto all integral coordinates (as explicitly checked here); take orthogonally factored volumes. Thus the Gram determinants of these 63D and 62D sections are 7·2^75 and 147·2^72. Both actual squared minima are 16, not just at least 16: the literal polynomial point
  x (sparse exponent/coefficient pairs) [[0,87],[1,849],[2,21],[4,565],[8,248],[16,356]]
  y (sparse exponent/coefficient pairs) [[0,40],[1,947],[2,182],[3,20],[4,366],[5,345],[6,362],[8,380],[9,21],[12,363],[16,509],[17,565],[18,248],[20,679],[24,249]]
has height 16, first two local jets zero, and hence belongs to Λ (q=0). The companion checks its difference height to each of v,w is 30, giving simultaneous actual orthogonality.

The new exact centre densities are 2^25/sqrt(7/2) = 17,935,598.33597… in 63D, and 2^26/(7 sqrt(3)) = 5,535,045.81362… in 62D. In 63D both previous live categories use Vardy's reported Elkies E63, log2 23.92 prefix; the proved value even exceeds 2^24, regardless of the missing trailing decimals. In 62D the distinct unrestricted comparison is the exact Ne64 three-translate construction (5,188,971.71731… centre density at prior live path `research/novel_routes_20261113/dual64/constructed.json`, pinned blob 07992ae3a1ee83a738a1abc713781337502cacac); the section gives +6.66941% relative. The lattice line cites the distinctly smaller Elkies E62 Vardy-reported prefix 22.13 (~4,589,800 centre density). Both versions are improved. The exact rational comparisons are in the standalone companion, not floating-point estimates. [Vardy, 1999, §4](https://doi.org/10.1090/S0002-9947-99-02169-8).

Run `node verify.cjs` for the combined exact certificate (including section primitiveness and minimum equality). Run `node verify_sections.cjs` for an independent direct check of a Laurent normal and the directed decimal density floors.

## Exact 61D lattice lower improvement (not unrestricted)

This is a third primitive section of the published 64D jet-parity lattice, using the same first two normal points v,w and shortest vector as the 62/63 proof. Use v3=(X/(t+157)^2,Y/(t+157)^3), with literal low-to-high coefficient lists in the same GF1024 polynomial basis:
 X=[589,700,625,450,904,4,1004,72,774,973,542,999,203,0,836]
 Y=[720,577,355,459,193,770,559,436,21,824,694,148,137,563,535,287,609,658,301,730,1016,244].
Direct arithmetic verifies the curve equation, height 14 and F(v3)=0. General rational chord numerator/denominator after exact gcd gives h(v−v3)=24 and h(w−v3)=18, so the unscaled normal-point Gram is [[14,−7,2], [−7,14,5], [2,5,14]], determinant 1512. Each half of these three points belongs to the new lattice's dual, as in the previous section proof. Pairings of the half-normal triplet with 2P0,2P6,2P15 (actual multiples of the 64 disclosed MW64 points in the companion) yield [[2,−3,0], [−1,2,−1], [0,0,−1]], determinant −1; thus the dual normal rank-3 sublattice is primitive. The same literal height16 point used to attain the 62D section minimum also has difference height30 to v3, hence is orthogonal to the third normal.

The 61D Gram determinant is 189·2^73, exact squared minimum 16, centre density 2^25/(3√42). It exceeds 2^20.6, higher than the published Elkies E61 lattice comparator log2 20.54 (prefix, Vardy 1999 §4). The unrestricted lower bound from the repository's Ne64 four-translate construction is strictly higher, so only the lattice line improves. Companion exact arithmetic compares against that previous unrestricted construction's actual rational squared centre density. Run `node verify.cjs` for a standalone exact replay.
