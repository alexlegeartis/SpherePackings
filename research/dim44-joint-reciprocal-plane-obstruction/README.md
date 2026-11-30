# 44D lattice-only: exact joint reciprocal plane does not release the needed 1%

## Result and numerical scope

The benchmark is [Zubrilina's exact lattice upper bound](https://arxiv.org/abs/2610.35830), U=17667499405165533284253891472504490468268994546271/10^55. It is pinned to AstroNinja389/sphere-packings commit 7b63ee2094b7489aea3da83349c547c8da4cb388, proofs/bounds-25-48.json blob 7d8f2937fc91bb17e2adf77670f164302449eaa7. The [canonical live rank-44 row](https://github.com/alexlegeartis/SpherePackings/blob/main/LATTICE_UPPER_BOUNDS_9_48.json) (2026-11-30 10:22 UTC, blob 03d2dcb879a830417fdaa4373f7603ad0e71aa68) is an operational tie. The meaningful target is T=.99U=1.7490824411113878…×10^−6.

On the fixed, dimension-specific native 44D radix and angular kernel, one must save at least .0010768838486684… from the normalized numerator at the original Schur point, even waiving all nonnegative annular loss and old numerical slack. The previous 09:22 test put one integral reciprocal latitude at squared norm 39 and could not obtain a uniform saving. Here a **single rank-two primitive reciprocal Gram and a single correlated integer pair population** pass the strongest tested common envelope with total Schur cost **less than 1.787×10^−9**, over 600,000 times smaller than needed.

The obstruction covers full degree 2–18 harmonic energies, not just separate zonal costs along two axes. It passes all 348 exact tested cumulative capacities: whole 44D, all occupied joint 42D fibers, and 43D fibers of the four combinations k, l, k+l, k−l. It does not claim those populations occur in a lattice, nor does it rule out simultaneous cross-fiber angle/closure constraints, additional reciprocal restrictions, or a refitted kernel. There is no new density row.

## 1. One legal rank-two Gram under necessary Hermite and section constraints

Normalize the primal minimum distance to 1, and use physical reciprocal norms, with no Fourier scale. Let V'_n be the n-dimensional radius-1/2 ball volume, and take the prospective density A=.995U>T, primal covolume d=V'_44/A. Let Γ=L* and y its primitive shortest vector, with b=||y||². Orthogonal projection of Γ to y⊥ is a lattice of covolume d^−1/√b. Choose a shortest primitive vector in this quotient, with squared norm κ, and a lift z size-reduced modulo y. Then the rank-two span is primitive in Γ and |y·z|≤b/2. Here is a necessary-envelope witness:

\[
 G=\begin{pmatrix}39&8\\8&39\end{pmatrix},\qquad b=39,\quad \kappa=1457/39=37.358974\ldots,\quad \det G=1457.
\]

Both equal squared norms are 39; in this two-dimensional reciprocal lattice no shorter vector is hidden. For a combination m z+n y with |m|≥2 use 4κ>39; for |m|=1 the nearest integer n is 0 since 8<39/2. The required rank-43 quotient Hermite bound is
\[
 b\kappa^{43}\le (U_{43}/V'_{43})^2/d^2 .
\]
The exact replay checks this strictly at A=.995U. It also checks the rank-44 Hermite bound \(b^{44}\le (U/V'_{44})^2/d^2\), the primal 43D section inequality \(A V'_{43}/(V'_{44}\sqrt b)\le U_{43}\), and the primal 42D section inequality \(A V'_{42}/(V'_{44}\sqrt{\det G})\le U_{42}\). The last covolume is \(d\sqrt{\det G}\), because the map L→Z² by the two integer labels is onto for a primitive reciprocal pair. All comparisons are exact after 333/106<π<355/113, using \(V'_{44}/V'_{43}=(\pi/2){44\choose22}/4^{22}\) and \(V'_{44}/V'_{42}=\pi/88\). U42 and U43 are the exact rows of the pinned canonical registry. Orthogonal G=diag(39,39), in contrast, fails the quotient Hermite bound even at density U. This is not a test with two incompatible independent optimizers.

## 2. Correlated integer counts in the frozen native angular problem

Native input and original sign proofs: verifications/lattice/compact_power6_adapted_20261117/dim44/ at canonical commit c8d234c037f9462195a35ac7aac2126b41101a57. Native frozen.json blob 52f9fda085eae96d2d7d8bd5c5b7905693ed370a; repaired.json.gz blob 821a04375014082c84c6c166b5836fb7182612af; THEOREM_REVIEW.md blob 6527697fbeba54df5ad4e50210b3fe358e767187. The normalized density multiplier is (11/2)^22/22!, scalar Fourier origin is 1, scalar numerator is P(0), and the Schur price is s=U_*^T C_0 U_*, with U_*=-C_0^−1 z and C_j=c_j B_j the certified harmonic matrices (S^43 harmonics of degree 2j, j=0,…,9). The packet uses h=(19−13t)/6 on 1≤t≤19/13 and H=(h^6,h^9,h^12). Its exact radially feasible center is unchanged.

Keep h=1,.99,.3, giving t=1,653/650,86/65. The unique three positive radial masses that give Σ mass_i H(t_i)=U_* are the ones in the frozen one-axis approach. On every radius use signed integer labels k,l in {−4,…,4}. For a direction uniform on the 43-sphere scaled to squared norm t, the marginal pair \((\langle y,v\rangle,\langle z,v\rangle)\) has moments
\[
 m_{ab}(t)=t^{(a+b)/2}W_{ab}/[44\cdot46\cdots(44+a+b-2)],
\]
for even a+b, and zero for odd. The covariance-Wick recursion starts at W00=1, W_{ab}=(a−1)39W_{a−2,b}+8bW_{a−1,b−1} for a>0, with a=0 giving ordinary scalar even moments; negative subscripts are zero. In particular the mixed moment m11=8t/44 is nonzero.

Use the tensor Lagrange basis for all nine signed labels on both axes. Its candidate weight at (k,l) is the exact mixed-moment functional on L_k(x)L_l(y), so it reproduces all polynomial moments of bidegrees at most (8,8) before clipping and rounding. Drop negative weights, points outside the physical disk, and the four thin-fiber labels with kl=−12. The remaining per-node count is 2 floor(q·mass_i·weight/2). This preserves global sign symmetry, and all label combinations ak+bl remain integral on the same points, not separate measures. The resulting counts per shell are 212,992,902; 28,657,388; and 70,426,453,918, on a total of 205 shell/fiber nodes. The deleted negative and out-of-disk weights are below 2×10^−7 on each shell. Full mod-2 counts, including the four joint parity sector caps 2^43, and the 44D contact / 43D zero-axis contact caps from the prior audit are also checked.

At projected label pair p=(k,l), let \(d(p)=p^T G^{-1}p\). A point in that fiber of squared length t is replaced only in the **relaxed angular model** by uniform transverse angle on S^41 at squared transverse radius t−d(p). This is a positive jointly supported measure. It is not itself a discrete packing.

## 3. Exact same-fiber capacity checks

For any tested common label with squared projection radius d0, each cumulative shell family in an actual lattice must be a spherical code in that transverse dimension, after normalizing each projected point by its own transverse radius. With cumulative maximum t and centered squared transverse radius r²=t−d0, its mutual cosine is at most c=1−1/(2r²). To check this, the packing cosine upper \( (a²+b²-1)/(2ab) \) increases in a and b here, since all contributing squared transverse radii differ by at most 21/65<1. For 42D use a fixed pair of labels, so d0=d(p). For each of four 43D directions use the corresponding single label m, and d0=m²/||a y+b z||². For full 44D use d0=0.

The checker uses the simplex bound 1−1/c for c<0, the orthoplex bound 2n at c=0, and explicit rational Delsarte polynomials at c>0. Its fixed recipes specify k,e. The polynomial is \((x-c)(1+x)^e P(x)^2\), where the coefficients of P are the solution of the Hankel system for the monomial kernel of the weight (1−x) or (1−x²) on the unit sphere. Sign on [−1,c] is immediate from this form; the replay certifies every normalized Gegenbauer coefficient other than the strictly positive constant nonnegative and every population ≤f(1)/f0. Those checks, not any floating candidate choices, establish every capacity. Highest needed degree is 21; the harmonic Schur test itself stays at the native degree 18. The zero-label minimum shell populations are 88,706,934 along either shortest reciprocal vector and 37,301,678 in their common fiber.

## 4. Full angular energy, not two zonal projections

At each shell/label node define orthonormal plane coordinates
\[
 X=\frac{k}{\sqrt{39t}},\qquad
 Y=\frac{39l-8k}{\sqrt{39\cdot1457\,t}},\qquad R_0=1-X^2-Y^2 .
\]
A random unit direction in that latitude is \((X,Y,\sqrt{R_0}W)\) with W uniform on S^41. For two independent such points from any two nodes, the transverse dot W·W' has the ordinary S^41 coordinate moments. Therefore the full weighted kernel moment of degree 2m is
\[
 \sum_{a+b+2r=2m}
 {2m\choose 2r}{2m-2r\choose a}\,
 \mathbb E[(W\cdot W')^{2r}]\,
 Z_{a,b,r}^{\mathsf T}C_j Z_{a,b,r},\qquad
 Z_{a,b,r}=\sum_{nodes}\frac{N}{q}H(t)X^aY^bR_0^r .
\]
Apply the normalized degree-2j Gegenbauer coefficients to these raw kernel moments. This is exactly the full projected-independent pair integral with \(G_{2j}(u\cdot u')\), so it pays every angular component retained by the degree-18 native packet, not only separately zonal components. The factors involving square roots cancel in the quadratic product; the implementation uses directed BigInt intervals with denominator 2^640, verifies the literal recipe, and certifies the total including the radial Schur gap below 1.787×10^−9. Its displayed value is 1.786283055455265×10^−9; an independently evaluated direct pairwise transverse-integral formula gives 1.7862495×10^−9 in binary64 as a diagnostic only. The 2^640 interval is the sign/cost proof.

Thus these **necessary** quotient, joint-label, and same-fiber constraints do not exclude a near-zero Schur cost when the frozen proof requires .0010768838486684… uniformly. This quantifies why an extra unconstrained reciprocal direction does not, by itself, rescue 1%.

## Decisive remaining interaction

This relaxation never asks two *different* affine fibers to coexist geometrically. For actual vectors of lengths t,t' and labels p,p', their transverse mutual cosine must be at most
\[
 \frac{t+t'-1-2p^{\mathsf T}G^{-1}p'}{2\sqrt{(t-d(p))(t'-d(p'))}} .
\]
Moreover, whenever their difference lands inside the native support, it appears in the *same lattice* at label p−p' and its actual radial shell. This is the suggested next certificate ingredient: a coupled off-diagonal fiber sign and/or a difference-closure credit, not additional separate latitude moments or separate quotas. No claim yet that the closure can pay .00107.

Replay from the repository root with `node research/dim44-joint-reciprocal-plane-obstruction/check.mjs`. The verifier pins the two native input blobs before evaluating the literal certificate. The [exact replay receipt](receipt.json) includes all joint node counts and the directed interval numerator endpoints. This is research only; the bound registry is unchanged.
