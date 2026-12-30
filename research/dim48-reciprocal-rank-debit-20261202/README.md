# 48D unrestricted: explicit reciprocal-rank debit without changing the audited certificate

Exact new strict bound **Δ₄₈ < 4.0691468564e−7**, for arbitrary packings. Previous live certificate was <4.0691468600e−7. The analytical relative decrease is between 8.8e−10 and 8.9e−10 (not percent). This is a genuine but microscopic gain; not a response to the user's request for a material density improvement. It comes from a new quantitative globally forced nonzero Fourier cost, not harmonic retuning or decimal re-rounding.

Pinned canonical base was SpherePackings main d4590ad08eb26d8a3bdee4c075510f06f7b0b30c. Exact input: verifications/general_angular_20261117/dim48/certificate.json (Git blob 652f1b0e1bb2cb33fdaf96ad8b7a63857b15d2b3; SHA256 06bac6cd94c63fa30165a66281fac6a5691fdc185e161976176c4de8c1e28115 from MANIFEST.json Git blob 0313ca730fd6ff4cb50b009384a0a2df2c72abdf). All original checks for f̂≥0 on the full ray, hinge/triangle cyclic sign, pair sign, and PSD at the origin remain valid verbatim; import the repo's audited package. No coefficient or origin is edited. The companion Node replay checks the source SHA256, the new spectral comparison via two independent arithmetic paths, and the exact new endpoint with directed Machin inequalities.

## 1. Dimension-independent weighted reciprocal Gram inequality

Consider an arbitrary periodic packing, not necessarily a lattice packing. Period lattice Λ has fundamental volume V, and X mod Λ has N points of intensity ρ=N/V. Let
    μ̂(ξ) = V^−1 Σ_{x∈X mod Λ} exp(−2πi ξ·x)  (ξ∈Λ*);
then μ̂(0)=ρ. A bounded, compactly supported nonnegative Riemann integrable frequency weight w has W(t)=∫w(ξ)w(ξ+t)dξ, J=∫w, W₀=∫w². For any superperiod kΛ, which does not change intensity, take all frequencies in (kΛ)* with w ≠ 0. Their evaluation Gram matrix at the k^dN period centers, scaled by √w on both axes, has rank at most k^dN, diagonal w, and entries √(w_i w_j) μ̂(ξ_i−ξ_j)/ρ. On the fine reciprocal lattice the Fourier coefficients are zero off old Λ* by exact character cancellation against the period copies and unchanged on Λ*.

For any finite PSD Gram, tr G²≥(tr G)²/(k^dN). Subtract its diagonal sum Σw_i² and multiply by ρ². Dividing by V_k=k^dV, take k→∞. Ordinary reciprocal-lattice Riemann sums give J, W₀ and per-difference W(t); only finitely many old ξ in the compact difference support can contribute. Therefore
    Σ_{ξ∈Λ*\{0}} W(ξ)|μ̂(ξ)|² ≥ ρ J² − ρ² W₀.
If f̂≥c W/W₀ everywhere with c>0, the **nonzero-frequency debit per center** is at least c (J²/W₀−ρ). This is an exact, explicit replacement of mere Fourier nonnegativity. No periodic motif size or near-packing assumptions. For w=1_{B_R}, J²/W₀=V_d(R) and W/W₀ is the normalized overlap volume of two radius-R frequency balls. Ordinary periodic approximation yields the bound for unrestricted packings. An admissible row with strictly positive f̂ on each compact interval permits an explicit strict rank debit at whichever R has V_d(R) above its original center-intensity ceiling; useful magnitude depends on its actual spectral wells.

## 2. How it enters the existing 48D cyclic certificate

Use min squared center distance s=6. Let f=P(π||x||²)e^(−π||x||²) and f̂=H(π||ξ||²)e^(−π||ξ||²) be the frozen row. Write C=K(0,0), H₀=H(0)=f̂(0), P₀=P(0), using the existing endpoint normalization. [Cohn–de Laat–Salmon §2.2 (2.4) and Thm 2.4](https://arxiv.org/abs/2206.15373), together with the repo exact pair/cyclic checks, gives per-center average of the full spatial f sum ≤P₀+C: sum PSD K over each rooted packing and then use the pair and cyclic signs. Keep all those kernel terms unchanged. Absolute convergence permits the same triple grouping. By Poisson in each period,
    ρ H₀ + ρ^−1 Σ_{ξ≠0} f̂(ξ)|μ̂(ξ)|² ≤ P₀+C.
Thus with w the frequency ball and V_R=V₄₈(R), the new bound is exactly
    ρ ≤ (P₀+C−c V_R)/(H₀−c)     (assume 0<c<H₀).
Multiply by (3π/2)^24/24! to obtain occupied density. The old analytical intensity was (P₀+C)/H₀. If V_R exceeds that, this is a strict numerical improvement distinct from a higher precision rounding of the same expression. No triangle wedge, midpoint or forbidden-annulus cost is counted.

## 3. Exact spectral comparison and strict rounding

Take R=19/10, c=10^−9 and t=||ξ||². For t≤4R² the midpoint identity gives W/V_R≤(1−t/(4R²))^24. If t≥6, set x=√t/(2R)>16/25. The normalized overlap is
    (2 V₄₇(1)/V₄₈(1))∫_x^1 (1−u²)^(47/2)du.
Using a derivative and u≥x bounds it by `[2V₄₇(1)/(49V₄₈(1)x)](1−x²)^(49/2)`≤(1/5)(1−x²)^24: the exact volume ratio V₄₇(1)/V₄₈(1)=4^24(24!)²/(π·48!)<3, and 6/(49·16/25)<1/5. For t>4R² the overlap is zero and the old global f̂≥0 suffices.

Enclose π by the adjacent decimals 3.14159265358979323846<π<3.14159265358979323847, using exact fixed-point Machin bounds. Put A=4R²π_U. On each exact dyadic cell in [0,A] for X=π t, use the right endpoint for e^X and the left endpoint for (1−X/A)^24; the latter uses an upper π to give a directed upper overlap. On cells beginning at X≥6π_U, use the extra factor 1/5. The required f̂≥c W/V_R follows from
    H(X) ≥ (10^−9 or 2·10^−10) e^X (1−X/A)^24
with the indicated branch. No approximated H polynomial is substituted.

Replay:
1. Convert the exact degree-111 H(X) on X=A u to interval Bernstein coefficients via directed BigInt fixed-point conversion (scale 10^240). Binary de Casteljau gives complete dyadic coverage until the smallest lower coefficient beats the exact upper RHS. 67 nodes, 34 leaves, max depth 13.
2. Separately rebuild every interval's centered polynomial in its local variable from the original rational power coefficients by translated interval Horner. Lower-bound by the constant coefficient minus all absolute nonconstant coefficients. Use the same analytic RHS, independently partitioning the domain: 195 nodes, 98 leaves, max depth 17. No Bernstein values or width decisions reused.
The exponential is bounded outward by 32 Taylor terms at X/64, one geometric tail, and six directed squares. Whole partitions have no dropped leaves. Both continuums pass exact BigInt independently, not a sampled check.

V_R>33 while old intensity ≈17.55585044293114. Final exact fractions use π_L for V_R and π_U for the occupied ball factor (monotone directions), P₀,H₀,C from the SHA-checked JSON, and give strictly
    (P₀+C−10^−9·(π_L R²)^24/24!)/(H₀−10^−9)
       · (3π_U/2)^24/24! < 40691468564/10^17.
Coefficient C and all physical/Fourier functions from the original packet unchanged. Exact normalized relative improvement is between 8.8e−10 and 8.9e−10 even with the directed V_R lower. This is not the user’s requested substantive scale.

## Reproduction
From root of the pinned repo with Node installed:
    node research/dim48-reciprocal-rank-debit-20261202/reciprocal-rank-debit-check.mjs verifications/general_angular_20261117/dim48/certificate.json
Expected log passes both continuum paths and the literal endpoint. Hosted replay used the exact connector-read certificate JSON and V8 BigInts; the portable SHA guard binds raw input bytes to the original manifest. The source proofs' original expensive FLINT runs are imported, not rerun in this round.
