# 44D lattice: a common three-radius obstruction to forward transport and a joint native-bank refit

30 November 2026. No upper-bound update. **This is a lower bound on the certified objective of a specified proof family, NOT a lower or upper bound on actual lattice packing density.**

## Result and exact gate

Normalize the primal lattice minimum squared length to 1 and the 44D Fourier value at zero to (π/22)^22. The density multiplier is V=(22/4)^22/22!. The pinned modern Zubrilina 44D lattice-only comparator is
U=17667499405165533284253891472504490468268994546271/10^55
(archive table key 44 at AstroNinja389/sphere-packings commit 7b63ee2094b7489aea3da83349c547c8da4cb388, blob 7d8f2937fc91bb17e2adf77670f164302449eaa7). The 1% target .99U divided by V is .10129726123148293…. The old source bounds 1.7676809433e−6 and 1.776548487e−6 are evidence packets, not comparison baselines.

The following entirely native proof family cannot reach that target, even after an arbitrary joint origin/scale refit:
- Take ANY finite convex combination of the following four radial rays, each independently dilated by any λ≥1 and renormalized at Fourier zero. Rays: the actual native 44D compact scalar (3-feature source); the actual native 44D cyclic scalar; the 42D independently optimized compact scalar dimension-raised to 44D by its exact radial derivative; and the distinct 42D independently optimized cyclic scalar similarly dimension-raised.
- Use ANY finite collection of nonnegative copies of either independently audited native 44D angular kernel (the 3-feature powers 6,9,12 and the 2-feature powers 12,24), with independent nonnegative scales, freely chosen origin columns, individual angular dilations γ≥1, and possible shorter support cutoff. The same spatial scalar is checked against the sum of their corrections, not split into individually certified objectives. This is a genuine joint origin and radius-scaling exclusion.
- Standard spatial proof either verifies pointwise residual nonpositivity or pays residual by annular envelopes with the original mod-2 count budget (each annulus charged at least 2^45 times its nonnegative upper height). No extra reciprocal mass or different structural residual rule is included.

Every such normalized objective is >407/4000=.10175, equivalent to an objective floor V·407/4000 =1.756899803800138…e−6, allowing at most about .558% below U on this family. This is not an impossibility for a new angular basis, independent modern scalar, λ<1 scalar scales, dual-credit methods, smaller certified residual counts, or a proof using other population/geometry. No frozen 48→44 substitution anywhere.

## Common witness and exact accounting

The literal witness radii in squared-length units are (1,63/50,133/100) with positive signed multiplicities N=(237500000,2480000000,66500000000). These are auxiliary weights for a dual inequality; no claim that a lattice realizes them.

For one angular source, let q=Σ c_j, W=q^−1 Σ c_j B_j, G(t)=2/q(α H(t)^T W H(t)+z^T H(t)). At positive angular scale α the PSD Schur price is s≥z^T B0^−1 z/α; at α=0 finite PSD price forces z=0. Here H_i(t)=max((19−13γt)/6,0)^power_i if t passes the optional cutoff and 0 otherwise. Put
  M=Σ_i (N_i/q) H(t_i), D=2Σ_i (N_i/q) H(t_i)^T W H(t_i).
The exact sign test is D−M^T B0 M≥0, giving simultaneously for all z and α
  s+Σ_i N_i G(t_i) ≥ (z+α B0 M)^T B0^−1(z+α B0 M)/α+α(D−M^T B0M) ≥ 0
for α>0, and trivially for α=0. This inequality adds when multiple kernels are used, even if they share the scalar or have different angular scales/cutoffs.

Both frozen kernel caps verify the full [0,1/2] absolute cosine range independently, rather than only the original stronger pair cap with a prescribed cutoff. A γ≥1 angular dilation uses the old geometry on the scaled lattice. Under a shorter hard cutoff, if two lines remain and their absolute cosine were >1/2, the third lattice difference would have length less than the longer retained line, thus it too would remain. Hence the old cap or three-line sign still applies. The witness proof nevertheless does not need the sign of the actual geometry again: it uses the literal W and B0 as charged values.

For any angular γ and consistent cutoff, the surviving witness sites form a prefix (possibly empty). For each of the three nonempty prefixes, restrict γ to [1,(19/13)/t_last] where the corresponding h_i are all nonnegative, write each h_i affine in γ, and expand D−M^TB0M. In the one-site case cancel a common h_1^(2·min power), and at h_1=0 the true expression equals 0. The 6 continuum sign checks use directed Bernstein coefficients and exact dyadic de Casteljau; the control-box counts are [7,1,1] (three-feature), [1,1,1] (two-feature). Tests at γ=1 for all prefixes independently have margin >1/10000. On full support at γ=1 diagnostic unrounded margins are about .000157013 and .000424272.

Let β be any standard annular budget for F(t)+Σ_k G_k(t). Every witness has t<2; for each bin containing any witnesses, its charged count 2^45 cap is at least the sum of their N_i (already Σ N_i<2^45, cap≥1). Thus
  Σ_i N_i(F(t_i)+Σ_k G_k(t_i)) ≤ β.
Combining the two inequalities gives the invariant lower bound
  F(0)+Σ_k s_k+β ≥ F(0)+Σ_i N_i F(t_i).
The same argument uses β=0 if actual radial sign inequality is required. This weighted bound does not double-count any residual, and is linear in F; no convexity assertion about separately fitted scalar bounds is needed.

## Exact four radial rays and proof over all λ≥1

Use the standard Euclidean radial Fourier convention exp(−2πi<x,ξ>). A radial m-dimensional f(r) satisfies
  `Fourier_{m+2}[-f'(r)/(2πr)](ρ)=Fourier_m[f](ρ)`,
from the unit-mass radial Bessel derivative (or check Gaussian monomials). Thus for x=A·r² and f=P(x)e^−x, the raised spatial polynomial in common Gaussian scale is L=P−P' and the raised nonnegative Fourier polynomial is exactly the old Q, with the new Gaussian prefactor (π/A)^22 instead of (π/A)^21. Cyclic files use variable 2x, so use P(x)=p(2x) and derive after that substitution. The 44D scalars are kept at their correct dimension and not differentiated. A=22 (native compact44),18 (native cyclic44),17 (both raised 42). For each P after its designated conversion and Fourier origin coefficient q0, the normalized scalar ray is
  F_λ(t)=(Aλ/22)^22 · P(Aλt)e^(−Aλt)/q0.
All four have exact nonnegative Fourier transforms by their source theorems and the dimension-walk identity; no angular claim is transported upward from 42. In particular angular positivity is from 44D packets at all times.

On 1≤λ≤5/4, the companion checker encloses the entire witness functional (not just samples) on 2000 closed intervals of width 1/8000, using 180 decimal fixed-point endpoints with exact BigInt outward rounding. Horner first translates the polynomial to an integer anchor so its narrow interval evaluation is robust to cancellation. To bound exp(−x), enclose exp(x) by the exact rational power series, using its geometric remainder above the final term m with ratio x/(m+2), then invert monotone bounds. Conservative approximate minima of the resulting **lower endpoints**, not claimed optimizers, are:
old44 .1019274098097; cyclic44 .1019145211118; compact42 .1018000373850; cyclic42 .1022106300980. Each is proved strictly >407/4000 exactly. The proof uses no externally computed transcendental constants or floating comparisons; float values are displayed only after exact assertions.

For λ≥5/4, prove P(x)e^−x≥−η globally on x≥5A/4. Chosen η (in the same order) are (5·10^−14,10^−11,1.1·10^−12,10^−11). Check closed intervals to x=220; beyond that every absolute monomial x^j e^−x is decreasing because j≤81<220, and their sum at 220 is already less than η. Hence the witness functional is bounded below by (5A/88)^22(P(0)−ηΣN_i)/q0. The exact checks give respective diagnostic >.2910140, .7707566, .1045155, .3550718, all again strictly >407/4000. Thus the bank AND all finite mixtures are obstructed, for every λ≥1.

## Source pins and replay

Canonical alexlegeartis/SpherePackings, main 5981a7c76df5a0926e8334d096ddafa6e624937d. The checker verifies Git blob hashes before parsing. Paths and blob pins:
- verifications/lattice/compact_power6_adapted_20261117/dim44/input/frozen.json — 52f9fda085eae96d2d7d8bd5c5b7905693ed370a (3-feature).
- verifications/lattice/compact_matrix44_45_20261117/input44/frozen.json — f4d426500ae0b34ee33f56408c4e39bb907be119 (2-feature). Later independent audit verifies 44D geometric/PSD and scalar linkage in its AUDIT_RESULT.json.
- verifications/lattice/compact_power6_adapted_20261117/dim44/input/root_repair/repaired.json.gz — 821a04375014082c84c6c166b5836fb7182612af (native compact44).
- verifications/lattice/dim44/certificate.json.gz — a0fc5dbdcdc4d92c8e1ad4a2e87aaad389effded (native cyclic44).
- verifications/lattice/compact_power6_40_42_20261117/dim42/input/root_repair/repaired.json.gz — fc09405729841f0029c9e018d76f87e810258f29 (compact42).
- verifications/lattice/dim42_own/certificate.json.gz — 3b26f1bf6b17b6338d6bda1ca652a98bba64fdc2 (cyclic42).

Run `node research/dim44-native-forward-bank-obstruction-20261130/verify.mjs .` from the repository root. The checker uses no third-party modules. Both gzipped compact scalar parents were actually read via connector base64 and a pure-hosted gzip inflater, rather than assuming content from tables. The modern external detailed compressed inputs are not premises. Any new attempt to improve meaningfully must leave at least one of this bank's tested ingredients (witness-sensitive scalar shape, angular moment matrix, or residual/reciprocal payment).