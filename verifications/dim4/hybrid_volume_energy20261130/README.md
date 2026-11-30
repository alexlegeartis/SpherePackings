# 4D general density: joint Voronoi volume and anchored energy

**Result (arbitrary packings):** the density is at most the previously registered *exact* rational bound minus \(741/490000000000000\), which is \(0.62952018965995955414883427\dots <0.629520189660\). The predecessor exact value is \(0.62952018966147179904679345\dots\), displayed as \(<0.629520189662\). The strict exact decrease is \(1.51224489795918\dots\times10^{-12}\); not a significant numerical decrease, not the conjectured \(D_4\) density, and not a lattice-only statement. The new mechanism joins two independent local statistics at the periodic mean, not by taking the better of two global bounds.

## Precisely attributed prerequisites

1. SpherePackings prior package verifications/dim4/refinement_energy20261115/, which extends [Felpix bb97550](https://github.com/Felpix-Studios/sphere-packing/tree/bb97550ba47ad92bacfee567843888be16895a23/preprints/D4). Old certificate.json Git blob 00c8b386371d764ff5dd1701008fc5b8775a3286, polynomials.json blob 6090c55b2acef0805ed57fd38d08f10f697a1b90, gram_credits.json blob bc9fbffa7c0514ef55eedca06ab49b58af7b1b8b, vendor/D4/data/census_floors.json blob 77e186e9de36d680a03b9db3e8395d85ae5c1945, vendor/D4/paper.tex blob c86c3e218a5793e5157142c436d1c4d84d8d7436. In paper.tex lines 75–109, Theorem 2.1 proof and eq:grouping; prior PROOF.md §3 below its “joint lower bound” and §4; vendor/D4/verify/stage4_graph_slack/README.md for the pointwise graph energy saving of \(3/10^6\) (added exactly once). The existing complete pair/cyclic/PSD/affine-volume package is not altered.
2. [Bhattacharjee, Bhattacharya, Mandal, Bhattacharya v12](https://doi.org/10.20944/preprints202606.0856.v12), Nov. 19 2026; [versioned text](https://www.preprints.org/manuscript/202606.0856/v12). Proposition 41, §8/Table 7 (HTML corresponding lines 3400–3414 and 4912–4917) gives safe union-of-caps ceilings \(L_{24}=3.2539\) and \(\max_{24\le M\le30} L_M=3.3274\), for other centres with distance strictly below \(\sqrt6\); Theorems 23 and 25 give cell volume \(>8\) for \(M\le23\) and \(M\ge31\). Thus for every packing cell around a given centre at min separation 2, \(V_c>v_l=7.7759\), and for \(M=24\) it is \(V_c>v_b=7.8494\), by taking the clipped ball volume \(9\pi^2/8\) minus these cap union ceilings. These local results need no saturation. Theorem 34 proof states the common floor and even adds a positive annular correction; that correction is not used in this extension. It uses v12's proved bounds, not the old arXiv abstract's stronger superseded claim. The exact degree-five polynomial for a directional hole is from v12 Proposition 32 (HTML lines 2500–2524), but its sign is fully replayed in this extension. No annulus theorem proved during this same round is invoked here.

## The three-way pointwise inequality

Use \(E_c\) for the physical energy of the existing min-separation-one kernel, **minus** the already-credited constant graph saving \(3/10^6\) in energy units. Thus the existing local census says \(E_c\ge \beta\), with unique binding group \((N,j)=(24,1)\) after its degree-16 and other-radius increments, and every other group retains an exact gap \(>9.297\times10^{-7}\). Here \(N\) is count within \(R_5\), and \(j\) first of five nested radii containing them all. Binding means exactly 24 points within \(R_1=501473/500000\) in the old min1 normalization, and no further point inside \(R_5=102597/100000\). Write \(V_c\) for the true full Voronoi cell volume after rescaling all distances by 2, and \(M\) for the number of other points with rescaled distances below \(\sqrt6\). Then every binding group always has \(M\ge24\).

In the binding group let \(S_k=\sum_{i,j} Z_k(u_i\cdot u_j)\), \(Z_k=U_k/(k+1)\), of its 24 close unit directions \(u_i\). The old degree-16 computation in prior PROOF.md §3 actually retained the expression
\[
 H_R+\sum_{k=5}^{9}\beta_kS_k\ \ge\ N^2c_0-Np_1(1)+\sum_{k\ge1}(c_k+\beta_k)S_k ,
\]
where the physical harmonic Gram energy pays \(\beta_k S_k\) only for degrees 5–9 and \(\beta_k=0\) elsewhere. The previous registered floor dropped the final sum. The sum is nonnegative term by term and \(a_k=c_k+\beta_k>0\) for each \(1\le k\le5\). In particular \(a_5\simeq6.95592\cdot10^{-12}\) is the **residue after** deducting the degree-five polynomial coefficient, not a fresh credit of its original Gram amount. All other physical Gram, angular and graph premises are unchanged.

If \(M\ge25\), an additional centre direction \(v\) satisfies \(u_i\cdot v\le(6+d_1^2-4)/(2\sqrt6\,d_1)<0.614039\), \(d_1=2R_1\), by packing and the monotonicity of \((s^2+d^2-4)/(2sd)\) in both lengths in the intervals \(2\le d\le d_1,\ 2\le s<\sqrt6\). Each derivative numerator is positive since \(s^2,d^2\in[4,6]\). The square of the displayed bound is checked exactly. The v12 Proposition 32 polynomial \(h=\sum_{k=0}^5h_k Z_k\) (literal coefficients in replay) is strictly negative on \([-1,0.614039]\), with \(h_0>0\). The replay expands and validates the v12 SOS identity \(-h=(1+t)A(t)^2+(.614039-t)B(t)^2+R(t)\) using \(R_0>\sum_{j>0}|R_j|\). Addition and Cauchy imply \(|\sum_i Z_k(u_i\cdot v)|\le\sqrt{S_k}\), so \(\sum_i h(u_i\cdot v)<0\) forces
\[
 E_c-\beta\ \ge\ \sum_{k=1}^5 a_k S_k\
 \ge\ \frac{(24h_0)^2}{\sum_{k=1}^5h_k^2/a_k}\ >\ g=\frac{171}{2000000000000}.
\]
Every \(S_k\ge0\), every denominator in the sum is strictly positive, and the exact inequality for \(g\) is checked. The derived ratio is about \(8.5598376381\times10^{-11}\). This is a new way to spend only an explicitly previously discarded residual: the old rounded p1 contribution is unchanged.

Set \(\lambda=g/(v_b-v_l)=57/49000000000>0\). Then for **every** centre,
\[
 E_c+\lambda V_c\ \ge\ \beta+\lambda v_b.
\]
Indeed:
- If binding, \(M=24\), then \(V_c>v_b\) while \(E_c\ge\beta\).
- If binding, \(M\ge25\), then \(V_c>v_l\) and \(E_c-\beta>g=\lambda(v_b-v_l)\).
- If nonbinding, \(V_c>v_l\) and the existing runner-up energy gap is much larger than \(g\).

## Average transfer, volumes and strictness

For any periodic packing with \(N_0>0\) sites per full-rank period cell of volume \(W\) in the old min1 units, Voronoi cells tile Euclidean space up to their shared boundaries. The sum of volumes per period (one translate of each site cell type) is \(W\): equivalently integrate the periodized indicators over any fundamental cell. The old min1 ball volume is \(\pi^2/32\) and actual density \(\delta=(N_0/W)(\pi^2/32)>0\). The rescaled factor \(2^4=16\) therefore yields \(\bar V=16W/N_0=\pi^2/(2\delta)\). No assumption that the centres themselves form a lattice is made. Voronoi cells of a full-rank periodic point set are bounded, independent of saturation.

Before the pointwise minimum is brought in, the exact grouping in the pinned vendor proof gives, for a finite patch \(P\) of min1 separated points, 
\[
 \sum_{x,y\in P} f(y-x)\ \le\ |P|(f(0)+A)-\sum_{c\in P}E^{\rm phys}_{c,P}.
\]
This follows by adding the actual anchor energy sums, after which pair coefficients are bounded by the existing pair sign and triples occur as certified cyclic sums. There is no assumption of a uniform pointwise floor in this inequality. For a large periodic patch, finite support of the kernel means the removed neighbours affect only boundary centres, with a bounded contribution per site, and Schwartz \(f\) handles the tails as in the vendor proof. Poisson then gives 
\[
 \delta\ \le\ U_{\rm raw}-\tfrac{1}{8}\,\overline {E^{\rm phys}}
 = U_{\rm raw}-\tfrac{3}{8000000}-\tfrac{1}{8}\bar E
 \ \le\ U_0-\frac{\lambda}{8}(v_b-\bar V),
\]
with \(U_0=U_{\rm raw}-3/8000000-\beta/8\) exactly the preceding rational objective. The factor \(1/8=(\pi^2/32)/(\pi^2/4)\) is unchanged. The known graph saving has been removed from \(E_c\) and charged only here; there is no repeat.

Let \(v_m=7.839\). If \(\delta\le\pi^2/(2v_m)\), then it is already below the proposed rational ceiling. Otherwise \(\bar V=\pi^2/(2\delta)<v_m\) and hence
\[
 \delta\le U_1=U_0-\lambda(v_b-v_m)/8=U_0-\frac{741}{490000000000000}.
\]
The replay proves \(\pi^2/(2v_m)<U_1<0.629520189660\) using directed rational Machin arctan bounds and checks all 124 original rows. Thus there is a **uniform** numerical ceiling \(U_1\) on periodic packings, not merely a strict periodic inequality with the same endpoint. Repeat any min1 packing patch in a cube of side \(L\) with period \(L+1\). Translates remain 1-separated; the density loss is a factor \((L+1)^4/L^4\to1\). The vendor finite-patch argument then gives the same non-strict \(U_1\) for arbitrary packing upper density, from which the quoted strict decimal follows. The periodic/nonperiodic transition cannot erase the strict decimal margin, since \(U_1\) itself is strictly smaller.

## Replay

From the repository root:

```sh
python -B verifications/dim4/hybrid_volume_energy20261130/verify.py
```

The exact delta checks the pinned Git blobs, 124-row census, original objective, Gram residuals, the hole polynomial and final strict rational inequality. It is not a full re-run of the [prior package](../refinement_energy20261115/) or the independently attributed volume argument in v12. A separate exact-rational replay of the new arithmetic reproduced the complete bound. See those sources for the original continuum and volume proofs.
