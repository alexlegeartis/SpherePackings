# 4D unrestricted: crowded 24-core volume/energy inequality without degree five

**Result.** The unrestricted four-dimensional packing density is strictly below **0.629520189074**. This is an exact but small improvement of `143567/245000000000000` over the [previous certificate](../hybrid_volume_energy20261130/); it does not materially narrow the gap to the $D_4$ lower bound. The new geometric step controls the binding M=25–27 shells. All packings allowed, no lattice or saturation assumption. Pin the inherited 4D energy, census and volume inputs as in the [previous volume-energy package](../hybrid_volume_energy20261130/): v12 DOI 10.20944/preprints202606.0856.v12, §8 Prop.41 and Table 7; complete old SpherePackings 4D proof and original exact energy \(\beta\) at the unique binding group \((24,1)\). The [previous hybrid](../hybrid_volume_energy20261130/) used a tiny residue in degree five. The new inequality avoids both that harmonic and the v12 degree-five hole polynomial exactly.

## The actual geometry

At a binding centre c in minimum-distance-2 units, there are precisely 24 core centres \(Y_0\) within \(D_0=2R_1=501473/250000\), and no other centre of radius at most \(D_1=2R_5=102597/50000\). Suppose actual count \(M\) below \(\sqrt6\) is \(24+m\), \(m=1,2,3\). Let \(d\in(D_1,\sqrt6)\) be the radius of the closest extra. Use the core alone, really deleting the m extra centres, not projecting any point or replacing by hypothetical directions. Its clipped cell in radius \(r_0=\sqrt{3/2}\) has volume \(>v_0=7.8494\) by Prop.41 at exactly 24: that proposition is for any legal 24-set, so it applies to this selected core independent of the rest of the original packing. Restore the m extra centres. Each takes at most one actual cap of \(B_{r_0}\) of bisector height \(d/2\); neither ignoring their existing overlaps nor adding true exterior centres can invalidate
\[
 V_c\ge \max\{v_m,\ v_0-m\,S(d)\},\qquad
 (v_1,v_2,v_3)=(7.7759,7.8153,7.7943).
\]
Here \(V_c\) is full cell volume; the displayed estimate already holds for its \(r_0\) crop because no centre of radius \(\ge\sqrt6\) cuts it. \(v_m\) are the v12 Table 7 lower values of \((9\pi^2/8)-U\), validated in the arithmetic replay, not new optimized intervals.

With \(H=(r_0-d/2)_+\), the single-cap estimate is
\[
 S(d)\le \frac{8\pi}{15}(2r_0)^{3/2}H^{5/2}\left(1-\frac{5H}{14r_0}\right).
\]
Derive by perpendicular sections: at depth \(t\in[0,H]\), radius square \(t(2r_0-t)\). Use \((1-t/(2r_0))^{3/2}\le1-t/(2r_0)\) and integrate the resulting polynomial times \(t^{3/2}\). The familiar cap is decreasing in \(d\), so the exact upper enclosure at any left endpoint bounds all caps of that interval. This radial loss complements, but does not reuse or assume, the previous wider-annulus arguments.

## A degree-four-only angular debit

For every rational right endpoint \(r\ge d\), the nearest extra has normalized direction \(v\) and every core direction \(u_i\) satisfies
\[
 v\cdot u_i\le s(r):=\frac{r^2+D_0^2-4}{2rD_0}.
\]
This is the true pair packing condition, and the ratio is increasing in both radii on the required ranges. Take the fixed rational root \(b=-137/500\) and
\[
 p_r(t)=(t-s(r))(t+1)(t-b)^2=\sum_{k=0}^4p_k(r)Z_k(t),\quad Z_k=U_k/(k+1).
\]
This is nonpositive on the entire \([-1,s(r)]\) by factors. The old certified residuals \(a_k\) for degrees 1–4, after retaining the old binding energy \(\beta\), are simply the positive polynomial coefficients \(c_k\) in pinned polynomials.json blob 6090c55b2acef0805ed57fd38d08f10f697a1b90. They were unused after the old bound discarded all upward angular terms. Write \(S_k=\sum_{i,j}Z_k(u_i\cdot u_j)\ge0\). If \(p_0(r)>0\), nonpositivity at the actual extra and the spherical addition formula give
\[
 E_c-\beta\ge \sum_{k=1}^4a_kS_k\ge
 G(r):=\frac{(24p_0(r))^2}{\sum_{k=1}^4p_k(r)^2/a_k}.
\]
The second step is weighted Cauchy, since \(24p_0\le\sum|p_k|\sqrt{S_k}\). If \(p_0(r)\le0\) set \(G(r)=0\), retaining old nonnegative energy excess. No degree-five residue, interpolation grid, assumption that the code is nearly a design, or second use of an existing energy term.

## Exact joint payment on the entire crowded branch

Let \(\lambda=1/2000000\), and \(v_*=7.8484\). In a distance bin \([l,r]\) use both genuine bounds at once:
\[
 E_c-\beta+\lambda(V_c-v_*) \ \ge\
 G(r)+\lambda\bigl(\max\{v_m,v_0-m S_{\rm upper}(l)\}-v_*\bigr).
\]
The right-end angular polynomial applies to **all** \(d\le r\), the left-end cap majorant to **all** \(d\ge l\). The interval sum is not a pointwise evaluation on a grid. The companion verifier covers all \([D_1,49/20]\supset[D_1,\sqrt6]\) by adaptive dyadic leaves, bounding square roots by integer isqrt brackets and \(\pi\) by the rational Machin series. It proves positive margin over \(v_*\) in **7, 12, 38** leaves for the three actual M cases, max depth 4, 5, 8. Minimum lower slack from exact hosted BigInt was \(1.9662\cdot10^{-10},1.3864\cdot10^{-10},6.8115\cdot10^{-11}\), respectively. A fixed binary split alone sacrifices the concurrent counterbalancing terms and loses most of the improvement; here they are both retained in each interval, as required by the actual mixed geometry.

Other cases are untouched: binding M=24 directly has \(V_c>v_0\); binding M≥28 has \(V_c>8\) from v12 Thm.2 and Thm.25 (strict is not needed). Binding M<24 is impossible. Nonbinding groups have an existing energy gap \(>9.297\cdot10^{-7}\), enough to absorb \(\lambda(v_*-7.7759)\). Thus the joint inequality \(E_c+\lambda V_c\ge\beta+\lambda v_*\) now holds globally. At the periodic mean, the independently audited [average transfer](../hybrid_volume_energy20261130/) at \(v_{\rm mid}=7.839\) deducts exactly \(47/80000000000=5.875\cdot10^{-10}\) in density units from the **original** pre-hybrid exact objective, rather than adding this debit to the earlier improvement. This is over 388 times the previous hybrid's allowance, but still tiny relative to the separation from \(D_4\). Main result is a concrete geometry-dependent positive ledger for all original 24-core plus 1–3-extra configurations, with a transparent exact mechanism and no fifth-degree crutch.


## Reproduction and strict quote

Run `python -B verifications/dim4/hybrid_crowded_core20261130/verify.py` from the project root. It checks the previous exact census and its arithmetic, both inherited bounds and the new three continuum partitions. It checks the exact inequality π²/(2×7.839) < U₀−47/80000000000 < 0.629520189074, so either the packing density is already below the quote or the periodic mean argument supplies the stricter rational value. The previous package's finite-to-periodic limit handles arbitrary packings. The full inherited scalar/cyclic and v12 geometric certificates are attributed dependencies, not rerun by this small replay.
