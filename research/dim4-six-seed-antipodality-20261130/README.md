# Three approximate axial pairs force the near-D4 volume branch in an actual 24-neighbor core

## Statement and scope

Scale so the ball radius is 1. Let \(0\) be a packing center in \(\mathbb R^4\), and choose any 24 other distinct packing centers \(y_i=(2+\delta_i)x_i\), where \(\|x_i\|=1\). Write \(\sigma=\sum_i\delta_i\). Suppose \(\sigma\le 3/100\), and only **six** of the directions, in three designated pairs, admit an orthonormal triple \(e_1,e_2,e_3\) such that
\[
 \|x_{j,\pm}\mp e_j\|+\delta_{j,\pm}/4\le \zeta=1/2000.
\]
No assumption of pairing is made for the other 18 directions, and no fourth axial pair is given. Then the directional root-sum-square mismatch \(d(W)\) to unit \(D_4\) is \(<49/125=.392\). In particular [Tomar, *The 24-cell conjecture in the all-contact case and near D4*, v2, Theorem 1.2](https://hexagonmath.org/pdf/2611.00390v2) gives the **full** Voronoi volume bound
\[
 \operatorname{vol} V_0\ge 8+\frac{2437}{20000}\,\sigma
\]
with equality only for the exact \(D_4\) shell. The theorem imposes no conditions on unchosen centers. Its Remark 7.12 additionally improves the actual directional mismatch to \(d(W)<.021709\), and gives that these are the only centers within \(\sqrt6\). Pairing by the \(D_4\) antipodes then gives total squared opposition \(<.000943\), using \(\sum_{\rm pairs}\|x+x'\|^2\le 2d(W)^2\). The strict baseline for general packings in the project remains \(\Delta_4<.629520189074\); no unconditional density or M25–27 claim follows.

A direct Gram test implies the six-anchor hypothesis: three positive seed directions with mutual absolute dots at most \(10^{-4}\), each with one designated near opposite whose directional sum with it has norm at most \(10^{-4}\), all with individual \(\delta\le .001\). If \(U\) is the matrix of the three positives, Gershgorin gives \(\|U^\top U-I\|_{\rm op}\le .0002\); polar rounding \(U(U^\top U)^{-1/2}\) moves each by at most \(.0002/(1+\sqrt{.9998})<.0001001\). The negatives move by at most another .0001 and the radial term is at most .00025. Exact orthogonal opposed contact pairs are included, but the result holds on an open neighborhood of that seed. This is a refinement of the prior all-12 opposition assumption, not an inference of the seed from radial slack alone.

## Proof

**1. Constrain every unmarked direction from the six anchors.** Let \(a=\delta_i,b=\delta_j\) for two distinct sites. Separation yields
\[
 x_i\cdot x_j\le\frac{(2+a)^2+(2+b)^2-4}{2(2+a)(2+b)}
 \le\tfrac12+(a+b)/4 \le s=.5075.
\]
The middle inequality clears denominators with nonnegative margin \(ab(6+a+b)/2\) when multiplied by \(2(2+a)(2+b)\). Extend the three seed axes to an orthonormal frame with \(e_4\). Write an unmarked direction as \(x_i=(v_i,\pm t_i)\), where \(t_i=|x_{i4}|\). The two anchor inequalities for each axis imply \(|(v_i)_k|\le a_i=.5+\delta_i/4+\zeta\le A=.508\) for \(k=1,2,3\). Therefore
\[
 t_i\ge \sqrt{1-3a_i^2}\ge .5-.8\delta_i-4\zeta\ge .474.
\]
At \(\zeta=0\) the middle estimate follows by squaring and using \((.64+.1875)\delta_i\le .05\). The derivative magnitude of \(\sqrt{1-3a^2}\) is less than 4 up to \(a=A\) by \(57A^2<16\).

**2. Force the missing two apices and all 16 octants.** Work in either fourth-coordinate hemisphere and take fourth coordinate positive for dot comparisons. Call a point axial if \(t_i>b_0=.995\). Two axial points in the same half would have dot \(>2b_0^2-1>s\). Two nonaxial directions in the same first-three sign octant cannot coexist. To see this, sign-flip the three coordinates and minimize the dot on two copies of the nonnegative part of the sphere in the box \([0,A]^3\times[0,b_0]\). For fixed second vector the objective is nonnegative linear. If two coordinates of the first vector are positive and strictly between their bounds, hold their sum of squares fixed and vary along the positive circle. The objective on that arc is concave because its second derivative is the negative of its two-coordinate contribution. Moving to an endpoint does not increase the minimum. Iterate, then do the same for the second vector; both minima can be taken with at most one coordinate not at a box endpoint.

The resulting ten candidate vectors are (i) a nonempty subset of coordinates from the first three set to \(A\), the others set to zero, and last coordinate \(c_k=\sqrt{1-k A^2}\), or (ii) last coordinate \(b_0\), one of the first three \(\rho=\sqrt{1-b_0^2}\), the others zero. This list is exhaustive since \(3A^2<1\), \(c_1<b_0\), and \(\rho<A\). Use the strict rational lower estimates \(c_1>.86,\ c_2>.695,\ c_3>.475,\ \rho>.099\). Two type-(i) vectors of sizes \(k,\ell\) overlap at least \(\max(0,k+\ell-3)\) times; type (i) and type (ii) must overlap if \(k=3\); type (ii) paired with type (ii) has dot at least \(b_0^2\). All ten lower comparisons exceed \(s\); smallest is .522917. Thus each half has at most eight nonaxial points and one axial point. There are 18 unmarked directions, so both halves have all eight octants and exactly one apex. If a horizontal coordinate is zero, assign any signs to zero coordinates for this counting step; every possible fixed assignment respects the upper bound.

**3. Use the global radial budget to control both apex tilt angles.** In each half \(h\in\{+,-\}\), write the apex as \((w_h,\beta_h)\) in that half's aligned coordinates, and \(\alpha_h=\|w_h\|\). Initially \(\beta_h>.995\), \(\alpha_h<.1\). There is a nonaxial point \(j\) in the same horizontal octant as \(w_h\). Since their horizontal dot is nonnegative, \(t_j\le s/.995<.511\). All three horizontal magnitudes of that point exceed .47, as \(1-.511^2-2A^2>.47^2\), so \(w_h\cdot v_j\ge .47\alpha_h\). Also \((1-\beta_h)t_j<.026\alpha_h\), using \(1-\beta_h=\alpha_h^2/(1+\beta_h)\). Apply the inequality in step 1 and \(t_j\ge.5-.8\delta_j-4\zeta\) to obtain
\[
 .444\alpha_h\le .25\delta_{\rm apex} + 1.05\delta_j+4\zeta.
\]
Here and below bounds on expressions proportional to \(\alpha_h\) can be non-strict when \(\alpha_h=0\), without changing any final strict inequality. Hence \(\alpha_h\le 2.37R_h+.00451\), with \(R_h=\delta_{\rm apex}+\delta_j\) and \(R_++R_-\le \sigma\). This gives each \(\alpha_h<.076\), the two-vector norm \(\|(\alpha_+,\alpha_-)\|_2<.0775\), \(\beta_h>.9971\), and \((1-\beta_h)/2\le .0191\alpha_h\).

**4. Match every remaining direction.** For any nonaxial point \(j\) in half \(h\), not necessarily in the apex octant, use \(\|v_j\|<.881\) from \(t_j\ge.474\), and compare to its hemisphere apex by step 1. This gives
\[
 t_j-.5\le .252(\delta_{\rm apex}+\delta_j)+.905\alpha_h.
\]
Indeed \(\beta_h t_j-\alpha_h\|v_j\|\le .5+(\delta_{\rm apex}+\delta_j)/4\), then divide by \(\beta_h>.9971\). Thus \(t_j<.577\), and each horizontal magnitude exceeds .388 by \(1-.577^2-2A^2>.388^2\).

Put \(E_j=\sum_{k=1}^4(|x_{jk}|-.5)^2\), the squared error from the sign vector divided by 2. The three horizontal errors in magnitude are at most .112 and the fourth is at most .077, so \(E_j<.044\). Let \(P_j=\sum_k(|x_{jk}|-.5)_+\) be the sum of positive errors. Step 1 and the apex bound give
\[
 P_j\le .905\alpha_h+.252\delta_{\rm apex}+1.002\delta_j+3\zeta<.101.
\]
Write \(N_j\) for the sum of negative error magnitudes. Unit norm gives \(N_j=P_j+E_j\). Since \(E_j\le P_j^2+N_j^2\), we get \(E_j\le 2P_j^2/(1-2P_j-E_j)\le2.66P_j^2\). Minkowski over the sixteen points gives
\[
 \|P\|_2 < .905\sqrt8\,(.0775)+1.002\sigma+12\zeta<.235.
\]
This charges each apex radial contribution on eight points with factor \(.252\sqrt8<1.002\); the sum of the two radial budgets (both apex radials plus all 16 nonapex radials) is at most \(\sigma\). The apex error squared is \(2(1-\beta_h)=2\alpha_h^2/(1+\beta_h)<1.002\alpha_h^2\) when nonzero. Include the six seed errors:
\[
 d(W)^2 < 2.66(.235)^2+1.002(.0775)^2+6\zeta^2
             = .1529182625 < .392^2.
\]
The matched directions \(\{\pm e_k\}_{k=1}^4\) plus every signed half-vector are rotated unit \(D_4\): rotate the \(e_1,e_2\) and \(e_3,e_4\) planes by 45 degrees in the usual representation \((\pm e_i\pm e_j)/\sqrt2\). This proves the application to Tomar.

## Exact real radial-only countercontrol at a larger budget

The three-seed theorem does not imply that radial slack alone forces all-pair opposition. In \(\mathbb R^3\times\mathbb R\), put \(\epsilon=1/75\) and \(c=\sqrt{1+2\epsilon-\epsilon^2}\). Before one common scaling by \(\sqrt2\), take the origin and the following 24 sites:
\[
 (r,\epsilon)\ (r\in D_3\text{ roots, 12});\qquad
 (u,1+\epsilon)\ (u=\pm e_i,\ 6);\qquad
 (c u,-1+\epsilon)\ (u=\pm e_i,\ 6).
\]
Each layer has minimum distance at least \(\sqrt2\) before scaling. A middle site differs from any upper or lower site by 1 in the fourth coordinate and at least 1 in the horizontal norm: a two-support root has a nonzero coordinate outside the other site's one-support. Upper–lower axial gap is 2. Central squared distances after scaling, in the same order, are \(4+2\epsilon^2,\ 4+4\epsilon+2\epsilon^2,\ 4\). This is a literal packing shell with \(\max_i\|y_i\|<2.014\) and \(.0813<\sigma<.082\), not a free Gram surrogate.

For any pair of sites whose directions were not opposite at \(\epsilon=0\), the unit directional sum at \(\epsilon=0\) has norm \(\ge1\). Each unscaled shell displacement has norm \(\le\sqrt2\,\epsilon\) because \(0<c-1<\epsilon\), so the normalized displacement is at most \(2\epsilon<.04\) (triangle inequality for the normalization). Hence any imperfect matching has an individual term at least \(.92^2\). For the nominally opposite matching the total is instead
\[
 E=\frac{24\epsilon^2}{2+\epsilon^2}+12\left(1-\frac{1+c-\epsilon^2}{\sqrt{4+4\epsilon+2\epsilon^2}}\right).
\]
The companion script uses only BigInt and directed square-root enclosures, giving \(.00450158<E<.00450160\). Thus this unique best matching misses the earlier \(9/2000\) opposition gate, even though every center is within \(2.014\). This is not a counterexample at the actual \(\sigma\le.03\) budget or to the conjectured Voronoi bound.

## Relation to the four-point certificate and next gate

[de Laat, Leijenhorst, and de Muinck Keizer, §5.1](https://arxiv.org/pdf/2404.18794) prove exact all-contact uniqueness. The pair term recorded by [Bhattacharya et al., v12, §5.13](https://www.preprints.org/manuscript/202606.0856/v12) has simple roots at \(-1,+.5\), double roots at \(-.5,0\); the exact-arithmetic robust perturbation estimate as stated has generic angular allowance only about \(2\cdot 10^{-26}\). The paper's cubic and quartic negative-overflow estimates are respectively \(8.75\cdot10^7\) and \(7.34\cdot10^9\). The radial separation inequality in step 1 gives the stronger physical sum bound \(\sum_{i<j}(x_i\cdot x_j-.5)_+\le (23/4)\sigma\), but simply substituting this for a uniform allowance does not establish a useful .03 certificate with those prefactors. This is a limitation of the quoted estimates, not an obstruction to a refit. The original exact data deposit is DOI 10.4121/74ce1c25-6fca-4680-8a36-e9c18e7e9594; the later companion README quotes redistributed ZIP MD5 02acd5270f7b3fa799abdeb5291706fd. The full matrix certificate was not independently replayed in this pass.

The remaining enabling step is to force a seed (three almost orthogonal very deep pairs), or another full-shell shape theorem for \(\sigma\le.03\), from genuine joint packing constraints. The argument above lowers the burden from matching 12 pairs to identifying three; it does not cover all 24-neighbor cells, budgets above .03, or any 25–27-neighbor case unconditionally.

Companion: `node verify.mjs` verifies all directed rational arithmetic; the box and packing proofs above supply the universal geometric comparisons.
