# Unrestricted 4D: the conditional middle-volume bridge, and eight deformed guards

30 November 2026. Unit-ball packing, center distance at least 2, ordinary \(D_4\) cell volume 8. These are two local theorems, not a new unrestricted density bound or a solution of the twenty-four-cell conjecture. Live unrestricted registry is \(<0.629520189074\), commit `b7c40e40d4c3300a040be497c619fc327d7bc105`; the target is \(\pi^2/16\).

## 1. Main result: conditional middle twenty-four-shell volume

Let exactly 24 centers \(y_i\) other than 0 have norm less than \(\sqrt6\) (others may be arbitrary at or beyond \(\sqrt6\)). Write \(\sigma=\sum_i(\|y_i\|-2)\). Let \(d(W)\) be the minimum over a common orthogonal alignment and bijection to the unit \(D_4\) directions \(r_i\) of \((\sum_i\|y_i/\|y_i\|-r_i\|^2)^{1/2}\). Then:
- If \(d(W)\le1/48\) and \(0.030\le\sigma\le0.155\), the actual cell has \(V>8+0.0078\).
- The same angular hypothesis through \(\sigma=0.160\) gives \(V>8+0.0062\) on the whole interval \(0.030\le\sigma\le0.160\).
- More broadly in direction, \(d(W)\le1/40\) and \(0.030\le\sigma\le0.140\) give \(V>8+0.0017\).

Here the normalization of \(d(W)\) is the root-sum-square in Theorem 14 of v12. The first conclusion, combined with Tomar’s small-outward-displacement theorem below, supplies the **volume** implication requested, under its angular premise, in [Bhattacharjee et al. v12, §7.3(ii)](https://www.preprints.org/manuscript/202606.0856/v12). It does **not** supply their §7.3(i) extraction of \(d(W)\le1/48\) from a spherical code with positive slack. [Tomar, Theorem 1.2](https://hexagonmath.org/pdf/2611.00390v2) independently covers \(d(W)\le2/5,\ \sigma\le3/100\); in particular it supplies the lower end of the v12 conditional radial interval. Ordered support heights here may differ, and the direction errors need not be artificially separated or produced by any common translation or linear deformation. The polynomial sign computations in the replay check monotone rational remainders on closed bins, not constraints on sampled orientations.

### Ideal facets and basic integral

Use the triality coordinates \(R=\{\pm e_i,\ \frac12(\pm1)^4\}\) for the unit root directions, \(P_0=\{r_i\cdot x\le1\}\), \(K_0=2\operatorname{conv}R\). Here \(P_0\) has 24 vertices \(\pm e_i\pm e_j\), all norm \(\sqrt2\), and each facet \(F_i\) is an octahedron of 3-volume \(4/3\), barycenter \(r_i\). For example \(F_{e_1}\) is \(x=e_1+v\) with transverse \(\|v\|_1\le1\). Signed permutations and an orthogonal Hadamard matrix divided by two preserve \(R\) and act transitively on the facets. The gauge of \(K_0\) on \(F_{e_1}\) is exactly \((1+\|v\|_\infty)/2\): it is one half the support function of \(P_0\), the sum of the two largest absolute coordinates. This also shows \(\mathrm{vol}(P_0)=24(4/3)/4=8\).

Write \(y_i=2h_i w_i\), \(s_i=1-1/h_i\ge0\), \(u_i=(w_i-r_i)/h_i\), \(q_i=2y_i/\|y_i\|^2=(1-s_i)r_i+u_i\). Set \(b=\sigma/(2+\sigma)\), and let \(U\) be an upper bound for \(d(W)\). Then
\[
s_i\le b,\quad \sum_i s_i\ge b,\quad \sum_i s_i^2\le b^2,\quad \sum_i\|u_i\|^2\le U^2.
\]
For the square bound, \(\delta/(2+\delta)^2\) is increasing for \(\delta\le2\), where \(\delta=\|y_i\|-2\); apply this to \(s_i^2=\delta_i[\delta_i/(2+\delta_i)^2]\). Also \(1-r_i\cdot q_i\ge s_i\).

Suppose the actual cell contains the model \(P=\{q_i\cdot x\le1\}\cap\kappa K_0\) for \(0<\kappa\le1\); the valid \(\kappa\) is specified below. Integrate radially through ideal facets, using the identity \(\mathrm{vol}(P)=\frac14\sum_i\int_{F_i} m(x)^{-4}\,dA\), where \(m=\max_j q_j\cdot x\) also maximized with the gauge of \(\kappa K_0\). This follows from dilation of the cones over the facets and distance 1 to each nominal facet. Convexity \(m^{-4}\ge5-4m\) yields
\[
 \mathrm{vol}(P)\ \ge\ 8+\frac43 b-\mathcal R-\mathcal M-\mathcal X.
\]
Here the leading gain is the integral of \(1-q_i\cdot x\) on its ideal facet. The remaining nonnegative debits are ridge changes, off-ridge switching, and hull trimming. It is valid to bound the difference between the new maximum and \(q_i\cdot x\) by summing the positive competing differences, including the hull-gauge difference. No estimate of a cap overlap with an assumed sign is needed.

### Mirror ridge switch, off-ridge switch, and outer clipping

For a contact pair \(r_i\cdot r_j=1/2\), \(F_i\cap F_j\) is a common equilateral triangular ridge. In the \(e_1\)-facet coordinates, \(r_j=(e_1+\zeta)/2\) for a three-coordinate sign vector \(\zeta\). In the orthant with this sign, write transverse \(v=(1-z)v_*\) with \(v_*\) on the ridge triangle \(\zeta\cdot v_*=1\). The 3-volume element is \((1-z)^2 dz\,dA(v_*)/\sqrt3\). For \(x_*=r_i+v_*\),
\[
 (q_j-q_i)\cdot(r_i+v)
 =(q_j-q_i)\cdot x_*-z(q_j-q_i)\cdot v_*,
\quad
(q_j-q_i)\cdot v_*\ge (1-b)/2-\sqrt2\,U.
\]
The same slope lower bound holds from the other facet. Integrating the positive linear ramp to infinity (a favorable upper bound) and mirroring the two orientations converts the two positive-square halves into one square on the same ridge, with factor \([1-b-2\sqrt2\,U]^{-1}\). On a ridge,
\[
(q_j-q_i)\cdot x_*=(s_i-s_j)+(u_j-u_i)\cdot x_*.
\]
In ridge measure \(dA/\sqrt3\) the mass is \(1/2\), and the normalized uniform triangle has second moment operator of norm \(4/3\): its centroid has squared norm \(4/3\), perpendicular to its two-dimensional covariance with eigenvalues \(1/12\). The contact graph is 8-regular with least adjacency eigenvalue \(-4\). One analytic check uses the 4-cube Walsh decomposition for the signs and their incidences with the eight axes; the replay independently checks the exact matrix polynomial with eigenvalues contained in \(\{8,4,0,-2,-4\}\). Hence
\(\sum_{i\sim j}(s_i-s_j)^2\le8b^2\) using nonnegative \(s_i\), and
\(\sum_{i\sim j}\|u_i-u_j\|^2\le12U^2\). The triangle inequality in the sum of ridge \(L^2\) spaces gives
\[
\mathcal R\le \frac{(2b+2\sqrt2\,U)^2}{1-b-2\sqrt2\,U}.
\]

For any contact orientation \((i,j)\), put \(T_{ij}=(s_i-s_j)_++\sqrt2\|u_i-u_j\|\le T=b+2U\). The exact ideal gap on an orthant of the nominal octahedron is
\[
 1-r_j\cdot x =z/2+\sum_{\text{mismatched coordinates}} |v_k|.
\]
The true competing difference is at most \(T_{ij}-(1-b)(1-r_j\cdot x)\). For one mismatched coordinate, extend the ramp integral in \(z\) and that coordinate over the positive quadrant, and bound the remaining length by 1. It is \(T_{ij}^3/[3(1-b)^2]\), with three such orthants. For two mismatched coordinates, the same integration with all three variables gives \(T_{ij}^4/[12(1-b)^3]\), also three times. For three mismatches the ideal gap is at least \(1/2\), and \(T<(1-b)/2\) in the certified ranges. An orthogonal root pair has ideal gap \(1-\sigma_k v_k\), with \(v_k\) a coordinate of the octahedron. Sections at depth \(z\) below that vertex have area \(2z^2\); integrating gives \(T_{ij}^4/[6(1-b)^3]\). Other pairs have ideal gap at least 1 and do not contribute. Minkowski on the oriented contact graph yields
\[
\sum_{\vec{i\sim j}}T_{ij}^2\le (\sqrt8\,b+\sqrt{48}\,U)^2=J.
\]
Indeed only one orientation contributes each radial difference squared, whereas the angular part is counted twice; the same upper bound works for the oriented orthogonal graph by its degree 6 and the trivial Laplacian norm bound 12. Thus
\[
\mathcal M\le J\left[\frac{T}{(1-b)^2}+\frac{5T^2}{12(1-b)^3}\right].
\]

For the exterior, use [v12's convex shell protection](https://www.preprints.org/manuscript/202606.0856/v12), Proposition 22 / Proposition 38. For an actual other center \(|z|\ge\sqrt6\), separation gives \(2z\cdot y_i\le\|z\|^2+\|y_i\|^2-4\). Therefore \(6y_i/(\|y_i\|^2+2)=2k(h_i)w_i\), \(k(h)=3h/(2h^2+1)\), is on the origin side of its bisector. So is its convex hull. Use \(1-\frac25(h-1)\le k(h)\le1\) for \(h\ge1\), by multiplication and a quadratic polynomial. If
\[
 \gamma=\sqrt{(\sigma/5)^2+U^2},\qquad\kappa=1-\sqrt2\,\gamma,
\]
then \(\|k(h_i)w_i-r_i\|\le\gamma\). The support of \(K_0\) is at least \(\sqrt2\|x\|\), so by support-function comparison the protected hull contains \(\kappa K_0\). This proves the required \(P\subseteq V\).

On facet \(F_i\), put \(e_i=q_i-r_i\), \(T_i=\kappa^{-1}-1+\sqrt2\|e_i\|\). The positive hull-gauge difference can be upper bounded by
\[
 \left[T_i-\frac{1-\|v\|_\infty}{2\kappa}\right]_+.
\]
Sum the six corresponding vertex ramps with \(v_k\) signed instead of \(\|v\|_\infty\) and integrate their \(2z^2\) sections. This gives at most \((2\kappa)^3 T_i^4\le8T_i^4\) per ideal facet. The same bound is valid if a ramp extends past the octahedron end, by bounding the whole section by \(2z^2\). Finally \(\|e_i\|^2=(1-h_i^{-1})^2+h_i^{-1}\|w_i-r_i\|^2\), so \(\sum \|e_i\|^2\le b^2+U^2\). The triangle inequality in \(\ell^4\) gives
\[
 \mathcal X\le8\left[24^{1/4}(\kappa^{-1}-1)+\sqrt2\sqrt{b^2+U^2}\right]^4.
\]
All three right sides increase with \(\sigma,U\), where the denominators are positive; exact integer bounds also verify the strip cutoff \(T<(1-b)/2\). For each interval of length \(1/1000\), the replay uses \(4b/3\) at its lower endpoint and upper debits at its higher endpoint. Radicals are enclosed by exact square comparisons at a rational \(10^{-9}\) denominator. This produces the three stated margins (minimum boxes start at \(0.030,0.159,0.139\), respectively).

### Literal non-affine example that genuinely needs a region beyond the usual crop

Take the 24 unit directions in the stated frame. For the four directions \(\pm e_1,\pm e_2\) use \(\pm c e_i+s e_3\), where \(t=3/500,\ c=(1-t^2)/(1+t^2),\ s=2t/(1+t^2)\), and put these centers at radius \(203/100\). Put the other 20, unchanged in direction, at radius \(20001/10000\). All 276 pair distances are checked by integer fractions; the origin distances are \(>2\). Every marked site is within \(1/16\) of its nominal \(2r_i\). Any extra center at radius \([2,\sqrt6]\) would have distance to some nominal site at most \(\sqrt{10-4\sqrt3}\), by root covering \(1/\sqrt2\), and thus distance to its actual match \(<2\). The shell stays exactly 24 under every packing extension.

The direction distance is exactly \(d(W)^2=8(1-c)=144/250009\), in \((1/48^2,1/40^2)\). For the indexed alignment the mixed moment matrix is \(\operatorname{diag}(4+2c,4+2c,6,6)\), so the best orthogonal alignment is the identity. Any matching as good as identity has every matched ideal direction within \(0.036\) of the other after rotation, since the individual direction changes are \(<0.012\) and the candidate aggregate \(<0.024\). Its ideal Gram entries then agree by a \(0.5\) gap, so that permutation is a root-set isometry and reduces to the same indexed optimization. The actual shell is not centrally symmetric (reflection of an unchanged axis point in the centroid gives no shell point, checked exactly), and is therefore not any invertible affine image of a \(D_4\) star. Its total \(\sigma=61/500\) gives the true-cell lower \(>8.0088\) from the bound above.

Yet the actual crop at radius \(\sqrt{3/2}\) is \(<7.9985\). Each moving cap within that ball remains inside its ideal old cap since \(s\sqrt{3/2}<0.015\), and the unmoved caps only retreat. The increased volume is at most the sum of individual retreats, \(\frac{2\pi}{3\sqrt2}\sum(h_i-1)<(3/4)\sigma=0.0915\). The exact ideal crop is below 7.907; the companion independently encloses the arctangents in the ideal cap formula. This witness lies beyond Tomar's radial window and beyond the \(1/48\) angular premise in v12 §7.3(ii); it is not an equality or a scalar ε-adjustment of a previously covered pure push-out. No claim is needed about all other tests of that preprint.

## 2. A different guard theorem using just eight centers, with positive shear

First, exact subset containment. The **sufficient** condition that exact \(D_4\) contacts contain one of the three orthogonal root pairs through each of the 24 ideal cell vertices is already in [v12, case (e)](https://www.preprints.org/manuscript/202606.0856/v12). For containment of the fixed reference 24-cell under every arbitrary packing extension of just that substar, it is also necessary. At an ideal cell vertex \(v\), the active root normals form an octahedron centered at \(v/2\); a subset contains its center in its convex hull iff it has an opposite pair. If no selected pair is active, separate \(v/2\) from the active convex hull. By subtracting a multiple of \(v\) (all active roots and \(v/2\) lie on \(v\cdot r=1\)), obtain a direction \(d\) with \(d\cdot v>0\), \(d\cdot r\le0\) for selected active roots. Then \(q=v/2+\epsilon d\) satisfies \(\|q\|\le1\) and \(q\cdot r\le1/2\) for all selected roots, but \(q\cdot v>1\). The inverse point \(z=2q/\|q\|^2\) is a genuine allowed extra center cutting that vertex. This is a converse about containing this reference cell, not about its volume. At least 8 selected roots are necessary by counting 24 corner pairs and six incidences per selected root. Equality forces each root's six orthogonal companions, hence one of the three 8-vertex orthogonality components (axes, half signs of each parity). So the minimum guards are precisely the triality orthoplexes.

### General small Gram shear restores more volume than it loses

Now let the eight nominal neighbors be \(\pm2a_i\), where \(a_i\) are unit, \(A=[a_1,\ldots,a_4]\), \(G=A^TA=I+E\), and \(k=\max_{i\ne j}|e_{ij}|\le1/125\). With these **exact** neighbors present,
\[
 \mathrm{vol}(V_0)\ge 8+k/40 .
\]
If \(k>0\), the conclusion \(\mathrm{vol}(V_0)>8+k/100\) still holds when eight actual centers lie individually within \(k/10000\) of these nominal positions, with no actual contact or exact antipodality assumed. No information on any additional neighbors is required.

For every other actual \(z\), \(q=2z/\|z\|^2\) obeys \(\|q\|\le1,\ |A^Tq|\le1/2\) componentwise. Put \(p=A^T q\) and \(x=Ay\), so the protected cell cuts are \(p\cdot y\le1\), with
\[
 p\in[-1/2,1/2]^4,\quad p^TG^{-1}p\le1,\qquad\text{and known guard slabs }\ |Gy|_\infty\le1.
\]
This is a universal lower set from the individual separation constraints, not an assumption that different outside cutters coexist.

The basic repaired region starts with \(B=\{\|y\|_1\le2,\ |Gy|_\infty\le1\}\). Each discarded signed slab in \(2B_1\) has **exact** volume \(\frac13\prod_{j\ne i}(1-e_{ij}^2)^{-1}\). To compute it, the tilted inequality forces the sign of \(y_i\) (since \(\max |e_{ij}|<1/2\)); in each other sign orthant only the vertex \(2e_i\) is above the plane. The truncated simplex has fractions \(1/2\) toward zero and \(1/[2(1-\sigma_j e_{ij})]\) along the three coordinate edges. Summing its volumes over the eight signs proves the formula. A union bound thus lowers the volume of \(B\) by at most \(8k^2/(1-k^2)^3\) from 8. Meanwhile \(\|E\|_{\rm op}\le3k,\ \|E\|_F^2\le12k^2,\ \operatorname{tr}E=0\) give \(\det A\) in absolute value at least \(1-3k^2/(1-3k)\), by the elementary log Taylor bound on every eigenvalue. The combined toll is \(<33k^2\).

For each sign corner \(\sigma\), put \(X_\sigma=-\sigma^TE\sigma\). The cube point \(p_0=\sigma/2\) has \(p_0^TG^{-1}p_0\ge1+X_\sigma/4\) because \(G^{-1}\succeq I-E\). The quadratic value at any \(p\) differs below that at \(p_0\) by at most \(2\|G^{-1}\|_{\rm op}(2-\sigma\cdot p)\), using \(\|p-p_0\|\le2-\sigma\cdot p\) and the quadratic expansion at \(p_0\). Consequently every allowed \(p\) has
\[
 \sigma\cdot p\le2-\delta_\sigma,\qquad
 \delta_\sigma=(1-3k)(X_\sigma)_+/8.
\]
Conditional uniform signs with \(\sigma_i\sigma_j=-\mathrm{sgn}(e_{ij})\) for a maximal entry have mean \(X_\sigma=2k\); all other Walsh terms average to zero. Hence \(\sum_\sigma (X_\sigma)_+\ge16k\), giving \(\sum \delta_\sigma\ge2(1-3k)k\). Each clipped corner allows the protected apex \(\sigma/(2-\delta_\sigma)\) (and it is within the eight guard slabs). In its matching sign octant, use as base the sum \(2\) slice of \([2k,1-2k]^4\), signed accordingly. These points lie in the known slabs; the base area is \((4/3)(1-4k)^3\), by homothety from the central sum slice of \([0,1]^4\). The height outside the original \(\ell^1\) ball is \(\delta_\sigma/(2-\delta_\sigma)\). Added pyramids are disjoint, since they lie in different sign octants and outside the base region. Their total physical volume is at least \(|\det A|(1-4k)^3(1-3k)k/3>0.29k\). With the quadratic toll \(33k^2\), it is enough for \(k/40\) on the entire stated range.

For the perturbation statement, set \(\rho\le k/10000\) and \(c=1+2\rho+\rho^2/4\). Each actual matched guard \(w'\) has \(\|w'\|\ge2\); separation gives \(w'\cdot q\le1+(\|w'\|^2-4)\|q\|^2/4\). Its nominal \(w=\pm2a_i\) then satisfies \(w\cdot q\le c\). Thus \(q/c\) satisfies the nominal constraints, and the nominal protected polytope can be scaled by \(c^{-1}\) against every outsider. A nominal point in its guard slabs has \(\|x\|\le2/\sqrt{1-3k}<4\). The actual guard bisector value there is at most \(1+\rho\|x\|/2\le1+2\rho\le c\), so the same scaling protects against the eight actual guards. Finally \(c^4\le1+13\rho\), and \((8+k/40)/(1+13\rho)>8+k/100\), with exact endpoint comparisons.

### One shear: the simple lower set fails, the actual ball constraint repairs it through 0.12

For \(G=I+\alpha(e_1e_2^T+e_2e_1^T)\), \(\alpha=|a_1\cdot a_2|\in[0,1/2]\) after signs, the simple subset \(A B\) without using the pole's unit ball has physical volume
\[
 \sqrt{1-\alpha^2}\left[8-\frac{4\alpha^2}{3(1-\alpha^2)}
   +\frac{16\alpha^4}{3(1-\alpha)(1+\alpha)^3}\right] < 8\quad(\alpha>0).
\]
For example at \(\alpha=1/2\) it is \(628\sqrt3/162\). To verify, take \(s=|y_1|+|y_2|\). Below 1 both sign-pair widths are \(s\); above 1 the widths are \((2-(1+\alpha)s)_+/(1-\alpha)\) or \((2-(1-\alpha)s)/(1+\alpha)\). Each occurs twice. The remaining two-coordinate area is \(4-2s^2\) below 1 and \(2(2-s)^2\) above. Without the upper positive-part adjustment the second term displayed is the exact decrement; restoring the clipped negative linear tail adds the last term. The correction is smaller than the decrement for \(\alpha<1\).

For opposite first coordinate signs in \(p\), symmetric averaging in the metric gives \(\sigma\cdot p\le1+\sqrt{1-\alpha}\): the optimal two equal last-coordinate magnitudes are \(1/2\), and the two equal opposite first magnitudes are \(\sqrt{1-\alpha}/2\). This follows by maximizing \(2x+2y\) under \(2x^2/(1-\alpha)+2y^2\le1,\ x,y\le1/2\), using monotonicity up to \(y=1/2\). It adds eight protected apex pyramids as before, now with central cube bases \([0,1]^4\) sum=2 all inside the shear slabs in those sign octants. Therefore the true cell volume is bounded below by
\[
 \sqrt{1-\alpha^2}\left[8-\frac{4\alpha^2}{3(1-\alpha^2)}
     +\frac83\frac{1-\sqrt{1-\alpha}}{1+\sqrt{1-\alpha}}\right] >8
 \quad (0<\alpha\le3/25).
\]
The square-root factor is \(>99/100\) on this range; the last ratio is \(\alpha/(1+\sqrt{1-\alpha})^2\ge\alpha/4\). The quadratic toll is at most \((800/199+400/297)\alpha^2\) and the linear gain at least \(0.66\alpha\). No claim is made that the full protected volume fails for larger shear, only that the simpler pre-repair lower set fails.

## A supplementary translated-shell check and exact replay

For a translated, dilated shell \(y_i=\lambda r_i+t\), suppose \(2\le\lambda\le2.006\), \(h=\|t\|\le.02\), and put \(\delta=\lambda-2\). Its actual cell has volume at least 8, strictly greater than \(8+14\delta\) if \(\delta>0\). The shell bisectors translate to exactly \(t+\{y:\lambda H(y)+t\cdot y\le(\lambda^2-\|t\|^2)/2\}\). Direction pairing and the convex fourth-power radial inverse give a finite-shell cell volume at least \(8[(\lambda-h^2/\lambda)/2]^4\). Separations imply \(h\le1.5\delta\), and \(\kappa\le1+2\delta\) follows by direct substitution. The exterior large-root bound follows by squaring against \(\sqrt2-\delta(1+1/\sqrt2)\), which is positive; the small root is even \(<(1+\sqrt2)\delta<.015\). At \(\delta\le.006\), the 24-ball corner union costs at most \(6075000\,\delta^4<1.4\delta\) as stated. This audit is not relied upon by either new proof.

Run `node verify.mjs` in this directory with no numerical solver: it certifies the interval ledger, exact root spectra and guard incidence counts, rational small-shear constants, physical non-affine witness, and unperturbed crop formula. The exact arithmetic and theorem have been checked independently; no density rows change. The next genuinely unclosed step remains marker-free extraction under the complete 24-neighbor geometry or the general 25–27 cases, not a local-volume or global SOTA claim.


### The boundary count is automatic under the new shell metrics

The main theorem may equivalently start with *any* 24 distinct marked neighbors meeting a row's metrics; the separate exactly-24-inside-\(\sqrt6\) premise then follows. In fact every marked site has \(\|y_i\|\le 2.16<\sqrt6\) and \(\|y_i-2r_i\|\le .16+2.16(.025)=.214\). For any potential other site with \(2\le\|z\|\le\sqrt6\), ideal covering \(1/\sqrt2\) gives a nominal site at distance at most \(\sqrt{10-4\sqrt3}\), using monotonicity in \(\|z\|\). The sum \(\sqrt{10-4\sqrt3}+.214<2\), contradicting separation from its marked actual match. This uses only \(\sqrt3>173/100\) and \(77/25<(893/500)^2\). This does not assume or prove that every arbitrary wide-angle 24-site core satisfies the marked metric.
