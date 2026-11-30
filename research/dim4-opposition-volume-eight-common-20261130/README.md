# Unrestricted 4D: orientation-free opposition volume, and a real eight-common-neighbor pressure test

30 November 2026. Unit balls, center separation at least 2. No density bound is changed. Live unrestricted 4D \(<0.629520189074\); target D4 \(\pi^2/16\). The interim density .620 corresponds to mean \(V=\pi^2/1.24=7.959358388\ldots\). Neither result below asserts that every cell or the mean reaches this threshold.

## 1. A direct tight-core volume theorem, without identification with D4

Let 0 be any packing center with 24 marked neighbors \(y_i^\pm\), \(i=1,\ldots,12\), all at distances in \([2,D]\), \(D=501473/250000=2.005892\). Put \(w_i^\pm=y_i^\pm/\|y_i^\pm\|\). If they admit a pairing with
\[
 \sum_{i=1}^{12}\|w_i^++w_i^-\|^2\le 1/250,
\]
then the actual cell has volume \(>7.9600\), already over the interim .620 target volume. If the directions are exactly antipodal, the lower bound improves to \(>7.9615\); lengths need not be equal even within a pair. In both cases there is **no other center within** \(2\sqrt{8/5}\). The strictly smaller opposition-square interval is an open, orientation-free condition and requires no \(D_4\) matching. For an actual 24-core-plus-extra configuration of the previous angular-distance separation theorem, the new result forces **failure of every such opposition pairing**. It does not deduce this condition from a generic tight radial census.

A practical observation: any direction has at most one possible opposite partner at chord error \(\le1/2\). Two such partners would have inner product at least \(2(7/8)^2-1=17/32\), which is impossible for the tight core. Thus testing the pairing on actual coordinates involves only a unique matching, not a combinatorial minimization.

### Polar angular hole excluded with degree 4

Write \(w_i^\pm=v_i\pm a_i u_i\) with \(v_i=(w_i^++w_i^-)/2\), \(u_i\) unit perpendicular to \(v_i\), and \(a_i=\sqrt{1-\|v_i\|^2}\). Then \(E_{\rm opp}:=\sum\|v_i\|^2\le1/1000\). Put \(s=25147/50000=.50294\) and \(s_0=63/125=.504\). All actual pair cosines are \(<s\) by the law of cosines (monotonicity in the radii), and
\[
 |u_i\cdot u_j|\le (s+E_{\rm opp}/2)/(1-E_{\rm opp})<s_0,
\]
by averaging the two physical sign combinations with product equal to the sign of the axis dot. Let \(Z_k=U_k/(k+1)\) denote the \(S^3\) zonal kernel (Chebyshev second kind), \(S_k=\sum_{i,j}Z_k(u_i\cdot u_j)\). The polynomial \(p_A(t)=t^4-A^2t^2\) has coefficients
\[
 c_0(A)=1/8-A^2/4,\qquad c_2(A)=9/16-3A^2/4,\qquad c_4=5/16.
\]
The choice \(A=s_0\) is nonpositive off the projective diagonal, giving the familiar sharp-at-D4 even-moment bound
\[
 c_2(s_0)S_2+c_4S_4\le 24(s_0^2-1/4)=0.096384 .
\]

For an extra \(z\) at distance at most \(2\sqrt{8/5}<2.53\), its unit direction \(v\) would satisfy \(v\cdot w_i^\pm<b=127/200=.635\), by the actual law-of-cosines inequality and the precise \(D\). Put \(t_i=v\cdot u_i,\ s_i=\|v_i\|\). Then \(a_i|t_i|\le b+s_i\), hence \(t_i^2<9/20\) and \(t_i^2-b^2<(33/25)s_i\); these follow with \(s_i<.032\) and \(a_i^2\ge.999\). Since \(\sum s_i<.11\), it would give \(\sum p_b(t_i)<.066\). The addition formula \(|\sum_i Z_k(v\cdot u_i)|\le\sqrt{S_k}\) and weighted Cauchy then force
\[
 c_2(s_0)S_2+c_4S_4 \ \ge\
 \frac{(12c_0(b)-.066)^2}{c_2(b)^2/c_2(s_0)+c_4}>.1,
\]
a contradiction. This uses the physically actual extra, not a mean harmonic-energy term at \(10^{-9}\) scale.

### Volume at \(U=8/5\): outside excluded, exact pair support, physical height compensation

Take radius \(\sqrt U\), \(U=8/5\), and use inclusion–exclusion on its caps cut by the marked neighbors. All outsiders are now excluded at this radius. Let \(C(h)\) be one cap with height \(h\) from the origin (plane offset), \(P(h_i,h_j;t)\) its unordered pair overlap at cosine \(t\). Write \(P_*(t)=P(1,1;t)\). In the projected plane of the two normals, angle overlap on its circle of radius \(r\) is \([2\arccos(1/r)-\arccos t]_+\) and each perpendicular two-disc has area \(\pi(U-r^2)\). Consequently \(P_*(t)=0\) for \(t\le1/4\), and
\[
 P_*'(t)=\frac{\pi}{4}\frac{(U-2/(1+t))^2}{\sqrt{1-t^2}}\quad(t\ge1/4).
\]
This is increasing and \(<.07\) through \(s_0\), so \(P_*\) is convex and has that Lipschitz bound.

To get a sharp pair minorant for the 12 projective axes, put \(F(w)=P_*(\sqrt w)/w\), extended as zero near \(w=0\). It is convex through \(w=s_0^2\). Here is a short analytic verification. Write \(t=\sqrt w,\ a=1/4,\ h(t)=(2-3t)/(1-t^2)>0\). The derivative \(P_*'(x)\) is a positive constant times \((x-a)^2 g(x)\), where \(g=1/[(1+x)^{5/2}(1-x)^{1/2}]\), and \(-(\log g)'=h\) is decreasing. Hence \(P_*(t)/P_*'(t)\ge(t-a)/3+h(t)(t-a)^2/12\), by integrating \(g(x)/g(t)\ge1+h(t)(t-x)\) over \(a\le x\le t\). The sign of \(F''(w)\) is the sign of \(t^2P_*''-5tP_*'+8P_*\); divide by \(P_*'\), substitute the bound just proved and multiply by \(3(t-a)(1-t^2)\). The resulting lower polynomial is \(7/16+(19/32)t-(33/8)t^2+t^3/2+4t^4\), with strictly positive Bernstein coefficients on \([1/4,.504]\) (exactly \((45/128,2241/8000,92247/500000,83104947/10^9,86269883/7812500000)\)). Convexity across \(w=a^2\) follows from zero value and zero derivative there. The tangent at \(w=1/4\), multiplied by \(w\), is a valid minorant of \(P_*(\sqrt w)\). It has the shape \(K(w^2-\alpha w)\) with \(K>0,\alpha<1/4\): \(K=4P_*'(1/2)-16P_*(1/2)>0\) and the value at \(1/4\) is positive. Its nonconstant even zonal coefficients are positive. Therefore addition positivity on the 12 axes gives unordered sum ≥\(48P_*(1/2)\), exactly calibrated to the D4 pair count: the lower bound is \(K[144(1/8-\alpha/4)-12(1-\alpha)]/2=48K(1/4)(1/4-\alpha)\).

Now restore actual direction pairs at virtual heights 1. For each pair \(i,j\), consider the two physical cosines whose sign product matches the sign of \(u_i\cdot u_j\). Their average is \(a_i a_j |u_i\cdot u_j|+v_i\cdot v_j\), at worst lower than the axis cosine by \(1.01(s_i^2+s_j^2)\). Jensen plus the Lipschitz bound gives total unordered pair volume at least
\[
 96P_*(1/2)-2(0.07)(1.01)\,11 E_{\rm opp}
 =96P_*(1/2)-\mathcal D .
\]
The other pairs only add nonnegative overlap.

Next, raising any one cap height from 1 to its actual \(h_i=\|y_i\|/2<1.003\) refunds more single cap mass than it can cost in pair overlaps. A potential overlapping normal must have cosine \(>1/4\), so at most one of the two directions in each other opposite pair qualifies: their cosines sum to \(2w\cdot v_j<.064\), while two would require a sum exceeding .5. Thus there are at most 11 candidate pair partners per cap, and none within its own pair. In a single-height section at \(h\in[1,1.003]\), the 3-ball has radius \(\le.775\), and any other cap cuts it only at projected offset at least \(1-1.003s>.495\). If the radius is smaller than this offset the further cap is empty. The maximal lost pair-volume derivative is \(\pi(.775-.495)^2(2\cdot.775+.495)/3\). The refunded one-cap derivative is at least \(4\pi(.77)^3/3\); this exceeds 11 times the former. This pays the pair debit sequentially at arbitrary actual heights, even before the triple weight reduction.

### Tight physical triple debit

Use the actual triple cap overlaps, not those of an unphysical flattened packing. Sum of the six squared edge excesses above 4 among \(0,y_1,y_2,y_3\) is \(E<8/5\) when there is a positive triple overlap, by the centroid identity. In slack coordinates \(t_i=x\cdot y_i-\|y_i\|^2/2\ge0\) at its centroid \(g\) one has \(\|x-g\|^2+\tfrac12\sum t_i\le d_*=(8/5-E)/16\). The Gram matrix \(G_3\) is bounded below by \(2I+2\mathbf1\mathbf1^T-(E/2)I\): each nonorigin excess contributes an off-diagonal pair with least eigenvalue \(-1/2\) per unit, and each origin excess least eigenvalue \((1-\sqrt3)/2>-1/2\). Transverse fibers over the three slack coordinates therefore give the upper triple volume \(128d_*^{7/2}/(105\sqrt{\det G_3})\) by one beta integral. The next refinement uses the present tight radii.

For each constituent pair with Gram matrix \(G_2\), the circumradius squared of its triangle with 0 is \(s_c^2\ge4/3\) and \(\le16/(12-E)\). The upper bound follows from \((64+16e+4F+J)/(48+8e+4F-e^2)\) for its own excesses, with \(e\le E\), \(F\) their second and \(J\) their third elementary symmetric function; \(eF\ge3J\) closes the comparison. Also \(\det G_2\le12+6E\). Put \(D_*=U-s_c^2\), \(D_{\min}=U-16/(12-E)>0,\ D_{\max}=U-4/3\). With \(m=1/2-E/8,\ M=1/2+E/8\), the two linear slack coefficients \(2\lambda_i\) at the circumcenter are at most \(\alpha=(1-m)/(1-mM)\); this follows from \(2\lambda=(1-a)/(1-ab)\), with the two off-diagonal/diagonal ratios in \([m,M]\). Tight lengths give \(d_i^2\le4+\delta,\ \delta=.024\), and \(G_2\)'s off-diagonal is \(>0\) for an overlapping pair and at most \(2+\delta\). Thus the diagonal of \(G_2^{-1}\) is at most \((4+\delta)/(16-(2+\delta)^2)<\beta=17/50\). On nonnegative slack coordinates of sum \(v\), the quadratic norm term is at most \(\beta v^2\), by convexity and the endpoints of that simplex (sharper than its largest full eigenvalue).

Integrate the actual lower transverse-disc area \(\pi(D_*-\alpha v-\beta v^2)\) times the slack factor \(v\), up to its positive zero \(v_*\). The integral without \(\pi\) is exactly \(D_*v_*^2/6+\beta v_*^4/12\); since \(v_*\ge D_*/K\), \(K=(\alpha+\sqrt{\alpha^2+4\beta D_{\max}})/2\), this lower pair volume is at least
\[
 \frac{\pi D_*^3}{6K^2\sqrt{\det G_2}}\left(1+\frac{\beta D_*}{2K^2}\right).
\]
The two improvements (simplex diagonal and quadratic fiber integration) are important. Exact interval arithmetic on 1600 closed bins in \(E\), using right endpoints for \(K,\det G_2/\det G_3\) and the factor decrease in \(D_{\min}\), and left endpoint for the decreasing ratio \(d_*^7/D_{\min}^6\), gives \(\Gamma/P<.0137\) for every constituent pair. Monotonicity of that last ratio follows directly from its log derivative \(-7/(8/5-E)+6/(2-E)-6/(12-E)<0\).

There are at most five actual third centers for any fixed pair. For base pair excess \(e\), the two dot coordinates of the normal projection of a putative third center differ from fixed terms by \((a-b,a-c)/2\), with \(0\le a\le\delta,\ b,c\ge0,\ b+c\le8/5-e\). The squared distance between two such normal projections is at most \((8/5-e+\delta)^2/[2(2-e/2)]\le(8/5+\delta)^2/4\), by the triangle diameter and the Gram minimum. Perpendicular projected norms have squared size at most \(4+\delta-(4-(8/5)/2)^2/(12+4\delta)\), by projection on \(y_1+y_2\). Two of their directions at angle at most \(60^\circ\) would have total actual squared distance bounded by the sum of these last two bounds, \(45322001/11812500<4\); a zero projection can only be alone. Thus at most five, and summing the three charges from each triple gives total triple debit \(<.023\) of actual pair volume. The lower cubic inclusion–exclusion is valid whether or not there are further intersections.

Combining, the true cell volume is at least
\[
 |B_{\sqrt U}|-24C(1)+(1-.023)96P_*(1/2)-\mathcal D .
\]
Exact one- and two-cap formulas (or the planar radial integral above) and rational arctangent bounds give this \(>7.9600\) on the stated whole opposition region; drop \(\mathcal D\) for exact opposition to get \(>7.9615\). The goal is conditional coverage of a large local geometry, not an assertion that almost all centers occur there. For example mixing the uniform \(7.9600\) bound with the generic \(7.7759\) floor would require the remaining bad fraction to be under about \(0.35\%\) in an otherwise worst-case mean estimate. No such fraction bound is proved. What remains is an orientation-free extraction from a general 24 shell, or a genuine alternative volume/mean inequality on nonpaired crowded shells.

## 2. Actual adverse facet pressure test even at eight shared contacts and target .620

This is a different negative statement about a proposed adjacency discharge: **“facets with at most eight shared near neighbors have nonnegative intrinsic angle-volume charge at .620” is false.** This is stronger than repeating the earlier nine-neighbor counterexample for this specific proposed counting repair. It is not a counterexample to actual cell volume, to a two-cell full-volume estimate, or to the global .620 target.

Place endpoints \(0,2e_0\). Use the 8 common contact positions \((1,\sqrt3\,u)\), where the \(u\)'s form a square antiprism in \(S^2\): four top points at height \(h=4/7\), horizontal radius \(c=\sqrt{33}/7\), and azimuths multiple of \(\pi/2\); four bottom points at height \(-h\), same radius, azimuths shifted by \(\pi/4\). Every mutual \(u\) dot is \(<1/3\): the same-row maximum is \(16/49\), and opposite-row maximum \(33/(49\sqrt2)-16/49\). Thus all packing distances among these 10 real sites are legal, and there are no contact edges among the 8 co-neighbors.

There is **no other center simultaneously within \(9/4\) of both endpoints** in any packing extension, an explicit margin over using exact touching counts. The support on \(S^2\) of the eight normals is at least \(\min(h,c/\sqrt2)=h\), by choosing the row of the vertical sign and the nearest of its four azimuths, then using concavity as a function of absolute height. If \(z=(1+s,w)\) were an additional such center, \(C=s^2+\|w\|^2\) satisfies \(3+2|s|\le C\le(9/4)^2-1-2|s|\); thus \(|s|<2,\ \|w\|\ge\sqrt3\). Its separation from the eight known positions would give \(\max_u u\cdot(w/\|w\|)\le(C-1)/(2\sqrt3\|w\|)\le((9/4)^2-2)/6<4/7\), contradictory.

In the plane \(x_0=1\), the original facet is \(Q_0=\{p:u\cdot p\le1/\sqrt3,\ u\in U\}\). Let \(f(x)=(1+x)^{-2}\), \(\delta=.620\) and charge
\[
 J(Q)=|Q|/4-\frac{1}{4\delta}\int_Q f(\|p\|^2)\,dp.
\]
Four-dimensional solid angle in this plane really is the integral of \(f\); the factor \(1/(4\delta)\) is exactly the target mean volume \(\pi^2/(2\delta)\) divided by the area \(2\pi^2\) of \(S^3\). The exact average of \(f\) on \(Q_0\) is **greater than .624**, so \(J(Q_0)<-|Q_0|/620\).

Here is an integer-algebraic certificate of that last statement. In \(p'=\sqrt3p\), restrict to the nonnegative vertical half and first horizontal quadrant, multiplying by symmetry; put \(u=h p'_3,\ X=c p'_1,\ Y=c p'_2\). The domain is
\[
0\le u\le1,\quad0\le X,Y\le1-u,\quad X+Y\le\sqrt2(1+u).
\]
Its volume-normalized metric is \(R^2=(49/99)(X^2+Y^2)+(49/48)u^2\), bounded by \(49/48\) by convexity from the two endpoint bounds. The quadrant domain is two simplices (split the square along \(X=Y\)) minus one corner tetrahedron: set \(l_x=1-u-X,l_y=1-u-Y\); the removed tetrahedron satisfies \(u/(3-2\sqrt2)+(l_x+l_y)/(2-\sqrt2)\le1\), all nonnegative. On the standard simplex the integral of \(x^i y^j z^k\) is \(i!j!k!/(i+j+k+3)!\). Integrate the positive partial sum through degree 15,
\[
 f(R^2)\ge(48/97)^2\sum_{k=0}^{15}(k+1)
       \left[\frac{1617-784(X^2+Y^2)-1617u^2}{3201}\right]^k .
\]
This is exact Taylor of \((1+R^2)^{-2}\) about its maximal \(R^2=49/48\), a truncated geometric derivative with positive remainder. Integrals are in \(\mathbb Q(\sqrt2)\); after dividing by the domain volume their value is \(>.624\) by an integer comparison \(A+B\sqrt2>0\), with diagnostic \(0.6244861444\ldots\). No sampling or independence of trimming sites is needed.

Finally an arbitrary extension cannot remove any point of \(Q_0\) with \(\|p\|\le1/\sqrt3\). For an outside \(z=(1+s,w)\), the squared-distance gap to \(z\) versus the endpoints is \(C-1-2p\cdot w\ge C-1-2\sqrt{C/3}\ge0\) since \(C\ge3\). So every part removed from the facet has \(\|p\|^2\ge1/3\), where the charge density is positive since \(f\le9/16<.620\). Actual \(J\) decreases under any trimming, stays strictly negative, and the facet stays actual and 3-dimensional. Maximal saturated extension exists. No use was made of an artificial array of unattainable simultaneous facet constraints.

Credit/scope: prior [v12 §7.3](https://www.preprints.org/manuscript/202606.0856/v12) gives unrelated geometric case splits and the earlier pinhole approach; the [angular separation proof](../dim4-crowding-angle-gap-20261130/) shows \(d>0.225\) for the same crowded tight core. This proof uses neither that \(d\) as a volume surrogate nor the tiny residual harmonic transfer. Using the same angle-charge normalization and trimming protection as the earlier nine-common-neighbor pressure test, the eight-contact antiprism and its stronger negative result at .620 establish an explicit new barrier to a threshold-by-common-count repair. The compound note is local progress only; ordinary density stays unchanged. Run `node verify.mjs` to reproduce the exact arithmetic comparisons and interval checks.
