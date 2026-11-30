# Full-width exterior Voronoi volume in dimension 4

30 November 2026. The density of any packing of congruent 4-balls is **strictly below 0.628063471**. This improves the [preceding 0.628063960](../d4-adaptive-exterior-20261130/) and [Kevin Li’s unrestricted estimate listed by Cohn](https://cohn.mit.edu/sphere-packing/#31). The stronger bound comes from an exterior wedge previously unused inside each angular footprint. The figures below are volume credits in the normalization with unit balls.

Inputs are [Li’s pinned truncated Voronoi certificates](https://github.com/Felpix-Studios/sphere-packing/tree/9f99d46e7a8e2e9417181bc82629c93f575b9539/preprints/D4), with conservative quotient \(U=0.628071145232134\) on the crop of radius \(R=\sqrt{3/2}\); the [interior graph credit >0.00000259](../d4-sign-graph-credit-20261130/); and the [ordinary and long vertex bounds](../voronoi_exterior_4_7_20261130/) \(q_0=\sqrt{8/5}\) and one vertex beyond \(q_1=1.27828\). The exterior cone idea is from [Bhattacharjee et al., v12, §7.10](https://doi.org/10.20944/preprints202606.0856.v12).

## 1. Keep the original angular footprint and use the part below the crop plane

The cone of a tip at \(q\) contains at axial height \(h\in[1/q,q]\) a 3-ball of radius \((q-h)/s\), \(s=\sqrt{q^2-1}\). Set \(b=(q-R)/(Rs)\), \(w=\arctan b\). The old volume \(V(q)=\pi(q-R)^4/[3(q^2-1)^{3/2}]\) is from all cone points with \(h\ge R\), whose directions are within w.

At a spherical angle \(\theta\in[0,w]\) from this same tip take radial range \(\varrho\in[R,R/\cos\theta]\). Then \(h=\varrho\cos\theta\le R\), lateral radius \(h\tan\theta\le Rb\le(q-h)/s\), and \(h\ge R\cos w>1.21>1/q\). The last comparison holds uniformly for \(q\in[q_0,H]\), \(H=1.308\): \(b<.081\) and \(R/\sqrt{1+.081^2}>1.21\), whereas \(1/q_0<.8\). So this region lies in the same cone and actual cell, lies outside the same crop, and is disjoint in volume from the old axial-height portion. It uses exactly the same angular support, so no greedy disjointness calculation changes.

Its volume is
\[
 J(q)=\pi R^4\int_0^w(\sec^4\theta-1)\sin^2\theta\,d\theta
 =\pi R^4\left[\frac{b^3}{3}-\frac{\arctan b-b/(1+b^2)}{2}\right].
\]
The derivative of the bracket with respect to b is \(b^4(2+b^2)/(1+b^2)^2\), giving the exact useful bound \(J(q)\ge 2\pi R^4 b^5/[5(1+b^2)^2]\). In particular J increases in q because b does. Its lower formula also increases in b, so it may use the same downward tangent-ratio bound in numerator and denominator. The new per-tip credit is \(V+J\).

## 2. Greedy audit and exact near/far accounting

If any tip reaches \(H=1.308\), shorten it to H and choose a vertex that supports the opposite direction at distance at least 1. The original H and chosen opposite directions are >90° apart and hence their H and ordinary \(q_0\) cone portions are disjoint, including the new wedges. The exact replay gives far exterior \(>.00009969000\).

Otherwise all actual vertex radii are in \([q_0,H]\). Sort directions by their actual radii descending, retain a direction only if separated from every previously retained direction by more than the sum of their widths. Every rejected original vertex v is within \(w(v)+w(q)\le2w(q)\) of a retained blocker of radius \(q\ge\|v\|\). For any unit direction x the containing unit ball makes some original vertex support \(x\cdot v\ge1\), so x lies within \(\arccos(1/\|v\|)\) of that direction. This proves the covering radius \(\beta(q)=\arccos(1/q)+2w(q)\) for the blockers and thus total cap area fraction \(\sum p(q)\ge1\), \(p=(\beta-\sin(2\beta)/2)/\pi\). The actual retained exterior cone/wedge pieces remain disjoint in space by their angular footprints, despite the enlarged *covering* caps overlapping.

Independent derivative audit: \(b'=(Rq-1)/(R(q^2-1)^{3/2})>0\), and \(\beta'=1/(q\sqrt{q^2-1})+2b'/(1+b^2)\). The supplied rational checks prove \(\beta<.9\), \(\beta'<3.2\), \(p'/4000<.00034133333333334\). On all \([q_0,H]\), \(V'(q)=\pi(q-R)^3(q^2+3Rq-4)/[3(q^2-1)^{5/2}]>.0003576045\). Hence \((V+J)-p/4000\) is strictly increasing as before.

The tighter positive lower baselines are \(V(q_0)+J(q_0)>.00000624797\) and \(V(q_1)+J(q_1)>.00001844050\), with conservatively unchanged \(p(q_0)<.079\), \(p(q_1)<.091\). The first retained tip is long. At least 13 retained tips give \(>.00009341614\) by the twelve ordinary and one long baselines. At most 12, put \(k\le11\) other retained: lower exterior is \(.00001844050+k\cdot.00000624797+(1-.091-k\cdot.079)/4000\), whose minimum at \(k=11\) is .00009716817. Far and both near cases therefore prove \(>.000093415\) uniformly.

## 3. Endpoint and replay

This term REPLACES the old exterior credit and ADDS to the separate graph credit supported inside \(B_R\). The checked upper expression, with \(v_4\le(355/113)^2/2\), is \(U/[1+U(.000093415+.00000259)/v_4]\). It is about .6280634709739676 and strictly below .628063471. Each step is pointwise on actual Voronoi cells; routine saturation and volume averaging preserve arbitrary-packing scope.

Run `node replay.cjs` without dependencies or downloads. It checks the numerical inequalities with exact rational enclosures, including the cone start, the wedge credit, the cover estimates and the endpoint. It does not rerun the imported Li drivers or recertify the interior graph credit.
