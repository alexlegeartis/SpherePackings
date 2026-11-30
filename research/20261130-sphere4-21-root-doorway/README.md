# Two short additions close the exceptional 21-root doorway at M≥25 in dimension four

30 November 2026. Unrestricted packings of unit balls in dimension **4**. Here \(M\) is the number of **neighbors**, not dimension. No new global density upper bound.

## Result and exact scope

Let \(0\) be a packing center, and suppose the packing contains 21 exact contacts consisting of a \(D_4\) shell with an exceptional triple removed: the three removed roots make pairwise angle \(60^\circ\). After rotation and dividing all physical coordinates by \(\sqrt2\), write these contacts as the ordinary integer roots
\[
 S=\{\pm e_i\pm e_j:i<j\}\setminus\{r_2,r_3,r_4\},\qquad r_j=e_1+e_j.
\]
This is precisely the exceptional shape left by the exact-21 version of [Bhattacharjee–Bhattacharya–Mandal–Bhattacharya v12, §7.1, Corollary 11](https://www.preprints.org/manuscript/202606.0856/v12): their protected-vertex argument covers the other 21-root deletion patterns. The star form is without loss: the supports of pairwise \(60^\circ\) roots form a star or triangle, signs agree on each shared coordinate, and the normalized 4×4 Hadamard transform sends the all-positive triangle to the star up to one coordinate sign (v12 Proposition 14). The theorem below does not infer a 21-root template from radial counts alone.

If **two other actual centers** have physical distance at most \(2.0161\) from \(0\), then at most **one further center** has distance at most \(\sqrt6\). Thus \(M\le24\). No directional matching of the two additions, restrictions on their total radial slack, exact contact of the two additions, or saturation is assumed. In particular the profiles \(M=25,26,27\) containing 23 sites within \(2.0161\) with this 21-site anchored shape are empty. The proof applies to all further centers, not just an arbitrarily selected shell.

There is an open version: the 21 marked sites can each be within \(1/20000\) of their individual nominal roots **in the coordinates divided by \(\sqrt2\)**, with no exact contact condition. If two other centers are physically within \(2.0157\), the same conclusion \(M\le24\) holds. This is a quantitative neighborhood of a prescribed template, not a statement that observed radius alone identifies that template.

The radial condition really matters. A literal packing given below has these same 21 exact contacts and four more centers strictly inside \(\sqrt6\) (so \(M=25\)); all four extra radii are \(\sqrt{17/3}\), and its clipped volume \(T>8.04065\). Thus it refutes a shape-only count claim without being a small-volume counterexample. The generic \(M=25,26,27\) case and the \(M=24\) volume branch remain unresolved. The best project unrestricted upper remains \(.629520189074\), above the working \(.620\) target and \(D_4\)'s \(\pi^2/16\).

## 1. Actual packing in inverted coordinates

Use scaled coordinates, minimum center separation \(\sqrt2\). To any extra center \(z\) attach \(q=2z/\|z\|^2\). For a nominal exact contact \(r\in S\), \(\|z-r\|^2\ge2\) gives \(q\cdot r\le1\), i.e.
\[
 q\in C=\{x:r\cdot x\le1\ \text{for all}\ r\in S\}.
\]
Write \(q=(t,u)\), \(u\in\mathbb R^3\). The retained horizontal roots give \(|u_i|+|u_j|\le1\), hence \(\|u\|^2\le1\) and \(\|u\|_1\le3/2\). For the first assertion take \(b=\max |u_i|\): if \(b\le1/2\) the squared norm is at most \(3/4\); if \(b\ge1/2\), it is at most \(b^2+2(1-b)^2\le1\) by convexity on \([1/2,1]\). Retained roots \(e_1-e_j\) additionally give \(u_j\ge t-1\). If \(t\le0\), the three missing inequalities also hold (since \(u_j\le1\)), so \(q\) belongs to the full root polar \(Q=\{|q_i|+|q_j|\le1\}\) and \(\|q\|^2\le1\) by the analogous four-coordinate bound \(b^2+3(1-b)^2\le1\). In particular \(C\) and all the polytopes below are bounded (the retained equations also bound \(t\) above and below).

Actual pair separation is crucial. If \(z,z'\) yield \(q,q'\) and \(s=\|z\|^2,s'=\|z'\|^2\), then
\[
 q\cdot q'\le 2/s+2/s'-4/(ss')=1-(1-2/s)(1-2/s')\le1.
\]
Also \(\|q\|^2=8/d^2\) for physical center distance \(d\). Thus the two short centers give \(\|q\|^2,\|q'\|^2\ge2-\eta\) for \(\eta=.03182\) (with strict margin because \(8/2.0161^2>2-\eta\)). Candidate further centers within \(\sqrt6\) have squared inverted norm at least \(4/3\).

## 2. Infer two distinct near directions from the pair and radial bounds

For either short center, the preceding inequalities give \(t>1-a=.98395\), where \(a=.01605\), by \(t^2\ge1-\eta\), positivity of \(t\), and \((1-a)^2<1-\eta\). Each horizontal coordinate is at least \(-a\). For horizontal vectors \(u,v\) of the two centers, the negative terms of \(u\cdot v\) are therefore bounded below by \(-a(\|u_+\|_1+\|v_+\|_1)\). Initially the parenthesis is at most 3. Consequently \(t<1+s_0\) with \(s_0=.06525\) since \(t t'\le1+3a\) and \(t'>1-a\).

If \(t<1+s\) and \(2-\eta-(1+s)^2>\max(3/4,(1-m)^2+2m^2)\), then the same horizontal convexity argument forces \(b>1-m\). For such a largest coordinate, \(\|u\|_1\le1+m\). Applied to the two short centers, this improves \(t< (1+2a(1+m))/(1-a)\). Iterate these explicit rational safety bounds, each checked by the companion:
\[
  (s,m)=(.06525,.09757),(.05212,.07868),(.05151,.07784),(.05148,.0778).
\]
The largest horizontal coordinate is necessarily positive and exceeds \(.9222\), since all negative coordinates have absolute value at most .01605. The two sites cannot have the same leading horizontal coordinate: if they did their mutual dot would exceed
\[
 .98395^2+.9222^2-2(.0778)^2>1.
\]
So they occupy two distinct missing-root labels; this fact was not a premise.

If \(b\) is the largest horizontal coordinate and \(t=1+s'\), \(b=1-m'\), then \(\|q\|^2\le t^2+b^2+2(m')^2\) gives
\[
 m'-s'\le (\eta+(s')^2+3(m')^2)/2< .026315.
\]
In the label \(j=2\), this puts \(q\) in the explicit 4D polytope
\[
 W=C\cap\{.98395\le q_1\le1.05148,\ q_2\ge.9222,\ q_1+q_2\ge1.973685\}.
\]
The cases \(j=3,4\) just permute horizontal coordinates.

## 3. Two exact polytope comparisons close all residual pairs in the relevant radius

First let \(X=C\cap\{x_1+x_2\ge1.087\}\). For every \(w\in W\) and \(x\in X\),
\[
 w\cdot x\ \ge\ 1.0016709625>1.
\]
The minimum bilinear product over two compact polytopes occurs at a pair of extreme points: optimize linearly over each in turn from a minimizer, or express each as a convex combination. The checker constructs all vertices by selecting every set of four linearly independent active planes, exact Cramer's rule, and all half-space tests. There are 14 vertices for \(W\) and 10 for \(X\). Thus every other center is constrained by \(r_2\cdot x<1.087\) when the first short center has label 2. For the second short center assume label 3 by permutation and repeat. The remaining candidates lie in
\[
 K=C\cap\{x_1+x_2\le1.087,\ x_1+x_3\le1.087\}.
\]
This is an anisotropic relaxation (only the two effectively reinstalled planes are relaxed).

Write \(T=x_1+x_4=r_4\cdot x\) and \(x_\perp=x-(T/2)r_4\). Direct exact checking gives:
- \(K\) has 35 vertices. At each one \(T\le2\) and \(\|x_\perp\|\le .708(2-T)+.087\), by comparing their squares with nonnegative right side. The latter holds on all \(K\) by convexity of the norm and affinity of the right side. There can be equality in the transverse bound; no strict assertion is made here.
- \(K\cap\{T\le1.5335\}\) has 41 vertices. Its maximum squared norm is exactly \(1.33277675<4/3\), by convexity of squared norm and the exhaustive vertex list.

It follows that every candidate within \(\sqrt6\) has \(T>1.5335\). Two such candidates \(x,x'\) would satisfy
\[
 x\cdot x'\ge TT'/2-\|x_\perp\|\|x'_\perp\|
 > \frac{1.5335^2}{2}-(.708(2-1.5335)+.087)^2
 =1.001686857476>1.
\]
That contradicts actual pair separation from step 1. This is a geometric exclusion using the two explicit reconstructed directions and their nearest-neighbor interaction, not a count premise. No volume statement for \(M=24\) is needed or implied.

### Open perturbations of the marked contacts

Let an actual scaled anchor be \(r+e\), \(\|e\|\le\epsilon=1/20000\). Its norm is at least \(\sqrt2\) by packing. From separation,
\[
 q\cdot(r+e)\le1+\frac{\|r+e\|^2-2}{\|z\|^2},\qquad
 q\cdot r\le1+2\sqrt2\,\epsilon+\epsilon^2/2 <1+3\epsilon .
\]
Here \(\|q\|\le\sqrt2\) and \(\|z\|^2\ge2\). The normalized inverse points \(\bar q=q/(1+3\epsilon)\) are all in \(C\), and their pairwise dots are still \(\le1\) (even if the original dot was negative). At physical distance at most \(2.0157\), \(8/[2.0157^2(1+3\epsilon)^2]>2-\eta\), so the same two-direction reconstruction works. At \(\sqrt6\), the inverted squared norm after scaling is at least \(4/[3(1+3\epsilon)^2]=1.3329334233153\ldots>1.33277675\), which is all step 3 needed. No existence of an exact contact among the 21 marked sites is assumed here.

## 4. Literal M=25 countercontrol and its clipped volume

In scaled coordinates, put \(s=17/6\), \(a=\sqrt{85}/8\). Beyond \(0\) and the 21 nominal roots, add four sites with common first coordinate \(a\), and horizontal vectors
\[
 (s/4,s/4,s/4),\qquad
 (5s/12,-s/12,-s/12)\quad\text{and its three distinct permutations in total}.
\]
Each squared radius is \(a^2+3s^2/16=s<3\). The largest sum of any two absolute horizontal coordinates is \(s/2\); similarly the retained vertical-root dot products are at most \(s/2\), using \(a\le5s/12\) and \(\min u_j=-s/12\). Hence separation from an anchored root is \(\ge\sqrt2\), since \(\|z-r\|^2=s+2-2z\cdot r\ge2\). Every mutual squared separation between the symmetric site and one permutation is \(s^2/4=289/144>2\); between two distinct permutations it is \(s^2/2>2\). This is an actual packing with 25 neighbors, not just a Gram or individual-hole candidate.

In physical coordinates take \(R=\sqrt{3/2}\). From cutting caps alone, this concrete model has
\[
 T> \frac{9 (3.14)^2}{8}-21(.145)-4(.0016)=8.04065.
\]
For completeness the four-dimensional cap volume at bisector \(d/2\), \(h=R-d/2\), is at most \((8\pi/15)(2R)^{3/2}h^{5/2}(1-5h/(14R))\): integrate its 3-ball sections and apply \((1-x)^{3/2}\le1-x\). For \(d=2\), use \(1.224<R<1.225,\ \sqrt{2R}<1.57,\ h<.225,\ \sqrt h<.475\), and \(h>.224\), to bound the cap by \(.145\) with \(\pi<22/7\). For the four added physical radii \(d=\sqrt{17/3}\), \(d/2>1.19,\ h<.035,\ \sqrt h<.188\), and the correcting factor can be dropped, giving \(<.0016\). The cap-union lower bound is valid without any overlap hypothesis. Additional unlisted centers at distance \(\ge\sqrt6\) cannot change this clipped volume; no claim is made for adding further near centers to the model.

## Reproducibility

Use the [adjacent exact BigInt checker](check.mjs): `node check.mjs`. Its uniform integer Cramer's-rule enumeration needs only ordinary Node; no solver, external inputs, or interval floating-point arithmetic are required. Decimal displays follow exact fraction comparisons. Hosted replay passed: \(W=14,\ X=10,\ K=35,\ K_{T\le1.5335}=41\); minimum cut product \(1.0016709625\), cutoff maximum squared norm \(1.33277675\), final pair lower bound \(1.001686857476\), four-far minimum squared spacing \(289/144\), four-far \(T>8.04065\).
