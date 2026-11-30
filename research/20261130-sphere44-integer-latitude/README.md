# One reciprocal axis gives a real conditional angular credit, but not 1% in 44D lattice packing

30 November 2026. Lattice-only, native-certificate scope. No new density bound.

## Numerical gate and result

The [live rank-44 row](https://github.com/alexlegeartis/SpherePackings/blob/main/LATTICE_UPPER_BOUNDS_9_48.json), Git blob 03d2dcb879a830417fdaa4373f7603ad0e71aa68, is essentially tied with [Zubrilina's exact external rank-44 bound](https://arxiv.org/abs/2610.35830), \(U=17667499405165533284253891472504490468268994546271/10^{55}\). Its pin is AstroNinja389/sphere-packings commit 7b63ee2094b7489aea3da83349c547c8da4cb388, key 44 of proofs/bounds-25-48.json, blob 7d8f2937fc91bb17e2adf77670f164302449eaa7. The live reciprocal audit paid just \(10^{-15}\) from each shortest vector (verifications/lattice/dual_mass_angular_energy_38_48_20261122/certificates.json blob 118abf27ecaf9570805e96261d0f6c594d40346a). The target is \(T=.99U=1.7490824411113878\ldots \cdot 10^{-6}\); at fixed numerator a reciprocal denominator supplement \(D/99\) would be necessary.

This pass tests a different mechanism: **lattice-integrality of all primal labels along one reciprocal axis raises the harmonic Schur energy**. The tested source is the fully audited, dimension-specific native 44D compact package with squared primal minimum 1, scalar Fourier origin coefficient 1, and density multiplier \(V=(11/2)^{22}/22!\). The goal numerator is \(T/V=.10129726123148292\ldots\). Needed Schur saving is \(>.00107\), in fact \(.0010768838486684682\ldots\) even if all its original nonnegative annular residual expense and Schur slack are waived.

- **Actual conditional gain:** for physical squared reciprocal minimum \(b\in[13,14]\), keeping the zonal harmonic PSD energy and using integer labels gives a Schur saving \(>1/62500=.000016\) with the frozen native signs and denominator. It does not beat the live comparator.
- **Decisive high-band gate:** at \(b=39\), permitted by the currently certified section/Hermite envelope, a literal formal latitude population with even integer label counts in three legal radial shells makes the entire degree-18 harmonic energy plus radial deviations cost \(<9\cdot10^{-10}\) above the old unconstrained Schur minimum. It respects the native mod-2 cap, the published total and zero-layer contact caps, and elementary cumulative projective caps on the three radii. Thus this one-axis relaxation on the frozen unlabelled kernel cannot certify a uniform 1% saving. It does not forbid a genuinely new label-specific kernel, a new scalar, correlated reciprocal axes, or using pair/plane signs jointly with the labels. The counter-witness is not an actual lattice.

The archive's [RESEARCH.md](https://github.com/alexlegeartis/SpherePackings/blob/main/verifications/lattice/dual_mass_angular_energy_38_48_20261122/RESEARCH.md) already proposed labelled primal layers. The new result quantifies the single-axis zonal mechanism and its precise limits; the idea of labels itself is not claimed as new. The modern compressed parent has different matrices and is not a premise. This is not the previous inverse-walk scalar or \(A_2\) angular rescale test.

## The fixed native energy and physical units

Native audit: verifications/lattice/compact_power6_adapted_20261117/dim44/THEOREM_REVIEW.md blob 6527697fbeba54df5ad4e50210b3fe358e767187. Its literal matrices are input/frozen.json blob 52f9fda085eae96d2d7d8bd5c5b7905693ed370a and scalar input/root_repair/repaired.json.gz blob 821a04375014082c84c6c166b5836fb7182612af. On squared support \(1\le t\le R=19/13\) let \(h=(19-13t)/6\), \(H=(h^6,h^9,h^{12})\), and set \(H=0\) outside. Put \(C_j=c_jB_j\), \(q=\sum_jc_j\), \(G_{2j}=G_{2j}^{(44)}\) normalized to 1 at 1, \(j=0,\ldots,9\). All scalar/annular signs and plane signs are the audited source's unchanged signs.

For a shortest primitive reciprocal \(y\), write \(b=\|y\|^2\) and use all signed nonzero supported primal vectors in
\[
 U_p=\frac1q\sum_v H(\|v\|^2),\qquad
 V_j=\frac1q\sum_v H(\|v\|^2)G_{2j}\!\left(\frac{\langle v,y\rangle}{\|v\|\|y\|}\right).
\]
The exact Schur center and price are \(U_*=-C_0^{-1}z\) and \(s=U_*^\top C_0U_*=.09676596564814\ldots\). The stored \(s\) includes \(10^{-12}\) extra slack. The normalized reproducing-kernel vector at \(y/\|y\|\) has norm 1; projection onto it and \(C_j\succeq0\) show that the full degree-\(2j\) energy is at least \(V_j^\top C_j V_j\). On azimuthally uniform latitude measures this is equality, because the degree-\(2j\) subspace fixed by rotations preserving one axis is the one-dimensional zonal space. The source's total scalar angular correction, with off-diagonal independent-plane sums removed using their nonpositive sign, therefore satisfies
\[
 \sum_{v\ne0}G(\|v\|^2)\ge-s+(U_p-U_*)^\top C_0(U_p-U_*)+\sum_{j=1}^9 V_j^\top C_j V_j .
\]
A uniform lower bound on the positive energy saves that amount from the primal Fourier numerator without changing its denominator or counting it twice.

For challenged lattices of density \(>T\), the perpendicular section has covolume \(\det(L)\|y\|\), so with the exact lattice-43 comparison \(U_{43}=25359881069348761410666975141/10000000000000000000000000000000000\) from the same registry,
\[
 b\ge[2T/(U_{43} V_{44}/V_{43})]^2>13,\qquad
 V_{44}/V_{43}=\pi {44\choose22}/4^{22}.
\]
Hermite on the dual and the incumbent \(U\) gives \(b\le16(22!\,U)^{1/11}/\pi^2\). The checker certifies 39 lies strictly between the stated lower and upper endpoints using only \(157/50<\pi<22/7\). All \(b\)'s here are physical squared reciprocal norms, not the earlier \(4\pi^2/\tau\)-scaled reciprocal argument. The statement about 39 is inclusion in the required verification envelope, not a claim that any extremal lattice realizes it.

## Conditional benefit from integral labels

For a vector of squared length \(t\) put \(x=\langle v,y\rangle^2/(bt)\). Integral \(k=\langle v,y\rangle\) gives \(k^2(k^2-1)\ge0\), hence \(t x^2-x/b\ge0\). From \(t-1=6(1-h)/13\) and \(3(1-h)h^{12}\le h^9-h^{12}\) on \([0,1]\),
\[
 h^{12} t\le (2h^9+11h^{12})/13,\quad
 (2h^9+11h^{12}) x^2/13-h^{12}x/b\ge0.
\]
Use \(x=(1+43G_2)/44\) and \(x^2=3/2024+(43/352)G_2+(1935/2208)G_4\). For \(g=(0,2/13,11/13)\), \(e=(0,0,1)\), this yields
\[
 L_0^\top U_p+L_1^\top V_1+L_2^\top V_2\ge0,\quad
 L_0=(3/2024)g-e/(44b),\quad
 L_1=(43/44)(g/8-e/b),\quad L_2=(1935/2208)g.
\]
On \(13\le b\le14\), exact endpoint checks show \(L_0^\top U_*<-.000086\) by monotonicity and \(\sum_{j=0}^2 L_j^\top C_j^{-1}L_j<.000452\) by convexity of this quadratic in \(1/b\). Weighted Cauchy then gives a lower bound \((.000086)^2/.000452>1/62500\) on the positive energy. The proof imposes no assumptions about label weights or shell populations of the actual lattice.

## A literal integer population in the relaxation at b=39

Take \(h_i=(1,99/100,3/10)\), with squared radii \(t_i=(1,653/650,86/65)\). To match \(U_*\) before rounding choose \(y_i=h_i^3\), \(d_0=U_{*,0}-U_{*,1}\), \(d_1=U_{*,1}-U_{*,2}\), \(A=(d_1-y_2 d_0)/(y_1-y_2)\), and \(w_1=A/(1-y_1),\ w_2=(d_0-A)/(1-y_2),\ w_0=U_{*,0}-w_1-w_2\). The three masses \(w_i/h_i^6\) are strictly positive and reproduce \(U_*\) exactly.

For each exact \(X=39t_i\), take the five Lagrange weights on the nodes \(k^2=0,1,4,9,16\) matching the first four moments of \(X Z^2\) for \(Z\) a coordinate of a uniform \(S^{43}\) vector. Its moments are \(X^m\prod_{r=0}^{m-1}(2r+1)/(44+2r)\); the weights here are all positive. Multiply by \(q w_i/h_i^6\) and round each count down to an even integer. The exact signed populations (both signs together at each positive absolute label \(k\)) are:
\[
\begin{array}{c|rrrrr}
 t&0&1&2&3&4\\
 1&88706944&104163032&19301194&818144&3630\\
 653/650&11907718&14017312&2618926&112984&516\\
 86/65&25507702398&34131244554&9761873344&999699686&25936980
\end{array}
\]
The first shell count \(212,992,944\) and its zero-layer count \(88,706,944\) are below the [published general spherical kissing ceilings](https://cohn.mit.edu/kissing-numbers/) 220,788,272 (44D) and 153,813,582 (43D), respectively. Total \(70,668,107,362<2^{45}-2\). Simple Delsarte signed projective caps \(2(1-c^2)/[\mu_j((2j+1)/(n+2j)-c^2)]\) also hold for each of the three cumulative whole shells (n=44) and zero-layer shells (n=43), \(c=1-1/(2t_i)\), \(\mu_j=\mathbb E Z^{2j}\) in ambient n; choices \(j=7,7,15\) suffice. We do not claim realizability, all pairwise distances, stronger per-label counts, or additional diagonal/off-diagonal relationships.

Use a formal transverse-rotation-invariant positive angular measure at each of the signed latitudes. Nonzonal harmonics vanish, and \(G_{2j}(k/\sqrt X)\) is rational; to evaluate, separate parity \(G_j(u)=u^{j\bmod2}g_j(u^2)\) and use the Gegenbauer recurrence. The exact quadratic total (radial deviation and all nine nonconstant degrees) is \(<9\cdot10^{-10}\), diagnostic \(8.590631649636427\cdot10^{-10}\), a factor more than one million below the needed native saving. Therefore the single-axis integer-moment relaxation is too weak uniformly even when solved exactly. A materially better route must change at least one of the tested proof ingredients rather than polishing these zonal inequalities alone.

## Replay

The [adjacent exact rational Node checker](check.mjs) SHA-pins both native inputs. Run `node research/20261130-sphere44-integer-latitude/check.mjs .` from a repository root with the pinned input blobs. Only exact fractions prove signs, normalized metric and target comparisons, and the counts. No numerical optimizer or local resource was needed.

Hosted exact replay receipt: {"b":39,"nativeSchur":0.0967659656481406,"normGoal":0.10129726123148292,"minimumNecessaryNumeratorRelease":0.0010768838486684682,"radii":["1/1","653/650","86/65"],"actualReferenceSchurPoint":[0.7579729413696857,0.6259104196547405,0.6203779266828879],"signedIntegerPopulations":[["88706944","104163032","19301194","818144","3630"],["11907718","14017312","2618926","112984","516"],["25507702398","34131244554","9761873344","999699686","25936980"]],"formalAngularCosts":[1.21804788e-16,1.1261789627e-15,3.8493380581e-15,4.4806972479999995e-15,1.5527328917999999e-15,2.9143706391395635e-10,3.1849780505e-14,5.674120132487198e-10,1.5069895745179999e-13,2.0408311060699997e-14],"formalTotalCost":8.590631649636427e-10,"simpleWholeShellCaps":[983531519.9999999,1337806291.802922,1480367194924.4114],"simpleZeroLayerCaps":[558882676.1538461,675337484.3176157,960730609133.2769],"lowB":[13,14],"lowBUniformRelease":"1/62500","exact":"pass"}
