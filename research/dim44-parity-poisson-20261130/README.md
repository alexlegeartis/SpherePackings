# 44D lattice only: parity Poisson, exact moment bottleneck, and a jointly refit line test

30 November 2026. **No new density upper bound.** This is a distinct modulated index-two proof geometry, not another rank-2/3 determinant band or inherited angular-kernel refit. It quantifies two very different obstructions, plus a positive sign mechanism that would avoid the first of them but fails the numerical target on the one available frozen source.

## Exact comparator and shortest-vector units

The modern comparison is [AstroNinja389, bounds-25-48.json, key 44](https://github.com/AstroNinja389/sphere-packings/blob/7b63ee2094b7489aea3da83349c547c8da4cb388/proofs/bounds-25-48.json), Git blob `7d8f2937fc91bb17e2adf77670f164302449eaa7\):
\[
U=17667499405165533284253891472504490468268994546271/10^{55}
=1.7667499405165533284\ldots\,10^{-6},\qquad T=.99 U.
\]
The denominator really is \(10^{55}\); do not copy a shorter sequence of zeros from an earlier informal note. Internal displayed \(1.7667499405165497949257\,10^{-6}\) is a practical tie. Do not compare against the older Zubrilina value \(1.86230595\,10^{-6}\). This is **lattice only**, no claim for general 44D packings.

Normalize primal minimum length to 1 and use \(t=\tau |x|^2,\ w=4\pi^2|\xi|^2/\tau,\ a=w(y)\) for primitive shortest reciprocal \(y\). Existing [dual-mass audit](https://github.com/alexlegeartis/SpherePackings/tree/main/verifications/lattice/dual_mass_angular_energy_38_48_20261122) verified the section lower endpoint \(307823/25000\) at threshold \(.999U\) and independently the same Hermite upper \(3576427/100000\). The claimed relaxed coverage band at \(.99U\) is therefore
\[
 a\in\left[\frac{307823}{25000}(110/111)^2,\ \frac{3576427}{100000}\right]
 =\left[\frac{37246583}{3080250},\ \frac{3576427}{100000}\right].
\]
The first ratio follows because the section length inequality is linear in target density before squaring; the upper uses only the incumbent density. This is a required-verification band, not a claim that all its radii occur in actual challenged lattices. The archive’s exact modern 44D radial polynomial and angular packet are in the pinned offline ZIP, not in a flat hosted-readable file; none of the tests below assumes those unspecified coefficients. The verifier certifies \(4(U 2^{44}22!)^{1/11}/\tau\le3576427/100000\). The exact rational comparison at \(\tau=43\) gives \(\tau>43\), which is enough for the quantitative slope test. The separately accessible reference has \(\tau=40\) and the same exact Hermite formula gives \(a<40\).

## Parity and genuine advantage of using whole lines

Write \(f_0=f+h,\ f_1=f-h\) for even/odd integer \(\langle x,y\rangle\). Applying Poisson with its parity character,
\[
 \sum_{x\in L} f_{\langle x,y\rangle\bmod2}(x)
 =(\det L)^{-1}\left(\sum_{z\in L^*}\widehat f(z)+\sum_{z\in y/2+L^*}\widehat h(z)\right).
\]
The factor convention here is \(f,h=(f_0\pm f_1)/2\). The mandatory shifted pair has squared radius \(a/4\). For any other shifted \(z\), both \(z\pm y/2\) are nonzero reciprocal points, so the parallelogram identity gives \(w(z)\ge3a/4\).

One can instead sum over complete lines parallel to \(y\); any independent line has scaled squared projection length \(b\ge3a/4\), since its ordinary representative can be chosen with axial phase in \([-1/2,1/2]\). The parity character translates this phase by \(1/2\). Line sums let signed shifted values survive even on the entire permitted tail, provided they are paid within their corresponding actual lines. None of this changes the zero prime or the origin factor of the old compact PSD debit. For a fixed mean \(\widehat f\), adding \(h\) costs \(h(0)\) in the origin numerator when using the same spatial and angular debit.

## Exact zero-origin obstruction and first feasible spectral degree

For a single-width radial Gaussian-polynomial correction
\[
h=P(\beta t)e^{-\beta t/2},\qquad
\widehat h/(2\pi/\tau)^{22}=\beta^{-22}Q(w/\beta)e^{-w/(2\beta)},
\]
a fixed mean Gaussian-polynomial with spatial sign \(|h|\le -f\) beyond the compact support forces \(\beta\ge1\), by the exponential tails (unless \(h=0\)). This deduction is **not** imposed on an arbitrary joint change of the two means. Inversion at the origin gives the exact pure radial identity \(h(0)=\mathbf E Q(S)\), \(S\sim\chi^2_{44}\); its polynomial moments are \(\mathbf E S^k=2^k(22)_k\). Put \(A=a/(4\beta),B=3A\).

If \(Q\ge0\) on \([B,\infty)\), factorization over real and conjugate pairs writes \(Q=\sum r_i^2+(s-B)\sum p_i^2\) with \(\deg r_i\le k_0=\lfloor d/2\rfloor\), \(\deg p_i\le k_1=\lfloor(d-1)/2\rfloor\), \(d=\deg Q\). Indeed roots above \(B\) have even multiplicity, linear factors with roots at or below \(B\) and conjugate quadratics each have this representation, and the representation is closed under products. Degree bounds are forced by noncancellation of the positive leading terms on the ray. Multiplication by \(s\) in the first \(m=k_1+1\) orthonormal Laguerre polynomials for \(\chi_\nu^2\) has Jacobi matrix \(J_{\nu,m}\) with diagonal \(\nu+4j\), squared neighboring entry \(2j(\nu-2+2j)\), \(j=1,\ldots,m-1\). If \(J_{\nu,m}-BI\) is positive definite, then every nonzero admissible \(Q\) has strictly positive expectation: squares and weighted squares are separately positive. Exact leading minors
\[
D_0=1,\ D_{-1}=0,\quad D_{j+1}=(\nu+4j-B)D_j-2j(\nu-2+2j)D_{j-1}
\]
prove the following grid-free gates:
- Whole modern band, for all \(\beta\ge1\): every nonzero ray-admissible correction of degree \(\le8\) costs strictly positive \(h(0)\).
- Low slice \(a\le49/4\), hence \(B\le147/16\): this degree cutoff rises to \(\le56\).
- The accessible \(\tau=40\) whole envelope \(a<40\) gives degree \(\le6\) by the same test.

Nor do separately signed nonaxial lines eliminate the moment gate. If the shifted line sum alone is required nonnegative for all phases and \(b\ge3a/4\), integrate it over phase. Up to a positive factor the result is \(R(b/\beta)e^{-b/(2\beta)}\) with \(R(u)=\mathbf E Q(u+Z^2)\), \(Z\) standard normal. This triangular map preserves degree and \(\mathbf E_{\chi^2_{43}}R=\mathbf E_{\chi^2_{44}}Q=h(0)\). Exact \(J_{43,m}\) gives \(\le8\) on the whole modern band, \(\le52\) on \(a\le49/4\), and \(\le54\) on \(a\le304/25\). These are conditions on a verifier using **all phases**, not an impossibility theorem for an actual lattice or combined ordinary-and-shifted line budgets.

For an exact fixed-width point \(a\), the additional mandatory sign \(Q(A)>0\) strengthens the spectral cutoff. With monic \(\chi^2_{44}\) orthogonal polynomials \(\pi_j\), norms \(N_j=4^j j!(22)_j\), let \(K_k(A)=\sum_{j\le k}\pi_j(A)^2/N_j\). A zero-origin \(Q\) of degree at most \(d\) with \(Q(A)>0\) and the ray sign exists **iff** there is a polynomial \(p\) of degree at most \(k_1\) with
\[
 \mathbf E[(S-B)p(S)^2]+\frac{B-A}{K_{k_0}(A)}p(A)^2<0.
\]
Necessity follows by bounding each \(r_i(A)^2\le K_{k_0}(A)\mathbf E r_i(S)^2\) and using the zero expectation; at least one of the \(p_i\) gives the strict negative quadratic form. Conversely use a negative \(p\), and add a positive multiple of the square of the reproducing polynomial \(R_0(s)=\sum_{j\le k_0}\pi_j(A)\pi_j(s)/N_j\) to \((s-B)p(s)^2\). Its expectation is adjusted exactly to zero, and the inequality assures a strict positive at \(A\). The exact rank-one-tridiagonal determinant test in the replay gives:
- at \(a=121/10,\ \beta=1\), every degree through 65 is impossible even spectrally; **degree 66 first allows the sign and zero origin**, with leading \(30\times30\) minor negative;
- at \(a=35,\ \beta=1\), degrees through 11 fail and degree 12 first passes.
A literal rational spectral seed results by taking the final coordinate of a negative leading-principal block to be 1 and the others its negative Schur solution (previous leading block positive definite), then the reproducing-polynomial recipe. This is **not** a spatial sign certificate or a meaningful achieved payment. It identifies a real high-degree refit requirement before spending nonlinear solver effort.

## Positive origin still cannot be paid by degree at most 5 on the high band

Allow any fixed-mean ray-admissible \(\beta\ge1,d\le5\), with \(32\le a\le3576427/100000\). Let \(h_0=h(0)>0\). Exact \(J_{44,3}-31I\succ0\), \(B<27\) give \(\mathbf E[(S-B)p^2]\ge4\,\mathbf E p^2\). The Christoffel bound at the mandatory first pair gives \(Q(A)\le K_2(A) h_0\); at any \(s\ge B\), \(Q(s)\le(1+s/4)K_2(s)h_0\). For the first pair, the function \(\beta^{-22}e^{-a/(8\beta)}K_2(a/(4\beta))\) decreases with \(\beta\ge1\). Indeed \(s\le9\) and \(0\le-sK'_2(s)/K_2(s)<2\) by differentiating the nonnegative summands
\[
K_2(s)=1+(22-s/2)^2/22+(253-23s/2+s^2/8)^2/253 .
\]
Each is decreasing on \([0,9]\) and the two log derivative bounds are \(9/(22-9/2)<2\) and \(18(23/2)/(253-23(9/2))<2\). The first ordered pair payment is thus at most \(2e^{-4}K_2(8)h_0<(24/5)h_0\).

The entire rest of the odd axial line costs \(<h_0/1000\). To verify, majorize \((1+s/4)K_2(s)\) by the positive-coefficient polynomial \(H_+(s)\) obtained by making both internal minus signs plus. For \(w\ge72\) and \(0\le j\le5\), \(\beta^{-22}(w/\beta)^j e^{-w/(2\beta)}\le (54/w)^{22}54^j e^{-22}\), by maximizing \(s^{22+j}e^{-s/2}\). Put \(w=k^2 a/4\ge8k^2\) for odd \(k\ge3\). Since \(\sum_{k\ge3}(3/k)^{44}<2\) and \(e^{-22}<10^{-9}\), the bound is \(4H_+(54)(3/4)^{22}10^{-9}h_0<h_0/1000\).

Hence the total newly certified shifted axial mass \(S<4.801h_0\) (usual bracket normalization). If the incumbent mean numerator/denominator are \(N,D\), then \(D/N\ge(\tau/8)^{22}/(22!U)>5.89\), using the exact scale bound above. At the same angular budget, the target demands
\[
 .99S\ge .01D+(D/N)h_0,
\]
which is impossible. This even rules out a strict improvement by this low-degree fixed-mean axial-only debit. It leaves high-degree atoms, independent shifted rows with quantitative mass, changed angular losses, multi-width mixtures, and joint mean refits untouched.

## Actual joint test: negative shifted atom, positive total axis, but too little usable mass

Now work strictly with the accessible, unconditioned true 48D scalar restricted to rank 44, not the offline modern rank-44 scalar. Source `verifications/lattice/joint_fourier_plane_20261122/certificates.json` Git blob `44879553832570a7361404829978e92574b838ff`, key 48, \(\tau=40,\ \mathrm{gap}=\mathrm{target}=0\), in the user's canonical repository. Its nonnegative Fourier profile in units \((2\pi/40)^{22}\) is \(F(w)=q(w)e^{-w/2}\) with
\[
q(w)=\sum_k\frac{(-1)^k d_k}{\binom{k+23}{23}}[z^k] (1-z)^{-22}(1+z)^{-2}\exp[-wz/(1-z)].
\]
The spatial refit uses \(g(t)=(t-40)(t-55)^2e^{-t/2}\) and changes even/odd spatial means to \(f_0=f\) and \(f_1=f-2\eta g\), \(\eta>0\). Every lattice point in the odd class has \(t\ge40\), so \(g\ge0\) there. All old primal angular/cyclic and spatial sign conditions thus remain valid and **the origin numerator is unchanged**. In rank 44, \(g\) has Fourier marginal
\[
 H(w)=-(w^3+6w^2+249w+748)e^{-w/2}.
\]
This follows from \(t^j e^{-t/2}\) transforming to \((-1)^j\pi_j(w)e^{-w/2}\), with the same normalized moments as above. Ordinary Fourier \(F-\eta H\ge0\) everywhere, but shifted \(\eta H<0\) everywhere. For the combined proof, consider each full line:
\[
 \Theta_F(b,\theta)+\eta(\Theta_H(b,\theta+1/2)-\Theta_H(b,\theta)),
 \qquad \Theta_H(b,\theta)=\sum_{k\in\mathbb Z}H(b+a(k+\theta)^2),
\]
and analogously for \(F\). This joint refit actually pays positively on the compulsory axis \(b=0,\theta=0\) for \(a=35\); the signed difference lies in \((600,749)\). Thus it **genuinely escapes the pointwise shifted sign obstruction**, rather than simply relabeling the old clipped sector. The entire \(F\) axial line beyond its zero contributes strictly less than \(10^{-8}\) at this \(a\).

However, at that same \(a\), the ordinary phase \(1/2\) and projection \(b=145/4\) are feasible in the unconditioned line geometry: the two nearest ordinary vectors have squared length 45, and the transverse squared length is itself larger than 35. The Gram data admit a true rank-two lattice with \(y\) shortest; no claim a near-target 44D lattice necessarily realizes it. It is a necessary line for a verifier over these admissible projected data. On this line:
\[
 \Theta_F(145/4,1/2)<3\cdot10^{-12},\qquad
 \Theta_H(145/4,0)-\Theta_H(145/4,1/2)<-1/1250.
\]
These are complete infinite-sum bounds, not samples used as signs. For \(F\), check exactly \(q(45)<.0062,\ q(115)<200,\ q(255)<3\cdot10^{23}\). The polynomial nonnegative-coefficient majorant at \(w=465\) from replacing each \(L_j^{21}(w)\) by \(L_j^{21}(-w)\) and taking absolute input coefficients is \(<5\cdot10^{75}\). For \(w\ge465\), use the degree-83 envelope \((w/465)^{83}\le e^{83(w-465)/465}\); successive \(w\)'s are separated by at least 280, so its Gaussian tail is geometric with ratio \(<e^{-84}\). Exact Taylor lower sums give all needed exponential reciprocals, including \(e^{-465/2}<10^{-100}\). For \(H\), the first shifted term at \(b\) is \(<-0.00085\) from \(R(b)>65000,\ e^{b/2}<75000000\), where \(R=-H e^{w/2}\); everything else in the shifted sum is negative. The ordinary magnitude is \(<0.00005\) by the two \(w=45\) terms and the degree-3 geometric envelope. The same trivial envelopes on the axis prove its stated \((600,749)\) bounds. The verifier stores the explicit rational comparisons.

Therefore \(\eta<3/800000000\), so the complete additional axis payment is \(<2247/800000000\), plus \(<10^{-8}\) from the unchanged nonzero ordinary axis. This is well below even the \(q(0)/99>.013\) relative-improvement gate for the transported input itself, never mind matching the modern 44D bound. This kills this **specific genuine jointly refit atom and uniform geometric line verifier** at \(a=35\). It does not rule out other joint refits, stronger line geometry or a global tradeoff between independent lines instead of their individual sign, or any refit of the offline modern source. The standard per-line \(\chi^2_{43}\) zero-origin cutoff is not applied to this jointly compensated case.

## Replay and next material lever

Companion `verify.mjs` checks the exact comparator and band, Jacobi and rank-one moment sign ledger, high-band origin cost, and complete-sum source enclosures. Run `node research/dim44-parity-poisson-20261130/verify.mjs verifications/lattice/joint_fourier_plane_20261122/certificates.json` from the repository root. Git blob identity is asserted. The complete exact replay was independently checked. Use the modern coefficient archive before any asserted near-record gain, and do not spend a broad search on relabeling fixed source signs. The promising remaining lever is an actual joint mean/shift basis or projected line dual lower estimate broad enough to certify the first stringent low band. No density rows are changed.


## Sharpening: the entire same-width one-sided cubic family fails two admissible lines

The individual atom test above is superseded at that degree by a two-line PSD certificate on the whole family. Keep the same transported source, \(\tau=40,\ a=35\), and consider any real cubic or lower \(P(t)\) nonnegative for \(t\ge40\), absorbing any positive amplitude into \(P\). Set \(g(t)=P(t)e^{-t/2}\), \(f_0=f,\ f_1=f-2g\). This covers arbitrary coefficient refits of the odd spatial mean in this family, in the same Gaussian scale. No restriction is made on individual signs of the new shifted Fourier points. Write \(H=\widehat g/(2\pi/40)^{22}\), and
\[
 D_b(P)=e^{b/2}\big(\Theta_H(b,0)-\Theta_H(b,1/2)\big),\quad \mathcal A(P)=-D_0(P).
\]
Thus \(\mathcal A\) is the entire newly credited signed axial contribution. The following exact linear-functional comparison holds throughout the family:
\[
 \mathcal A(P)\le \big(D_{55}(P)-D_{56}(P)\big)/10.
\]
To verify, factor \(P=\sum L_i(t)^2+(t-40)\sum M_i(t)^2\) with affine \(L_i,M_i\), using the same half-line factorization as before. For the functional \(\mathcal J=D_0+(D_{55}-D_{56})/10\), use basis \((1,u)\), \(u=(t-50)/10\). The evaluations on \((1,u,u^2)\) give the first symmetric Gram block; the evaluations on \((t-40)(1,u,u^2)\) give the second. Rigorous entry bounds on \((J_{11},|J_{12}|,J_{22})\) are
\[
(>9/10,\ <3/5,\ >1),
\qquad(>21/5,\ <51/10,\ >73/10).
\]
Both \(2\times2\) determinants are strictly positive by these rational bounds. For the enclosed sums use the ordinary axial offsets \(0,35,140\) and the shifted offsets \(35/4,315/4\), with multiplicity two off zero. The transformed polynomial for each basis term is obtained by the exact \((-1)^j\pi_j\) formula. Two discarded tails have axial offset at least \(875/4\). Their complete normalized error is less than \(10^{-22}\), using the coefficient envelope \(10^9(1+w)^3\), \(b\le56\), and \(e^{-875/8}<10^{-45}\), with geometric ratio \(<1/2\) from axial-offset increments of at least 180. All finitely retained exponential values use exact Taylor tails.

For the line of projection \(55\) and ordinary phase \(0\), combined sign forces \(D_{55}\le e^{55/2}\Theta_F(55,0)<1/800\). For projection \(56\) and ordinary phase \(1/2\), it forces \(-D_{56}\le e^{56/2}\Theta_F(56,1/2)<1/20000\). Both lines are geometrically admissible with shortest \(a=35\) (their transverse squared lengths already exceed \(a\)). These two source enclosures use exact rational values of \(q\) bounded at \(55,90,195,370\) and \(259/4,539/4,1099/4\), respectively; the previous generic \(w\ge465\) Fourier tail applies beyond those terms. Thus throughout the specified cubic family
\[
 \mathcal A(P)<\frac{1/800+1/20000}{10}=\frac{13}{100000}=0.00013.
\]
Even counting all existing nonzero ordinary axis values, this is still about \(100\) times too small for the transported source's own \(q(0)/99>0.013\) improvement gate. The exact separate rescue based on the one-sided parity refit, not just a reweighting of globally positive Fourier spectra, therefore has a quantitatively exhausted whole same-width cubic starting family. The test remains local to the accessible frozen mean, that shortest-length slice, the linewise certification rule, and uniform spatial lowering of the odd mean; joint high-degree changes of the mean and line interactions are not covered. The companion replay was extended through these complete-sum and PSD calculations and passed in hosted arithmetic.
