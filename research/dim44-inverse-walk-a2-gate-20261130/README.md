# 44D lattice: inverse-walk scalar candidates and an exact contact-plane sign obstruction

30 November 2026. Lattice-only. **No improvement in the density bound.** The conclusion below bounds the objective available to a specified proof mechanism, not any actual lattice's density.

## Exact benchmark and material result

The same-scope comparison is [Nina Zubrilina's lattice bound](https://arxiv.org/abs/2610.35830), pinned exact as
\[
 U=17667499405165533284253891472504490468268994546271/10^{55}.
\]
Source: archive table key 44 at AstroNinja389/sphere-packings commit 7b63ee2094b7489aea3da83349c547c8da4cb388, Git blob 7d8f2937fc91bb17e2adf77670f164302449eaa7. We keep primal minimum squared 1 and \(\widehat f(0)=D=(\pi/22)^{22}\). The density multiplier for the numerator in these units is \(V=(11/2)^{22}/22!\). The desired \(0.99U=1.7490824411113878\ldots 10^{-6}\) corresponds to numerator \(0.10129726123148293\ldots\).

1. Inverse dimension walk of genuine independent 46D native lattice, cyclic lattice, compact matrix lattice, and unrestricted sources gives four different exact Fourier-positive radial scalar rays. With any one of these rays at any effective Gaussian scale \(A\ge10\), any finite bank of the two existing 44D angular kernels certified independently for angular sign (with hard cutoff strictly below squared length 3), freely refit origin vectors/scales, and unchanged pointwise or old annular residual accounting, the objective numerator is **strictly greater than \(51/500=.102\)**. This is a density-objective floor of \(1.761216510934782\ldots 10^{-6}\) for this method, excluding a 1% gain and allowing at most .314% below \(U\) at the proved threshold. It does not rule out radial mixtures, \(A<10\), other kernels, alternative count rules, or coupled angular sign certification. This is new inverse-transport work, not the already published forward 42→44 proof.
2. The most plausible inverse candidate, native lattice46 at \(A=45/2\), **passes** the previous three-radius necessary test with .09691195123, materially below target. One-radius Schur accounting instead forces .10478379784 before any residual debt. The exact obstruction is not the old three-radius obstruction applied again without changes.
3. Below-native angular scale initially looked promising: for the two-feature kernel the contact diagonal charge dropped numerically from ~239 million to ~207 million when \(h(1)\) rose from 1 to 1.01. But an actual equilateral lattice contact plane rules out that contraction by a factor greater than \(10^4\): any individual valid angular kernel of either frozen type and compact squared support \(<3\) must have \(h(1)<1+5\cdot10^{-7}\), equivalently \(\gamma>1-3/(13\cdot10^6)\). The new single-radius and existing three-radius Schur witnesses were rechecked through this entire remaining contraction interval. A distinct partial extension also controls coupled signs with an exact 200-million singleton weight; see below.
4. Mere addition of the whole line of a guaranteed shortest reciprocal vector is not enough for the leading source throughout its allowed interval. At dimensionless Fourier exponent \(X=17\), a value permitted by the Hermite radius gate in its previously plausible scale range, even the whole reciprocal line gives only \(3.665\cdot10^{-10}D\), with certified upper \(10^{-8}D\), versus \(D/99\) for 1% at a fixed numerator. If the actual reciprocal shortest exponent is at most 6, the two vectors alone do give \(>D/99\); at most 4 they give \(>.07D\). These are conditional reciprocal credits only, not a second packing bound.

## Exact inverse walk and source units

If \(f_{46}(r)=P(A r^2)e^{-A r^2}\) and its scaled radial Fourier polynomial is \(Q\), define
\[
 f_{44}(r)=\int_{\mathbb R^2}f_{46}(\sqrt{r^2+|y|^2})\,dy
           =2\pi\int_r^\infty s f_{46}(s)\,ds
           =(\pi/A)e^{-A r^2}L(A r^2),\qquad L=\sum_{j=0}^{\deg P}P^{(j)}.
\]
Fubini gives \(\widehat f_{44}(\xi)=\widehat f_{46}(\xi,0)\), so the Fourier sign transports exactly. No pointwise primal or angular sign is asserted by this identity. An arbitrary positive rescale of the parent in physical space preserves its Fourier sign and lets \(A\) be a free positive Gaussian scale. Native lattice46 and cyclic46 packets use \(2x\) as their polynomial variable for Gaussian \(e^{-x}\), so multiply the \(j\)th coefficient of both \(P\) and \(Q\) by \(2^j\) before the dimension walk. The compact and unrestricted packets already use \(x\). Then normalized 44D primal scalar and its reciprocal spectrum are
\[
 F_A(t)=\frac{(A/22)^{22}}{Q(0)}L(At)e^{-At},\qquad
 \widehat F_A(\rho)/D=Q(X)e^{-X}/Q(0),\quad X=\pi^2\rho^2/A.
\]
The companion uses \(L_j=P_j+(j+1)L_{j+1}\), with exact outward rounding on the recurrence (500 decimal fixed-point places; fewer can give useless cancellation intervals for degree 121).

## A real A2 contact plane, not a Gram surrogate

Use either native 44D tableau, with harmonic PSD blocks \(C_j=c_j B_j\), \(B_0=C_0\), \(q=\sum c_j>0\), and \(W=q^{-1}\sum C_j\). It has angular features \(H_i(t)=h_\gamma(t)^{p_i}\) with \(h_\gamma(t)=\max((19-13\gamma t)/6,0)\), powers \((6,9,12)\) or \((12,24)\), and a possible hard support cutoff. The geometric off-diagonal test acts on pairs of distinct projective lattice lines in the same plane. At the true planar \(A_2\) lattice with squared minimum 1, the three unoriented contact lines have pairwise absolute cosine \(1/2\), and the next squared length is 3. This plane occurs within an actual 44D lattice \(A_2\oplus M\mathbb{Z}^{42}\) with \(M>2\). Thus with compact support \(<3\) and support containing \(t=1\), the sum of the off-diagonal angular corrections in that plane has the sign of the equal-contact polynomial
\[
 E(y)=\sum_j P_{2j}^{44}(1/2)\, v(y)^\top C_jv(y),\quad
 v(y)=(1,y,\ldots,y^{m-1}),\quad y=h_\gamma(1)^{p_2-p_1}.
\]
The common positive factors \(h_\gamma(1)^{2p_1}\), \(1/q\) and multiplicity of the pairs do not affect this sign; \(\alpha=0\) or a cutoff omitting \(t=1\) is trivial. The normalized Gegenbauer recurrence uses \(P_0=1,P_1=s,(j+42)P_{j+1}=(2j+42)sP_j-j P_{j-1}\).

Exact interval arithmetic checks \(E(1)<0\) and every coefficient in \(E(1+z)\) after the constant is strictly positive. At \(h_\gamma(1)=2000001/2000000\), \(E\) is already \(>10^{-6}\) for both tableaux. Rounded values for the two-feature case: \(E=-.00002288968769+4.38875047651 z+4.36787700858 z^2\), with evaluation at the threshold \(3.4430448284\cdot10^{-6}\). For the three-feature case \(E(1)=-.00009923469837\), and evaluation at the threshold \(3.5313866630\cdot10^{-5}\). Monotonicity thereafter proves the stated necessary angular-scale restriction. This does not assume a generic restriction on other harmonic matrices.

There is also a genuine necessary cost for aggregate rather than individual angular sign at the contact plane. Denote \(h=h_\gamma(1)\), \(R_N=2\sum_j v^\top C_jv-Nv^\top B_0v\), and let \(N=200000000\). The companion verifies on **all** \(y\ge0\), for both tableaux,
\[
 \frac{N}{q} R_N(y)+489000 E(y)>0 .
\]
For \(y\in[0,2]\) use rational Bernstein subdivision; for \(y\ge2\) all coefficients shifted to 2 are positive. The residual after completing the origin square for a singleton weight \(N\) is \(N h^{2p_1}R_N(y)/q^2\). Multiply the displayed inequality by \(\alpha h^{2p_1}/q\), sum over the angular bank, and use the total nonpositive \(A_2\) sign \(\sum \alpha h^{2p_1}E(y)/q\le0\). Thus the singleton witness with \(N=200\) million remains valid even if different scale copies' contact-plane signs cancel. This does **not** supply the 239 million sufficient for the stronger single-source exclusion. At \(A=22.5\), its singleton numerator plus the single annular term at \(t=1.68\) is in (.10084,.10085), below target; that test would need a singleton weight between 202,000,000 and 203,000,000 (about 202,079,900.36) to reach target; this one combined condition cannot be used to claim an exclusion of arbitrary aggregate angular refits.

## Charged witnesses and exact continuum check

In the standard angular proof, at one scale/one block with origin \(z\), Schur \(s\ge z^\top B_0^{-1}z/\alpha\), and radial correction \(G(t)=2(\alpha H(t)^\top W H(t)+z^\top H(t))/q\). For a positive literal radius weight vector \(N_i\), let \(M=\sum_i N_i H(t_i)/q,\ C=2\sum_i N_i H(t_i)^\top W H(t_i)/q\). Then
\[
 s+\sum_iN_iG(t_i)\ge (z+\alpha B_0 M)^\top B_0^{-1}(z+\alpha B_0 M)/\alpha+\alpha(C-M^\top B_0 M).
\]
At \(\alpha=0\) a finite PSD price forces \(z=0\). At \(t=1\) and \(N=239000000\), the sign \(C-M^\top B_0M\ge0\) is verified by \(R_N(y)>0\) throughout \(0\le y\le(2000001/2000000)^{p_2-p_1}\). A single exact Bernstein basis and subdivision verifies this, with 7 boxes for K3 and 1 for K2. For the previously published three-radius weights at \(t=(1,63/50,133/100)\), \(N_i=(237500000,2480000000,66500000000)\), we verify all six polynomial signs again over the expanded angular dilation intervals starting at \(12999997/13000000\) up to each supported-prefix cutoff. The positive control box counts stay [7,1,1] for K3 and [1,1,1] for K2. Claims for the aggregate 200-million test above use an independent sum argument and do not import these 239-million or three-radius signs.

At \(t_4=19/13\), a copy with \(\gamma\ge1\) has zero spatial correction. **For \(\gamma<1\) in the residual tiny window, use a hard cutoff at \(19/13\) or place the unused residual weight just above the shifted support.** In the final verified statement here every allowed kernel has soft or hard support \(\le T_{\rm tail}\), and the checker uses \(T_{\rm tail}\) as the literal tail radius, not its left limit if a cutoff is posed. The maximum soft support over the whole small contraction is
\[
 T_{\rm tail}=\frac{19000000}{12999997}.
\]
At this radius the radial correction is zero including the boundary. The four safe lower numerators are
\[
 F(0),\quad F(0)+2^{45}F(T_{\rm tail})_+,\quad
 F(0)+N F(1)+(2^{45}-N)F(T_{\rm tail})_+,\quad
 F(0)+\sum_{i=1}^3N_iF(t_i)+(2^{45}-\sum N_i)F(T_{\rm tail})_+.
\]
These follow from the origin squares and unchanged annular envelope \(\beta\). Every chosen radius is \(<2\), and the total chosen auxiliary multiplicity is at most \(2^{45}\). Per existing primal residual rule, each nonnegative envelope height for an annulus below 2 is paid at multiplicity at least \(2^{45}\). Thus use whichever tail weight is positive, and charge it from the unused part of the same budget; no double-count of residuals. In a pointwise proof take \(\beta=0\), which only strengthens the obstruction. These weights are certificates of a lower bound on the proof objective, not claims of realizable lattice populations.

The checker takes the maximum of these four lower bounds on dyadically bisected closed intervals covering \(10\le A\le26\). It translates each polynomial to a common integer \(At\) anchor and uses directed rational Taylor bounds on \(e^{At}\) with a geometric ratio remainder, then inversion. Beyond \(A=26\), the exact lower bound \(F(0)\) alone grows as \(A^{22}\) and already exceeds .102. There is no sampling assumption. Scope: each scalar used separately, no reciprocal credit in the numerator test, both angular kernels independently sign-admissible, and the same residual accounting. The full result is not an exclusion of new data or a proposed upper density certificate.

## Reciprocal calculation and radius units

As the Fourier spectrum is nonnegative, if \(X\le6\) the two shortest reciprocal vectors provide more than \(D/99\) exactly: dyadic rational interval enclosure proves \(2 Q(X)e^{-X}/Q(0)>1/99\) on \([0,6]\), and \(>.07\) on \([0,4]\) (8 processed intervals). At the opposite control \(X=17\) the exact \(m=1,\ldots,4\) multiples give \(3.664929529636\ldots \cdot10^{-10}D\). From \(m=5\) onward each absolute monomial contribution drops by ratio at most \(\exp(2\deg(Q)/m-17(2m+1))<1/2\). The exact absolute monomial sum at \(m=5\) is \(<3\cdot10^{-54}D\), so the whole line is \(<10^{-8}D\). The usual Hermite argument bounds \(X\le 16(22!U)^{1/11}/A\), using both the dimension-44 Hermite upper bound and minimum covolume from \(U\); for \(A\le22.9\) this cap is strictly larger than 17, as checked by taking the eleventh power over rationals. This is a countercontrol to relying only on this radius upper bound and the scalar's shortest line, not a claim there is an extremal lattice realizing \(X=17\) or a failure of higher-rank reciprocal mass.

## Provenance / replay

Canonical alexlegeartis/SpherePackings main at c8d234c037f9462195a35ac7aac2126b41101a57. The checker names and SHA-pins all six literal inputs. The inverse scalar IDs are:
- S46: verifications/lattice/dim46/certificate.json.gz, blob 1c886a67c4eba8ea68cb3028c2d9e7abe3d2e977; complete independent Fourier Bernstein check in portable_replay.log, blob 19c85f14b536cc81409dc52f854fd3e91c1a45a5.
- C46: verifications/lattice/dim46_cyclic/certificate.json.gz, blob 316082aa1b6e3b9ea337ef3b562a6cd2be431664, both radial replays and global Fourier signs documented in its README.
- Z46: verifications/lattice/compact_matrix46_new_20261117/proof/input/root_repair46/repaired.json, blob d7349c093615baa44078ff5f5ab332a70b708ff2; degree 71, exact Fourier involution and nonnegative factors (read the actual full 2,231,453-byte blob via blob ID, not just the contents placeholder).
- G46: verifications/dim46/certificate.json, blob 0dd155b2018622c22376d750d4993a7a0b247e2a; full_replay_result.json blob 03f7d94d30250fdd05fd4fd540c1548910c89c55 includes exact radial Fourier identity and global signs.

From the checkout root run `node research/dim44-inverse-walk-a2-gate-20261130/verify.mjs .`; it hashes all files before reading them. Intended follow-up (not performed): explore a different weighted plane constraint or angular matrix refit that improves the combined 200-million price, or a certified higher-rank reciprocal spectrum. A new millesimal rescale of the same frozen banks does not help.

Exact replay receipt: {"target":0.10129726123148293,"oldChecks":[[7,1,1],[1,1,1]],"actualA2":[[-0.00009923469836804077,0.00003531386662949922,15],[-0.000022889687689570545,0.0000034430448284461546,13]],"extendedSingletonChecks":[7,1],"singleSourceFloor":"51/500","sampleS46At22_5":[0.09691195123349394,0.10478379784490977],"reciprocalLineX17":[3.6649295296360264e-10,3.6649295296360264e-10,2.902433365672499e-54],"reciprocalShortLine":[8,0.07167273067934976,0.010912644483484592],"src":[["S46",200,[4,0,83,21],0.10204397912037765,1.2670068529478185],["C46",876,[0,0,35,411],0.10200119018003326,0.18313759511999764],["Z46",1076,[0,0,109,437],0.1020022735117712,1.2041521994126616],["G46",778,[6,0,123,268],0.10200134406545393,114.26928059952265]]}
