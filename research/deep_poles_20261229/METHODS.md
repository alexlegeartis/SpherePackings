# How the new bounds were obtained and checked

Write $\Delta_n$ for the supremal upper density of arbitrary congruent ball packings in $\mathbb R^n$. All ceilings are on **occupied volume fraction**. The [index](results.json) also records center density ceilings for the new star certificates. These are separate quantities. None of the lower bounds or lattice-only results enter the argument.

## 1. Two ways to change the local inequality

The [16D calculation](#2-the-16d-certificate) uses a local inequality that distributes a long edge among triangles. The [other calculations](#3-pricing-the-weighted-stars) use weighted neighborhoods of a center, also called stars. In each case we first choose the local positive semidefinite forms. A radial Laguerre expansion then converts the local inequality into a density bound. Its Fourier transform has alternating Laguerre coefficients in the normalization of the respective proof.

The order of work matters. The dual at a radial solution tells us which distances are expensive. This suggests how to choose the next angular polynomial and how to scale it. Each proposal goes through exact sign tests. Finally, a separate dual calculation bounds the scope of refitting the **previous** data. This last calculation is only a comparison between methods.

## 2. The 16D certificate

The [local input](d16/claim.json) and [replacement](d16/origin.json) give

$$
\Delta_{16}\le
\frac{4629482676131528773389212503}{206426738542202637066031378500}
<0.0224267588047227 .
$$

Use the [preceding proof, Sections 1 and 2](../origin16_20261229/PROOF.md) with the following parameters. Both inputs use $T=321/200$, $e=1/25$, $\sigma=16$, $k=10$, $m=2$, $\ell=6$ and $f=3339/2000$. The projection still uses [J. Urban’s degree-21 spherical certificate][flat]. The parsed projection data are checked for exact equality.

| Parameter | Preceding project input | This input |
| --- | ---: | ---: |
| Width near a right angle $a$ | 0.016 | 0.025 |
| Slope in the weighted trace estimate $K$ | 23.3 | 21.8 |
| Largest angular degree $2p$ | 16 | 18 |
| Overlap coefficient $10^{15}\gamma$ | 364177384 | 508211427 |
| Initial Laguerre degree | 83 | 83 |
| Final Laguerre degree | 115 | 115 |
| Local ceiling | 0.02242725757575777 | 0.02242678534360524 |
| After replacing the radial and origin data | 0.0224272309574409 | 0.0224267588047227 |

At squared opposite distance $d$ put $D=d/2-1$. The share uses width

$$
E=a+(e-a)\min\{1,\max\{0,(|D|-0.026)/0.024\}\}.
$$

Widening the taper near $D=0$ changes the range of incident edges receiving credit. [Urban’s weighted trace lemma][trace] supplies the admissible second pair $(a,K)$. The [two upstream verifiers][universal] select the slope from the width. The [overlap inequality][diamond] still uses the cutoff $1+9/2000$ and $C=540$. Samples exactly at that cutoff were retained in the search. All nineteen harmonic blocks, the projection variables, the overlap coefficient and the initial Laguerre coefficients were reoptimized together.

The local tests cover short triangles and triangles with a long opposite edge. The new origin vector couples only to the zero-degree block. If $B$ is its neighbor block and $c$ the new vector, the integer entry $g$ is chosen just above $c^TB^{-1}c$. Exact elimination checks $0<g-c^TB^{-1}c\le1$ in the stored units. This leaves the three-distinct-point Gram entries unchanged. The new radial polynomial is constrained by the old one throughout $[T,4+2e]$, which covers every nonzero long-edge share. The diagonal is retested on all three pieces and both infinite rays are checked. Thus the [radial comparison][radial] applies.

For the signed Laguerre pair with coefficients $z_j$, the resulting quotient is

$$
\frac{256}{40320}\frac{\sum_j z_j+g/131070}{\sum_j(-1)^j z_j}.
$$

The [integer log](d16/integer.log) includes the complete upstream test of the local input and the separate checks of the replacement. The local ceiling printed by the upstream program precedes the final replacement.

### What can the preceding local data achieve?

Fix the previous **project** input at the [recorded digest](../origin16_20261229/check.py). Keep all neighbor blocks, projection and overlap data, the scale, the long-edge comparison polynomial and comparison interval fixed. Allow arbitrary origin entries satisfying the Gram constraint and arbitrary radial coefficients through degree 195. The [finite dual argument](../origin16_20261229/PROOF.md#3-a-limit-on-refitting-urbans-original-data) applies verbatim using [196 new nodes](d16/nodes.json) and target $0.02242722$. With 896-bit ball arithmetic, all weights are positive and the final normalized Schur residual exceeds $3\cdot10^{-7}$. Every allowed quotient exceeds **0.02242722**. Both the local and final ceilings above beat this threshold. The check against Urban’s original input through degree 155 remains part of the full replay.

## 3. Pricing the weighted stars

For $n\ne16$ the proof is the [variable-pole density theorem](../variable_poles_20261228/PROOF.md), using its notation and its [unaltered proof checker](../variable_poles_20261228/verify.py). We use the angular construction of [wide stars](../wide_stars_20261228/PROOF.md). The following optimization explains the choice of new inputs. Its floating-point prices have no role in the validity of the proof.

Normalize minimum separation to one. Write $v$ for squared distance, $T=1/(2-2c)$ for a cutoff, $q=v^{-k}$ inside the cutoff and $q=0$ outside. Here $c$ is a bound on the cosine between two directions from the center. For the new affine poles put $r=1-q$. The allowance per unit star cost at a distance inside the cutoff is

$$
h(v)=\frac{q}{M^2}\left(2M-N+rH-r^2L\right).
$$

At contact $M=N$ is optimal. A radial dual may also price distances away from contact, and some stars use a part of the base angular kernel. For fixed nonnegative pilot weights $y_i$ on active radial inequalities and price $\lambda\ge0$ on this shared budget, put

$$
\begin{aligned}
A&=\sum_i y_i q_i,\\
D&=\sum_i y_i q_i(N-r_i H+r_i^2L)
 +\lambda\kappa B^2\max(1,e^{\phi(T-1)}T^{-k})^2 .
\end{aligned}
$$

Here $\kappa$ is the charge coefficient and $B=P(1)$ is the short-shell angular normalization. Subtracting the budget charge from the priced allowance gives

$$
2A/M-D/M^2=A^2/D-D(1/M-A/D)^2.
$$

For $A,D>0$ the optimal mass is **$D/A$**. With the radial prices fixed, maximizing the payoff for a given cutoff and power amounts to minimizing $D$. A payoff above one is a reason to try the star in the full linear program. The active distances generally change when several new stars are combined.

For a fixed neighbor Gram matrix the pole vector has coordinates $q u+(1-q)w$. With the Gram norm of the earlier theorem, the quadratic term in $D$ is

$$
\sum_i y_i q_i\|q_i u+(1-q_i)w\|^2/\beta .
$$

Factor the positive two-by-two matrix $\sum_i y_i q_i (q_i,1-q_i)^T(q_i,1-q_i)$ as $R^TR$. For each row $(a,b)$ of $R$ impose $\|a u+b w\|^2\le t\beta$ with a second-order cone. The remaining objective terms and the sampled sign conditions are linear. A small positive penalty on the second pole regularizes rank-deficient prices. After the solve we recompute $N,H,L$ from the rational vectors, choose the mass using the original prices, mix the available stars, and refit the radial coefficients. This procedure also permits the optimizer to set the charge to zero.

[pricing.py](pricing.py) repeats the mass calculation for the dominant 34D, 35D and 36D stars. The [34D pilot](prices34.json) puts all its short-distance weight at contact. The [35D pilot](prices35.json) and [36D pilot](prices36.json) include nearby distances. These are snapshots of the prices used for discovery. The 35D result also uses a second pass after the first group of new stars entered the radial linear program. That changed the budget price from about 0.00681 to 0.03419 and made a zero-charge star particularly attractive.

### From angular candidates to certificates

The 19D calculation uses a new degree-19 matrix with a cutoff at cosine 0.624. The 34D and 35D inputs include new degree-18 neighbor Gram matrices at cosine 0.59. We searched several cutoffs. The 36D calculation also benefits from the wider cutoff at cosine 0.60. The search used the three-point rows and peak finder from [sp2][bv]. Starting from a sampled solution, we adjusted Gram factors to control the three-direction constraint, damping steps that raised its maximum. The pole and pair coefficients were then fitted anew. This separation is useful because a correction that preserves every old pair coefficient can discard a good neighbor matrix.

We converted the shifted Chebyshev forms by exact rational congruences before storing the entries as sums of dyadics. The independent C11 program checks definiteness and the full three-direction domain for each stored matrix. The auxiliary scalar count from that program does not enter the density bound. The Python verifier reconstructs the star polynomials and checks their endpoint, cyclic triangle and shared-budget inequalities. It checks the underlying two-shell profile, the Fourier ray, every allowance interval, and the final tail. Density and center-density ceilings are rounded outward and compared with Arb enclosures.

### Limits of earlier radial refits

The [earlier finite dual proof](../wide_stars_20261228/PROOF.md) applies with the following extension. We fix the corresponding angular data of the preceding project release, the list of star shapes, the profile, the scale and the Laguerre degree limit of 135. Allow the radial coefficients, moments, star costs and positive masses to vary.

We can keep a nonnegative price $\lambda$ on the shared budget even in the rigorous dual. The new [control calculation](../wide_stars_20261228/control.py) solves the Laguerre moment equations with Arb and verifies the signs of the weights and the leading-coefficient multiplier. Write $a,b$ for the sums of the linear and quadratic parts of the base allowance against these weights, so its contribution is $2aU-bV$. The check $a^2+\lambda<b$ implies
$$
2aU-bV\le C-\lambda V
$$
by $U^2\le CV$ and $V\ge0$. For each old star we check $A^2<D_0+\lambda\kappa B^2$ where $D_0$ denotes $D$ without its last term. Completing the square gives an upper bound $1+\lambda\kappa(B/M)^2$ per unit cost. The exact budget charge has an extra factor of at least one, so the sum of all surcharges is at most $\lambda V$. The terms cancel. This proves the dual lower limit for all allowed choices of the costs and masses. The argument here uses only the listed old shapes with fixed harmonic coefficients.

| Dimension | Strict lower limit on the earlier refit quotient | Budget price | Nodes |
| ---: | ---: | ---: | --- |
| 19 | 0.00890753444 | 0.0003257832 | [dual](nodes19.json) |
| 26 | 0.000918797204 | 0.0004421417 | [dual](nodes26.json) |
| 31 | 0.00016120004 | 0 | [dual](nodes31.json) |
| 33 | 0.000080587109 | 0.0443732901 | [dual](nodes33.json) |
| 34 | 0.000059078049 | 0 | [dual](nodes34.json) |
| 35 | 0.000041708234 | 0.0067051480 | [dual](nodes35.json) |
| 36 | 0.000029983373 | 0 | [dual](nodes36.json) |

All these comparisons concern specific optimization problems. They give no lower bound on packing density and make no claim of optimality over other angular forms, degrees or scales.

[flat]: https://github.com/JUrban/sp2/tree/1c2859a5cce0ea4d6d034d2df13ee5efffece8cf/followup/general16/flat
[trace]: https://github.com/JUrban/sp2/blob/1c2859a5cce0ea4d6d034d2df13ee5efffece8cf/followup/general16/flat/criterion.md
[universal]: https://github.com/JUrban/sp2/tree/1c2859a5cce0ea4d6d034d2df13ee5efffece8cf/followup/solo16/universal
[diamond]: https://github.com/JUrban/sp2/tree/1c2859a5cce0ea4d6d034d2df13ee5efffece8cf/followup/general16/diamond
[radial]: https://github.com/JUrban/sp2/tree/1c2859a5cce0ea4d6d034d2df13ee5efffece8cf/followup/general16/radial
[bv]: https://github.com/JUrban/sp2/tree/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/sprint/a19/bv3
