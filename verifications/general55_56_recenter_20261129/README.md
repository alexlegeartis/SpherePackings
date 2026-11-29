# Certified unrestricted packing bounds in dimensions 55 and 56

For every sphere packing, with no lattice or antipodal premise, the covered-volume density satisfies
$$
\Delta_{55}<3.63329064\cdot10^{-8},
\qquad
\Delta_{56}<2.36711274\cdot10^{-8}.
$$
The 55D result fills the project's first high-dimensional gap, but **does not beat** the published 55D numerical bootstrap benchmark ≈$3.57847516992\cdot10^{-8}$: the certified number is about 1.53% higher. The 56D statement is about **4.70% below the published value** $2.48393710\cdot10^{-8}$ in [Cohn's archived table](https://hdl.handle.net/1721.1/153311). This comparison does not assert the status of an uninspected external coefficient file or exhaustive priority. The table refers to a supplementary $\texttt{rigorous.txt}$; its applicability to particular neighboring rows should be checked from the coefficient data, not inferred from our status for the 55D numerical extraction. Zubrilina's 55D result is lattice-only; it is not a same-class comparator.

## 57D source and restriction

The source is [verifications/general57_pc29_geomfix_20261117 at commit 2fc0668f01ddb88c76feaddf8c2eba4d2ebc1194](https://github.com/alexlegeartis/SpherePackings/tree/2fc0668f01ddb88c76feaddf8c2eba4d2ebc1194/verifications/general57_pc29_geomfix_20261117). The compressed $\texttt{proof.tar.xz}$ has SHA-256 $\texttt{e3951cc4ac0432acc085a38885516fc108475960da56220ae921a3382cfae1bf}$. Its exact $\texttt{scalar/repaired.json}$ SHA-256 is $\texttt{98c25da9be7e3a4ba488899bb3bd04eeb67cf3f9ccb5f7519ce9c0d498c56da3}$, and exact $\texttt{geometry/dim57/frozen.json}$ SHA-256 is $\texttt{a6a9266ab9787491298805ad9f6ce029504363fde2ff99ff49055a85751f93f9}$. The source fully verifies the compact PC29 cyclic kernel, angular edge signs, Fourier degree-71 nonnegative factorization, scalar tail and 621 annuli on $[25,180]$ with their count caps. The frozen 57D proof inputs are mandatory; this supplement does not redo the 57D trace.

For $n=55,56$ use a fixed Euclidean $n$-plane in $\mathbb R^{57}$. Keep the same restricted scalar $f_n(x)=f_{57}(x,0)$ with $f_{57}(x)=e^{-X}P(X)$, $X=\pi|x|^2$. Fourier inversion and Fubini give
$$
\widehat f_n(\xi)=\int_{\mathbb R^{57-n}}
\widehat f_{57}(\xi,\eta)\,d\eta\ge0.
$$
With $k=57-n$, the normalized Fourier at zero is
$$
A_n=\widehat f_n(0)=\sum_{j=0}^{71}(k/2)_jQ_j
=\sum_{j=0}^{71}(n/2)_jP_j.
$$
The two expressions come from polar integration of the Fourier marginal and the spatial restriction respectively. The $P,Q$ are the archive's exact coefficients in $X=\pi|\cdot|^2$. No $\pi$ is missing from the two discarded integrals: the unit Gaussian has integral 1 in every Euclidean dimension. Directed 90-digit rational arithmetic yields $A_{55}=1.19512353852349826044\ldots$ and $A_{56}=1.09602232627332687189\ldots$.

## Recover the extra constant harmonic and reduce the origin charge

For both arguments nonzero, retain the actual 57D kernel restricted to the plane, namely $q^{-2}H(|x|^2)^{\mathsf T}Q_{\!K}(\langle\hat x,\hat y\rangle)H(|y|^2)$, where the source $Q_{\!K}(t)=\sum_\ell c_\ell P_\ell^{(57)}(t)B_\ell$ is matrix-valued and $P_\ell^{(57)}(1)=1$. By the source's PSD harmonic matrices, $Q_{\!K}$ is a PSD matrix kernel of two unit vectors, and it stays PSD under restriction. Let $M_n$ be its constant angular mean over the unit sphere in $\mathbb R^n$, $\int Q_{\!K}(\langle u,v\rangle)\,d\sigma(v)$, independent of $u$ by rotation invariance. Then $Q_{\!K}-M_n$ is still PSD in the $n$-plane. Indeed for any finite test vectors $w_i\in\mathbb R^2$ at directions $u_i$, add the signed vector measure $-(\sum w_i)\sigma$. The PSD quadratic form extends from finite to these measures by approximate quadrature and continuity; its resulting value is exactly the original quadratic form minus $(\sum w_i)^{\mathsf T}M_n(\sum w_i)$.

Now keep $K(0,x)=q^{-1}z^{\mathsf T}H(|x|^2)$ for every nonzero $x$, and replace only $K(0,0)$ by
$$
s_n=z^{\mathsf T}M_n^{-1}z.
$$
To verify PSD, use the zero-mean part on the nonzero vectors with zero interactions at the origin. Add the constant radial part and the origin's Schur block $\begin{pmatrix}s_n&z^{\mathsf T}\\ z&M_n\end{pmatrix}\succeq0$, with the nonzero radial features scaled by $q^{-1}$. The two contributions recombine to exactly the same nonzero/nonzero terms and the same $K(0,x)$. There is **no subtraction from the actual off-origin kernel**. The change is only the diagonal charge at $(0,0)$, from $\approx0.479391375$ to $s_{55}\approx0.269017838246866$ or $s_{56}\approx0.356408833380062$.

For hand-checking $M_n$, write $\lambda=(57-2)/2=55/2$, $\alpha=n/2$, and $\beta=(57-n)/2$. The mean $a_\ell$ of the source's normalized Gegenbauer polynomial in dimension $n$ is zero for odd $\ell$, and
$$
a_{2j}=\frac{(\lambda)_j(\beta)_j}{j!(\alpha)_j}\frac{(2j)!}{(2\lambda)_{2j}},
\qquad M_n=\sum_\ell c_\ell a_\ell B_\ell.
$$
Expand $C_{2j}^\lambda(t)$ and use $\mathbb E t^{2i}=(1/2)_i/(\alpha)_i$; the terminating binomial Vandermonde sum yields this formula. For $n=55$, $\alpha=\lambda,\beta=1$, giving $a_{2j}=(2j)!/(55)_{2j}$. The checker computes both the closed expression and the literal expansion exactly.

## Why every old pointwise inequality and cap still applies

A genuine triangle involves only nonzero difference vectors in each cyclic term. Thus $K(v,w)$ for it is literally unchanged, and the same angle bounds, compact cube interval certificate, and cutoff-edge signs apply. For a pair of distinct points, the scalar-plus-kernel residual $f(v)+K(v,v)+2K(0,v)$ is likewise literally unchanged. All existing annuli over $X\in[25,180]$ and the full tail retain exactly the same residual function. The 57D per-center count caps apply to lower-dimensional neighbor sets by inclusion, as those sets embed isometrically. Its old nonnegative budget $E$ remains valid. This is an argument about the existing certified pointwise functions, not extrapolation of dimension-dependent sign coefficients.

A direct way to check admissibility at the origin: for a periodic separated center set, the sums of $K(y-x,z-x)$ over $y,z$ at each anchor $x$ are finite by compact support and nonnegative by PSD. Sum over anchors modulo the period. For an orbit of three distinct centers, the three anchors give twice the certified nonpositive cyclic sum. All equal triples give $s_n$ per anchor, while exactly two equal centers give $K(v,v)+2K(0,v)$ per directed nonzero difference. Hence the average of the latter over centers is at least $-s_n$. The average pair sum of $f_n$, including $f_n(0)$, is at most $P(0)+s_n+E$ by the certified residual cap. Periodic Poisson summation bounds it below by $A_n$ times the center number density, through the zero Fourier term and the nonnegativity of the other terms. Thus only $f_n$ needs continuity and Schwartz decay; **no continuity of $K$ at the origin is used or needed**. This is expressly part of the pinned source `geometry/THEOREM.md`.

The only change to the real-space counting right side is $P(0)+s+E\mapsto P(0)+s_n+E$. Divide the two restricted test functions, all residual heights and $E$ by $A_n$ to enforce Fourier-at-zero normalization. After periodization, the bound holds for arbitrary (not only periodic) packings. With the inherited contact coordinate $d=25$ the result is
$$
\Delta_n\le\frac{(25/4)^{n/2}}{\Gamma(n/2+1)}
             \frac{P(0)+s_n+E}{A_n}.
$$
The 56D volume factor is rational. In 55D square the bound and certify a rational $\pi$ lower bound using Machin's identity and alternating partial sums. The strict decimal endpoints follow by exact cross multiplication.

## Replay and audit scope

Run $\texttt{python verify.py path/to/proof.tar.xz}$ with the existing 57D packet and only the Python standard library. The little transport checker verifies the compressed hash, all seven pinned files, radial interval endpoints and continuity, parent budget, exact rational PSD data, both angular mean calculations, both directed moment intervals, Schur origin charge, and strict rounding; the mathematical kernel and Fourier transport are as above. The exact arithmetic was independently evaluated in hosted BigInt against the archive bytes, including both moment paths. The source's own $\texttt{run_all.py --full}$ is the separate complete 57D replay.

For the literature scope, the $N=478$ 55D comparison derives from the primary [Afkhami-Jeddi et al. dataset](https://hdl.handle.net/1721.1/125646), not a globally sign-certified 55D primal coefficient file. Cohn's printed table omits 55, and contains 56,64,72; the [2026 asymptotic exponent theorem](https://cdn.openai.com/pdf/ten-proofs-oai.pdf#page=6) is not a tabulated finite 55D certificate. No extrapolation from its $o(1)$ term is used here.

## Independent compact arithmetic replay

Run `python verify_fraction.py < exact_inputs.json`. The replay reconstructs the exact Fourier polynomial from its factored source, checks the canonical coefficient hash, recovers the spatial constant from the Fourier involution, integrates the angular means directly from monomials, and compares both density endpoints with Python's exact rational arithmetic. It passed for both dimensions. The compact input shares the parent evidence and is not a replacement for either parent sign verification or the archive identity check.
