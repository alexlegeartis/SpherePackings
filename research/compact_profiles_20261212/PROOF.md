# A compact cyclic kernel for unrestricted sphere packing

The claim for each dimension is the strict occupied-density bound in [results.csv](results.csv). The 37 comparisons with Kremer use only the two functions below. Dimensions 9 and 16 additionally use a bound on the average number of neighbors in a thin shell. All parameters inside a certificate are rational.

## 1. Functions and normalization

Use the Fourier transform with phase $-2\pi i x\cdot y$. Set $s=2\pi |x|^2$ and choose minimum center separation $r_0=\sqrt{s_0/(2\pi)}$. Thus $v=s/s_0$ is squared distance in units of the squared minimum. In dimension $n$, put $a=n/2$. Write

$$
L_k(s)=L_k^{(a-1)}(s)/L_k^{(a-1)}(0),\qquad
P(s)=\sum_k p_k L_k(s),\qquad H(s)=\sum_k(-1)^k p_k L_k(s).
$$

Here the first symbol on the left denotes our normalized Laguerre polynomial. The function $f(x)=e^{-s/2}P(s)$ has Fourier transform $e^{-s/2}H(s)$ in the frequency variable. This follows by applying the Gaussian transform to the Laguerre generating function. The tests also verify this polynomial identity using the transform of each monomial times the Gaussian. The verifier proves $H(s)>0$ for all $s\ge0$.

Let $Q(t)=\sum_j c_j G_j(t)$, where $G_j$ are the dimension-$n$ Gegenbauer polynomials normalized to one at one. The coefficients satisfy $c_0=1$ and $c_j\ge0$. Write $B=Q(1)$. The knots and ordinates specify a piecewise affine, convex, nondecreasing function $\phi$ on $[0,R]$, with $\phi(0)=0$. Define

$$
h(v)=\begin{cases}
\exp(-\phi(v-1)) & 1\le v\le 1+R,\\
0 & v>1+R.
\end{cases}
$$

Use an origin feature and a rooted kernel on admissible nonzero vectors. For $v=|x|^2/r_0^2$ and $v'=|y|^2/r_0^2$ set

$$
K(0,0)=C,\quad K(0,x)=K(x,0)=-C h(v)/B,\quad
K(x,y)=\frac{C}{B^2} h(v)h(v')Q\left(\frac{x\cdot y}{|x|\,|y|}\right).
$$

Here $C>0$. For the constant harmonic the features are $\sqrt C$ at the origin and $-\sqrt C h(v)/B$ elsewhere. The addition theorem supplies positive semidefinite kernels for every other harmonic, with zero feature at the origin. This proves positivity of all finite rooted quadratic forms.

## 2. Triangle condition

For any triangle of centers, the sum of the three kernels rooted at its vertices must be nonpositive. Write the ordered squared sides in minimum-distance units as $T, TU, TW$, where $T\ge1$, $U=1+x$, $W=1+z$ and $0\le x\le z$. The cosines opposite the longest, middle and shortest sides are respectively

$$
t=\frac{1+x-z}{2\sqrt U},\quad
\alpha=\frac{1+z-x}{2\sqrt W},\quad
\beta=\frac{1+x+z}{2\sqrt{UW}}.
$$

Hence $-1\le t\le1/2$ and $t\le\alpha\le\beta$. The verifier proves $Q<0$ throughout $[-1,1/2]$ and $Q'\ge0$ on $[1/2,1]$. If $TW>1+R$, the two terms involving the longest side vanish. The remaining term has sign controlled by $Q(t)$, even if another side is outside the support. This also covers degenerate triangles.

Otherwise all three weights are positive. Divide out $(C/B^2)h(T)h(TU)$. The target is

$$
Q(t)+A_T Q(\alpha)+B_T Q(\beta)\le0,\qquad
A_T=\frac{h(TW)}{h(TU)},\quad B_T=\frac{h(TW)}{h(T)}.
$$

For $b\ge a'\ge1$, $\phi(Tb-1)-\phi(Ta'-1)$ is nondecreasing wherever both arguments lie in the support. On each linear piece its derivative is nonnegative by monotonicity and nonnegativity of the slopes, and the difference is continuous at knots. Thus $A_T$, $B_T$ and $B_T/A_T$ are nonincreasing. If both later angular terms are nonpositive the result follows at once. If both are nonnegative it suffices to check $T=1$. In the only mixed case, $Q(\alpha)<0<Q(\beta)$, the last two terms are

$$
A_T\left[Q(\alpha)+(B_T/A_T)Q(\beta)\right].
$$

While the bracket is positive the product cannot increase. Once the bracket is nonpositive, $Q(t)<0$ suffices. This proves the reduction to $T=1$.

The verifier covers the closed triangle $0\le x\le z\le R$ by splitting both axes at the knots. On each rectangle it checks

$$
F(x,z)=Q(t)+e^{\phi(x)-\phi(z)}Q(\alpha)+e^{-\phi(z)}Q(\beta)<0.
$$

It uses either a direct interval enclosure or the center value plus enclosures of the absolute partial derivatives times the corresponding half-widths. The formulas on each piece extend smoothly over its full rectangle. Clipping a rectangle to $x\le z$ by shrinking its coordinate ranges retains all required points. Equal endpoints omitted between adjacent pieces are included in the closed diagonal pieces. Bisection is exhaustive. A depth limit causes rejection.

## 3. Pair condition and shell costs

The cost $D$ is zero for all 37 Kremer comparisons. In these dimensions the verifier proves the pair inequality with right side zero. For the two additional rows let $M$ bound the average number of other centers per center for $1\le v<\tau$. The same verification proves

$$
f(x)+2K(0,x)+K(x,x)
=e^{-s/2}P(s)-\frac C B(2h(v)-h(v)^2)
\le \frac D M \mathbf{1}_{[1,\tau)}(v).
$$

The verifier works on each linear piece separately, splitting at $\tau$ and imposing the zero allowance at the outer endpoint. It translates the polynomial to a variable in $[-1,1]$ and encloses the residual directly or by its midpoint and derivative. Beyond the support, it proves $P<0$ on the complete ray $s\ge s_0(1+R)$. This also handles the jump in $h$. All ray and angular sign checks use exact polynomials, certified complex root isolation with multiplicities and sign tests, or nonnegative shifted coefficients. Arb ball arithmetic encloses the nonpolynomial expressions.

- **9D.** Use $M=373$ and $\tau=(1.003012)^2$. This invokes the published average degree bound at $\epsilon=0.003013$ from de Laat, de Oliveira Filho and Vallentin, [Theorem 1.4 and Table 2](https://arxiv.org/pdf/1206.2608#page=29). The shell is strictly narrower than their shell. The external SDP is not rerun.
- **16D.** Use $M=7724$ and $\tau=500/499$. For two neighbors of a fixed center with normalized squared radii $u,v$ in the shell, the inner product of their directions is at most $(u+v-1)/(2\sqrt{uv})$. This increases in both variables on $[1,\tau]^2$ since $\tau<2$. Its maximum is $1-1/(2\tau)=501/1000$. The [existing spherical proof](../../verifications/dim16/widened_reconstruction/PROOF.md) gives an upper bound strictly below 7725 at that cap. The integer count is therefore at most 7724 for each center. The replay checks the exact count certificate in a temporary directory.

## 4. Summation

This uses the cyclic three-point method of Cohn, de Laat and Salmon, [Theorem 2.4 and (2.4)](https://arxiv.org/pdf/2206.15373#page=12). A direct argument also handles the cutoff.

Take a periodic packing with center number density $\rho$. Average the sum of $f$ over displacements from each center in a period, including the origin. Poisson summation on the period lattice gives a lower bound $\rho H(0)$ because each nonzero frequency contributes a nonnegative Fourier value times a squared modulus. Add the average rooted sum of $K$ over ordered pairs of displacements, including zero. Each rooted sum is nonnegative and finite by the support cutoff.

The zero terms contribute $P(0)+C$. The terms with a single other center give exactly the pair residual, bounded in average by $D$. Each unordered triple contributes twice the cyclic sum, hence at most zero. Grouping by translations is legitimate since only finitely many nonzero kernel terms occur per period. Only the Schwartz function $f$ enters Poisson summation. We obtain

$$
\rho H(0)\le P(0)+C+D,\qquad
\Delta_n\le\frac{(s_0/8)^{n/2}}{\Gamma(1+n/2)}
\frac{P(0)+C+D}{H(0)}.
$$

The center-density formula replaces the prefactor by $(s_0/(8\pi))^{n/2}$. Periodizing large packing windows with a separating boundary strip loses a vanishing fraction of the volume, giving the same bound for arbitrary packings. Strict inequalities for the reported decimals follow by outward rounding.
