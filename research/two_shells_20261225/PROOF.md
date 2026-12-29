# A cyclic kernel on two radial shells

The [December 12 proof](../compact_profiles_20261212/PROOF.md) gives the Fourier normalization, the one-shell inequality and the periodic summation argument. We keep its notation and use zero counting cost throughout. The following extension lets us change the angular polynomial when the two neighbors lie in different shells.

## Kernel and positivity

Put $v=|x|^2/r_0^2$ with $r_0^2=s_0/(2\pi)$. Write $R$ for the last knot. On $1\le v\le 1+R$, set $h(v)=\exp(-\phi(v-1))$ for the convex, nondecreasing piecewise affine function in the certificate. Outside this support set $h=0$. For a split at knot $b$, a side is short if $v\le 1+b$ and long otherwise. The verifier allows equality on either side. An input without a split uses only the short shell.

Let $G_j$ denote the normalized Gegenbauer polynomials in dimension $n$. Define

$$
Q(t)=\sum_j c_jG_j(t),\quad L(t)=\sum_j c_j w_j G_j(t),\quad
B=Q(1),\qquad c_0=1,\quad c_j\ge0,\quad |w_j|\le k.
$$

For two nonzero displacements with normalized squared lengths $v,v'$ and angle cosine $t$, set

$$
K(x,y)=\frac{C}{B^2}h(v)h(v')\,
\begin{pmatrix}Q(t)&L(t)\\L(t)&k^2 Q(t)\end{pmatrix}_{\!i,i'},
$$

where the indices are the shells in short, long order. Each harmonic has the positive semidefinite matrix $c_j\left(\begin{smallmatrix}1&w_j\\ w_j&k^2\end{smallmatrix}\right)$. Indeed the shell vectors are $(1,0)$ and $(w_j,\sqrt{k^2-w_j^2})$. Tensor these with the unit spherical features given by the addition theorem, multiplying by $-\sqrt{C c_j}\,h(v)/B$. Give the origin the vector $(\sqrt C,0)$ in degree zero and zero elsewhere. This realizes the whole kernel as a Gram matrix, with

$$
K(0,0)=C,\qquad K(0,x)=-C\,a_i h(v)/B,\qquad
(a_1,a_2)=(1,w_0).
$$

## Pair inequality

Use the normalized Laguerre polynomials of the [one-shell proof, §1](../compact_profiles_20261212/PROOF.md). The physical and Fourier polynomials $P,H$ use the stored coefficients and their alternating signs respectively. Let $s=s_0 v$. To make $f(x)+2K(0,x)+K(x,x)$ nonpositive we require

$$
e^{-s/2}P(s)\le \frac{C}{B}h(v)\left(2a_i-d_i h(v)\right),
\qquad(d_1,d_2)=(1,k^2).
$$

A larger $w_0$ raises the linear term in the outer shell. When $h$ is small the quadratic penalty has less effect. On a segment of slope $m$ the derivative of the right side divided by $C$ is $-2mh(a_i-d_i h)/B$. The checker uses this derivative and interval subdivision on every closed piece, including both limits at the split. Exact polynomials and certified root isolation prove $-P>0$ on $[s_0(1+R),\infty)$ and $H>0$ on $[0,\infty)$.

## Mixed triangles

Write the ordered squared sides as $T,TU,TW$ with $U=1+x$, $W=1+z$, $0\le x\le z$, $T\ge1$. The cosines opposite these sides in **decreasing side length** order are

$$
t=\frac{1+U-W}{2\sqrt U},\quad
\alpha=\frac{1+W-U}{2\sqrt W},\quad
\beta=\frac{U+W-1}{2\sqrt{UW}}.
$$

The checker proves both $Q$ and $L$ strictly negative on $[-1,1/2]$. If $TW>1+R$, only the term with cosine $t\le 1/2$ can survive. When all sides are in the same shell, the [original triangle check, §2](../compact_profiles_20261212/PROOF.md) applies, with an extra positive factor $k^2$ for three long sides.

For the other triangles all weights are positive. Divide the cyclic sum by $C h(T) h(TU)/B^2$. The required inequality is

$$
X+A(Y+D Z)\le 0,\quad
A=\frac{h(TW)}{h(TU)},\qquad D=\frac{h(TU)}{h(T)}.
$$

| Long sides | $X$ | $Y$ | $Z$ | Lower bound on $T$ |
| --- | --- | --- | --- | --- |
| Only $TW$ | $Q(t)$ | $L(\alpha)$ | $L(\beta)$ | $\max(1,(1+b)/W)$ |
| $TU,TW$ | $L(t)$ | $L(\alpha)$ | $k^2 Q(\beta)$ | $\max(1,(1+b)/U)$ |

Both ratios decrease weakly with $T$ by convexity and monotonicity of $\phi$. For a box $x\in[l,r]$, $z\in[a,d]$, take $T_0$ from the last column using $W=1+d$ or $U=1+r$, respectively. Exclude a box if even $T_0(1+a)>1+R$, or if the middle side must be short and $T_0(1+l)>1+b$. Valid upper bounds are

$$
D_\ast = h(T_0(1+l))/h(T_0),\qquad
A_\ast = \begin{cases}
h(T_0(1+a))/h(T_0(1+r)) & r<a,\\
1 & r\ge a.
\end{cases}
$$

The arguments in these ratios stay inside the support. The bounds follow by taking the smallest possible numerator argument and largest denominator argument at $T_0$, using $A\le1$ for overlapping ranges.

On $1\le U,W\le 1+R<2$, $t$ increases with $U$ and decreases with $W$, $\alpha$ does the reverse, and $\beta$ increases with both. This follows by differentiation, including on rectangles crossing the diagonal. The checker evaluates the corresponding extreme corners and encloses each angular polynomial by translating it to the midpoint of the cosine interval. Write $X_\ast,Y_\ast,Z_\ast$ for the resulting upper bounds. It suffices to show

$$
X_\ast + A_\ast\max(0,Y_\ast+D_\ast\max(0,Z_\ast)) < 0.
$$

If the inner sum is negative we can use the global sign $X<0$ directly. Otherwise the checker tests the displayed bound and bisects unresolved boxes along their longer axis. All boxes are closed. Exceeding the depth limit rejects the proof.

## Density

For a periodic packing of number density $\rho$, Poisson summation gives a lower bound $\rho H(0)$ for the mean displacement sum of $f$. Adding the nonnegative rooted sums, each distinct triple contributes twice its cyclic sum, and each pair contributes the residual above. Only $P(0)+C$ remains as an upper bound. [Periodization, §4](../compact_profiles_20261212/PROOF.md) therefore yields for arbitrary packings

$$
\Delta_n\le \frac{(s_0/8)^{n/2}}{\Gamma(1+n/2)}
\frac{P(0)+C}{H(0)}.
$$

For center density replace the first factor by $(s_0/(8\pi))^{n/2}$. The checker compares rigorous enclosures of both expressions against the stored strict decimal endpoints.
