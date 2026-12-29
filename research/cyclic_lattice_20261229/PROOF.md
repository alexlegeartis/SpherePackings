# Upper bounds for arbitrary lattices in ten dimensions

**Update.** The [joint class method](joint_classes/README.md) improves all ten bounds below. The original conventions and arithmetic on this page are used in its proof.

This is a computer-assisted research argument. The mathematical input is the cyclic summation method of [J. Urban, The lattice sphere packing problem in dimension sixteen, section 3, Proposition 4](https://github.com/JUrban/hl-bw16-optimality/blob/6ed79913de70222b8ecdb5f67316003f019eb290/papers/lattice.pdf). We use its density specialization with no extra objective, change the dimension and scale, and verify all multiplicities without a rank cutoff. This file gives the proof and describes how to check the new data.

**Claim.** For every full lattice in dimension 13, 14, 15, 17, 18, 19, 20, 21, 22 or 23, its sphere packing density is strictly below the decimal in the `upper` column of [results.csv](results.csv). No assumption about arithmetic, perfection or a gap between shells is needed. The decimals are rounded outwards. These bounds alone do not prove optimality.

## Common conventions

Write $q(x)=x\cdot x$, $D=\det\operatorname{Gram}(L)=\operatorname{covol}(L)^2$. Take $q(x)\ge4$ off the origin. At minimum 4 the density is $V_n/\sqrt D$ with $V_n=\pi^{n/2}/\Gamma(1+n/2)$. Scaling a lattice to this minimum preserves its packing density. In Urban's paper the symbol $D$ denotes the covolume itself.

Use the Fourier transform with phase $-2\pi i x\cdot y$. Define

$$
B_{j,n}(t)=\sum_{i=0}^j {j\choose i}\frac{(-t)^i}{(n/2)_i},\qquad
P_z(t)=\sum_j z_jB_{j,n}(t),\qquad Q_z(t)=\sum_j(-1)^j z_jB_{j,n}(t)
$$

where $(a)_i=a(a+1)\cdots(a+i-1)$ and $(a)_0=1$. The basic Fourier pair, for $\sigma>0$, is

$$
F_z(x)=e^{-t/2}P_z(t),\quad t=\sigma q(x),\qquad
\widehat F_z(y)=(2\pi/\sigma)^{n/2}e^{-u/2}Q_z(u),\quad u=4\pi^2 q(y)/\sigma .
$$

Indeed the generating series with coefficients $(n/2)_j B_{j,n}(t)/j!$ is $(1-v)^{-n/2}\exp(-tv/(1-v))$. After multiplication by the Gaussian, its Fourier transform replaces $v$ by $-v$ and $t$ by $u$, with the stated constant. Compare coefficients near $v=0$. All functions used below are Schwartz. Poisson summation gives

$$
\sum_{x\in L} F_z(x)\cos(2\pi x\cdot y)
=\frac1{\sqrt D}\sum_{a\in L^*}\widehat F_z(a+y).
$$

Evenness makes the two shifts from the cosine equal. Here $L^*$ consists of vectors pairing integrally with all of $L$.

## Geometry modulo twice the lattice

Count a line as one pair $\{x,-x\}$ with $0\ne x\in L$. Multiples are counted separately. Put $r_x=q(x)/4$ and call a line short if $1\le r_x<2$. There are $N=2^n-1$ nonzero classes modulo $2L$. Signs do not affect the class.

Distinct lines in one class have both half-sums and half-differences nonzero in $L$, so their parameters add to at least 4. In particular at most one is short. The zero class has parameters at least 4.

For an unordered pair of distinct short lines take the two outputs represented by $x-y,x+y$. They lie in one nonzero class. Write $r=r_x$, $s=r_y$ and let $t$ be the absolute cosine. The smaller and larger output parameters are

$$
a=r+s-2\sqrt{rs}\,t,\qquad b=2(r+s)-a.
$$

Three facts control the counting.

1. The output pair determines the input pair by taking half-sums and half-differences. Every pair in a class with both parameters at most $2+\tau$ occurs, for $0<\tau<1$. Its inverse pair has parameter sum at most $2+\tau<3$, so both are short.
2. If $a<2$, the longer output belongs to only one such pair. The companion must be the unique short line of the class. This holds regardless of how large $b$ is.
3. For $a<2$ choose signs giving $x-y$ as short output. The three lines represented by $x,y,x-y$ are distinct. Each of the three pairs recovers the third as its short output. The other output has parameter greater than 2. Thus these input pairs partition into triples, with $(r,s,a)$ cyclically permuted up to interchange of the first two arguments.

## Angular inequality

Use normalized Gegenbauer polynomials $C_0=1$, $C_1=t$,

$$
(j+n-2)C_{j+1}=(2j+n-2)tC_j-jC_{j-1}.
$$

By the addition formula for spherical harmonics, $C_j(u\cdot v)$ is a Gram kernel on the unit sphere. One can take evaluations of an orthonormal basis of degree $j$ harmonics divided by the square root of the dimension, using probability measure on the sphere. The result is rotation invariant, with value 1 on the diagonal, and satisfies the zonal harmonic equation defining $C_j$.

The data `forms` are positive definite matrices

$$
G_0=\begin{pmatrix}g&c^\top\\ c&M_0\end{pmatrix},\quad M_1,\ldots,M_p.
$$

Put $v_i(r)=(2-r)T_i(2r-3)$ for $0\le i<k$, where $T_i$ are Chebyshev polynomials of the first kind and $k$ is the size of $M_0$. Write

$$
K(r,s,a)=\sum_{j=0}^p v(r)^\top M_j v(s)\,
 C_{2j}\left(\frac{r+s-a}{2\sqrt{rs}}\right),\qquad
D_0(r)=c^\top v(r)+K(r,r,0)/2 .
$$

The third argument of $K$ is always a squared-length parameter, so 0 in the diagonal term means cosine 1. For the short lines,

$$
\sum_{\{x,y\}}K(r,s,a)+\sum_x D_0(r_x)\ \ge\ -g/2 .
$$

Twice the left side plus $g$ is the sum of the $G_0$ form on $(1,\sum_x v(r_x))$ and squared norms from the other kernels. In each of those norms the summand for $x$ is $M_j^{1/2}v(r_x)$ tensored with the degree $2j$ harmonic evaluation at the unit direction of $x$. Even degrees remove sign dependence.

## Finite criterion

The JSON entries `z`, `S`, `width` and `prices` specify $z$, $S$, $100\tau$ and $(B,d,\gamma,h_0,h_1,h_2,h_3)$, respectively. All prices are nonnegative, $\gamma>0$. Use $\sigma=S/4$ and set

$$
H(r)=2N e^{-Sr/2}P_z(Sr),\qquad
\rho(b)=\max(0,1-(b-2)/\tau)^2\quad(b\ge2).
$$

Put $\omega(a)=0$ below $2-\tau$. On $[2-\tau,2]$ use the cubic $\sum_{i=0}^3 h_i {3\choose i} w^i(1-w)^{3-i}$ with $w=(2-a)/\tau$.

The verifier checks $Q_z\ge0$ on $[0,\infty)$ and $Q_z(0)>0$. For every integer $m\ge0$ it checks

$$
md-\binom m2\gamma\le B,\qquad
H(a)+D_0(a)+m\omega(a)-\binom m2\gamma\le B\quad(1\le a\le2),
$$

and $H(b)\le d\rho(b)$ for $b\ge2$. The remaining inequalities, for $r,s\in[1,2]$ and $b=2(r+s)-a$, are

$$
K(r,s,a)+\gamma\rho(a)\rho(b)\le0\qquad(2\le a\le r+s),
$$

$$
\sum_{\rm cyc}\big[K(r,s,a)+H(b)-\omega(a)\rho(b)\big]\le0 \qquad(1\le a\le2).
$$

Recompute $b$ in each term of the cyclic sum.

**Summation.** Add all $H$ terms, the short-line $D_0$ terms and the short-pair $K$ terms. For triples use the last inequality, including $H$ of each longer output exactly once by facts 2 and 3. Assign the resulting upper bounds $\omega(a)\rho(b)$ to the respective classes. All remaining pairs give upper bounds $-\gamma\rho(a)\rho(b)$ in their output classes.

In one nonzero class retain each long line of parameter $b_i\le2+\tau$ independently with probability $\rho(b_i)$, and call the count $M$. By fact 1 every pair of listed long lines has contributed the corresponding negative term. Their sum is $-\gamma\,\mathbb E\binom M2$. If the class has no short line, the rest contributes at most $d\,\mathbb E M$. If it has a short line of parameter $a$, each listed long line already occurred with that short line in a triple. The remaining upper bound is $H(a)+D_0(a)+\omega(a)\mathbb E M$. In both cases the full class bound is $B$ by the scalar tests. Any unused long tail is nonpositive, including the zero class. Thus the original sum is at most $NB$.

Combine the angular inequality with Poisson summation at zero. With $F=P_z(0)+B+g/(2N)>0$ this gives

$$
(8\pi/S)^{n/2} Q_z(0)/\sqrt D\le F,\qquad
D\ge (8\pi/S)^n(Q_z(0)/F)^2,\qquad
\Delta(L)\le \frac{(S/8)^{n/2} F}{\Gamma(1+n/2) Q_z(0)}.
$$

The last expression is for the packing at minimum 4. The determinant inequality holds also for minimum greater than 4. This proves the claimed bounds once the data pass the tests below.
## Audit of the finite tests

[check.py](check.py) and [polynomial.py](polynomial.py) read only the certificate data. Search scripts and floating point optimizers play no part in acceptance.

* **Matrices.** Check symmetry and use a positive pivot, replacing each trailing block $A$ by $a_{11}A-bb^\top$ and dividing out any common positive factor. Positive pivots down to size one imply positive definiteness.
* **Univariate signs.** Convert power coefficients after an affine change to Bernstein coefficients using $t^j=\sum_{i=j}^m\binom ij\binom mj^{-1}B_i^m(t)$, where $B_i^m(t)=\binom mi t^i(1-t)^{m-i}$. For a ray $[a,\infty)$ take $x=a+t/(1-t)$ and clear $(1-t)^m$. Repeated midpoint subdivisions use de Casteljau's algorithm. Nonnegative coefficients suffice because the Bernstein basis is nonnegative. Failure to resolve a condition aborts the check.
* **Scalar exponentials.** Write $E_l(x)=\sum_{j=0}^l x^j/j!$ and $R_l(x)=x^{l+1}/((l+1)!(1-x/(l+2)))$. For $0\le x<l+2$, the absolute error of $E_l$ on $[-x,x]$ is bounded by $R_l(x)$ by comparison with a geometric series. Multiply $H(r)+T(r)\le0$ by $e^{Sr/2}$. Replace this exponential by $E_{140}(Sr/2)$ and add the upper error $R_{140}(S(2+\tau)/2)\sum_i|T_i|b^i$ on an interval ending at $b$, using power coefficients of $T$. Beyond $2+\tau$ only a polynomial sign remains. Checking multiplicities ends once $m\gamma\ge\max(d,h_0,\dots,h_3)$, as the next increments are then nonpositive. Outside the support of $\omega$, $m=0$ suffices for the short-line condition.
* **Long outputs.** Set $a=2+(r+s-2)v$ with $0\le v\le1$. Multiply the angular term by $(rs)^p$ to clear the even powers of the cosine denominator. Check that the kernel with both factors $2-r,2-s$ removed is nonpositive throughout the cube. Also check the full charged inequality wherever $b\le2+\tau$ using polynomial continuations of the two squared factors of $\rho$. The continuation tests may cover extra points close to the boundary, which is safe. In `check_box` for `long` the two arrays separately represent the untapered kernel and the **whole** charged expression.
* **Triangles.** Multiply by $(rsa)^p$. The cyclic expression is symmetric. Subdivide each parameter into eight intervals of width $1/8$ and keep the 120 boxes with nondecreasing interval indices. For the two cyclic terms that omit one of the first two parameters in the sum $2(r+s)$, the longer output is at least $3-1/8>2+\tau$, even if two indices coincide. Only the term with $a$ in the last interval can require $\omega(a)\rho(b)$. Wherever $b\le2+\tau$, $a=2(r+s)-b\ge2-\tau$, so the polynomial expression is valid. On any box we can first try the stronger inequality omitting this nonpositive term. Otherwise subdivide and use it only on boxes entirely in its support.
* **Radial models on these boxes.** In local coordinates $u,v,w\in[-1,1]$ set $t=2u+2v-w$, $x=t/5$, $b=b_0+t/16$, with $b_0$ the center value. Divide all multivariate expressions by $Q_z(0)>0$. The radial term is $A(x)e^{-y-Cx}$, with $A(x)=2NP_z(S(b_0+5x/16))/Q_z(0)$, $y=Sb_0/2$, $C=5S/32$. Put $U=E_{250}(y)>0$. Approximate by $A(x)E_{64}(-Cx)/U$. Since $0\le e^y-U\le R_{250}(y)$, a uniform error is
$$
\|A\|_1 R_{64}(C)/U+
\|A(x)E_{64}(-Cx)\|_1 R_{250}(y)/U^2,
$$
where the norms sum absolute power coefficients. Convert exactly using $x^j=2^{-j}\sum_h\binom jh T_{|j-2h|}(x)$. Dropping degrees above 14 costs at most the sum of absolute dropped coefficients since $|T_i(x)|\le1$. Convert back to powers of $t$, round down in units $2^{-100}$, add $\sum_{i=0}^{14}5^i$ such units and the previous errors rounded up to the constant. The result is a pointwise upper bound. Multiply by $(rsa)^p$ and substitute each cyclic permutation.
* **Tensor arithmetic.** The angular powers and conversion matrices use Python integers with explicit positive denominators. Each axis uses the Bernstein identity above. Round each resulting coefficient **up** to multiples of $2^{-43}$ and round every subsequent midpoint average up. Addition and subdivision preserve upper bounds. All multidimensional arrays in this computation use Python integers in NumPy object arrays. Nonpositive upper coefficients on every leaf finish the proof. In particular signs on a finite sample grid would be insufficient.
* **Decimal rounding.** Square the density expression. In odd dimensions use a rational lower bound for $\pi$ from $16\arctan(1/5)-4\arctan(1/239)$ with alternating series truncated after 16 and 5 terms, respectively. Use integer square root followed by a strict upward step at 17 decimal places.

The optional [crosscheck.py](crosscheck.py) independently verifies the two univariate rays in each density record, plus the ray and compact polynomial conditions specified there for the other two arguments. It does not check the multivariate part.
