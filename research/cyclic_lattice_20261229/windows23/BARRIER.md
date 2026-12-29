# A limit of direct cyclic bounds in 23 dimensions

This is a statement about one explicit family of certificates. It concerns the [cyclic specialization](../PROOF.md) inspired by [Urban’s method](https://github.com/JUrban/hl-bw16-optimality/blob/6ed79913de70222b8ecdb5f67316003f019eb290/papers/lattice.pdf). We allow additional freedom in the radial function and angular kernels. We keep the same rules for charging classes. The [extra geometric inequalities](README.md) and [rounding argument](THRESHOLDS.md) go beyond this family.

## Criterion and result

Use $r=q(x)/4$, $N=2^{23}-1$. Capital $B$ below is the scalar **price** in the criterion. Denote the desired count by $B_\epsilon$ with $\epsilon\in\{0.005,0.010,0.015,0.020\}$. Define $I(r)$ to be its indicator evaluated at squared length $4r$.

Use all the scalar, triangle and long-pair tests in the [finite criterion](../PROOF.md#finite-criterion) with the following conventions.

* $H(r)=2N f(x)$ for any real radial Schwartz function $f$ with $\widehat f\ge0$. Use the phase $-2\pi i x\cdot y$.
* Add $\lambda I(a)$ on the left of the single-short-line test $H(a)+D_0(a)+m\omega(a)-\binom m2\gamma\le B$, with $\lambda\ge0$. There is no objective term in the triangle test.
* The angular part may use arbitrary radial features and any finite selection of even Gegenbauer orders with positive semidefinite forms as in the criterion. The constant entry in its augmented order-zero form is $g$.
* Use $0<\tau\le7/20$ and $\chi(b)=\max(0,1-(b-2)/\tau)^2$ for $b\ge2$ (called $\rho$ in the criterion). All class prices are nonnegative. It is enough here that $\omega$ be nonnegative and vanish below $2-\tau$. We use the class tests only for integers $0\le m\le23$.

The usual summation gives $\lambda B_\epsilon+N\widehat f(0)/\sqrt D\le N(B+f(0))+g/2$ for a lattice. Thus for $D\le4$ and $\lambda>0$ the direct upper bound is

$$
U=\frac{N(B+f(0)-\widehat f(0)/2)+g/2}{\lambda}.
$$

**Theorem.** Every such $U$ is at least 8,000,000. For $\lambda=0$ and $\widehat f(0)>0$, every direct upper bound $(B+f(0)+g/(2N))/\widehat f(0)$ on center density exceeds $0.5645$. Neither statement bounds what can be proved by further restrictions or a separate rigidity argument. In particular, allowing a negative Fourier transform in a gap known to be free of nonzero dual points changes the problem.

We prove the two conclusions using [count.json](count.json) and [density.json](density.json) respectively. These give linear combinations of the certificate inequalities. They make no assertion about the existence of configurations or lattices with these weights.

## Short lines and pairs

The four parameters $r_i$ are $1,1.49,1.51,1.99$. The integers `M` give counts $M_i$ of short lines. Their sum $m_0$ is less than $N$. The last three parameters contribute to each of the four counts. Their combined masses are 8,000,000 and 5,000,000 respectively.

The array `T` records triangle counts indexed by triples $i\le j\le k$ in lexicographic order, with indices from 0 to 3. For each of the three cyclic rotations include the pair $(i,j)$ with smaller output $a=r_k$, weighted by the triangle count. Include a long line of parameter $b=2(r_i+r_j)-a$ with that same weight. Repetitions are included with full multiplicity.

The array `W` records pairs with both outputs long, in lexicographic order $i\le j$, then $\ell=0,\ldots,18$. Use $a=2+(r_i+r_j-2)\ell/18$, with just $\ell=0$ if $i=j=0$. These contribute the angular term and the long-pair inequality. They do not specify radial masses of their outputs. This distinction is essential to the limitation proved here. In particular `W[0]` contributes $\gamma$ per pair to that inequality because $a=b=2$.

Let $C_j$ be the normalized Gegenbauer polynomials in dimension 23. Make the symmetric matrices

$$
A_j=\operatorname{diag}(M)+\sum_{\rm pairs} w\,(e_i e_l^\top+e_l e_i^\top) C_{2j}(t),\qquad
t=\frac{r_i+r_l-a}{2\sqrt{r_i r_l}},
$$

where $w$ is the pair weight and $e_i$ the coordinate vector. The [checker](check_barrier.py) verifies $A_0=MM^\top$ exactly, including the pair counts for each type. It verifies positive definiteness of $A_j$ by rational Schur complements for $1\le j\le80$. Even orders need only $t^2$, which is rational.

For higher orders use the spherical average

$$
C_{2j}(t)=\mathbb E\big(t+i\sqrt{1-t^2}\,U\big)^{2j},
$$

where $U$ is a coordinate of a uniform point on the unit sphere in $\mathbb R^{22}$. Indeed averaging $(x_1+i\,x'\cdot u)^{2j}$ over such unit vectors $u$ gives a rotationally symmetric harmonic polynomial with value 1 at the pole. Each integrand is harmonic since the complex coefficient vector has square zero. The normalized zonal harmonic is unique. The moments obey $\mathbb E U^{2i+2}/\mathbb E U^{2i}=(2i+1)/(22+2i)$ by spherical integration. Since $t^2\le9/16$, the checker verifies

$$
(m_0-1)\,\mathbb E\big(9/16+7U^2/16\big)^{80}<1 .
$$

This bounds the total absolute contribution of all pair terms in row $i$ by less than $M_i$, using the row count from $A_0$. Thus the matrices stay positive definite. Testing positive semidefinite forms on these matrices, with the augmentation $(1,M)(1,M)^\top$ in order zero, gives the angular lower bound $-g/2$ for the weighted sum of $D_0$ and $K$. This works for arbitrary feature values on the four radii.

## Class prices

In addition to the triangle outputs, use the `tail` records $[j,w]$ as $w/(2H_0)$ long lines at parameter $j/32$, where $H_0=10^9$. For each short type $i$ put the total weight of its assigned triangle outputs times $\chi(b)$ into a load $s_i$. Assign the corresponding load of the extra long lines to the $N-m_0$ empty classes. Use $\tau=7/20$ to dominate every allowed $\chi$. Here an empty class means one with no short line.

For a group of $n$ classes carrying load $s$, write $\lceil s\rceil=nm+l$ with $0\le l<n$. Use the class inequality at $m$ for $n-l$ classes and $m+1$ for the other $l$. The total multiplicity covers $s$. Its cost in units of $\gamma$ is $n\binom m2+lm$. The total cost for all five groups is at most `W[0]`. Only that entry is used to pay the cost. The remaining long-pair inequalities yield $K\le0$.

Indeed the cyclic inequalities bound the corresponding sums of $K+H(b)$ by $\omega(a)\chi(b)$ per output. The extra long lines contribute at most $d\chi(b)$ each. Adding the single-line and empty-class inequalities therefore covers these positive terms. The $\gamma$ cost is canceled by the long pairs just described. This argument uses only totals and the signs of the prices. The continuous part of the radial measure below contributes nonpositively since $H\le0$ beyond $2+\tau$.

## A radial functional for all nonnegative Fourier transforms

Give each listed line twice its weight as vector mass, distributed uniformly on its sphere. Let $A_q$ be the total vector mass at squared length $q$, $\sigma_R$ the probability measure on the sphere of radius $R$, and $V$ the volume of the 23-dimensional unit ball. Write

$$
R=11/2,\qquad A=\texttt{vol}/H_0,\qquad \eta=A/(V R^{23}).
$$

All listed masses have $4\le q\le R^2$. Use the positive tempered measure

$$
\mu=\delta_0+\sum_q A_q\sigma_{\sqrt q}+\eta\,{\bf1}_{|x|>R}\,dx .
$$

For the uniform sphere in dimension $d$ let $\Omega_d(s)$ be the expectation of $\cos(s u_1)$. The unit ball in dimension 23 is the projection onto the first 23 coordinates of the uniform sphere in dimension 25, with normalized measures. This follows by slicing, or by comparing coordinate moments. Thus

$$
\widehat\mu=\eta\delta_0+G(2\pi|y|)\,dy,\qquad
G(x)=1+\sum_q A_q\Omega_{23}(\sqrt q\,x)-A\Omega_{25}(Rx).
$$

The [exact check](fourier.py) below proves $G>0$ everywhere. Hence $\int f\,d\mu\ge\eta\widehat f(0)$ for every permitted $f$. Also $V=2^{12}\pi^{11}/23!!$, so $\pi<3.141593$ gives $\eta>0.5008$ in the first example and $\eta>0.5645$ in the second.

Combining the angular lower bound, radial lower bound and class upper bound gives

$$
N\big(\eta\widehat f(0)-f(0)\big)+\lambda\sum_{i=1}^{3}M_i-g/2\le NB .
$$

This proves both conclusions. In particular the obstruction on the four counts is much larger than the improvement obtained by [strengthening their lower bounds](THRESHOLDS.md).

## Checking the Fourier sign

For $x\ge40$ use $\Omega_1(s)=\cos s$, $\Omega_3(s)=\sin(s)/s$ and

$$
\Omega_{d+2}(s)=\frac{d(d-2)}{s^2}\big(\Omega_d(s)-\Omega_{d-2}(s)\big).
$$

This follows by comparing the series below. The checker uses $1,1/s$ as initial absolute bounds and replaces subtraction by addition. The bounds decrease with $s$, so rational lower bounds on $40\sqrt q$ suffice. The sum of the absolute bounds with their weights, excluding the constant, is less than $1/5$.

For $0\le x\le40$, the coordinate moments give

$$
\Omega_d(\sqrt q\,x)=\sum_{k\ge0}\frac{(-q)^k x^{2k}}{2^k k!\prod_{i=0}^{k-1}(d+2i)} .
$$

The denominator for $d=25$ equals that for 23 times $(23+2k)/23$. The checker uses integer $200q$ and signed integer masses in units $1/H_0$, including the negative ball term. Through degree 900 it rounds down each coefficient in powers of $x/40$ at scale $2^{96}$. For each integer $u=0,\dots,39$, translate to $x=u+t$, $0\le t\le1$. The first 57 translated coefficients are rounded down by Horner evaluation with nonnegative multipliers. Each is a lower bound before the Taylor truncation error.

For clarity, let $G_{900}$ be the exact degree-900 Maclaurin polynomial. We approximate $G$ on this interval by the first 57 coefficients of $G_{900}(u+t)$. The absolute error before downward rounding is bounded by

$$
\left(1+A+\sum_q A_q\right)
\left(
\frac{(40R)^{901}}{901!\,(1-40R/902)}
+\frac{R^{57}}{57!}
\right)<10^{-10}.
$$

The first term bounds the omitted contributions to the first 57 translated coefficients, by the binomial theorem and $u+t\le40$. The second is Taylor's theorem for $G$ at $u$, since derivatives of order 57 of the cosine averages are bounded by $R^{57}$. Downward rounding can only decrease the polynomial on $0\le t\le1$. After subtracting at least $10^{-4}$ from the rounded constant, the verifier proves positivity by the Bernstein basis and exact bisection. This finishes the check on the entire real frequency range.

## How the weights were found

The search first imposed the pair totals and a finite number of angular matrix constraints with CVXPY and Clarabel. It used sampled Laguerre coordinates for the radial functional. With the short counts fixed, the class and angular parameters were adjusted and the pair totals made exact. A second linear program with SciPy and HiGHS replaced the finite Laguerre fit by a constant density outside radius $11/2$ and extra spherical masses on the $j/32$ grid. Frequency samples were refined at negative local minima before the final rational checks. Only the stored data and the exact inequalities above enter the proof.
