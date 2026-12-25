# A weighted inequality for near neighbors

We use a four-point constraint in a proof of **unrestricted occupied density**.
A star consists of a packing center and the neighbors within a given radius.
Three directions in this star can involve four distinct packing centers.
The new inequality uses each neighbor's distance in its role as pole. It can
also charge an angular error to the existing three-point packing kernel.
All costs and coefficients in the files are rationals.

## 1. The part of the triangle inequality we use

Use squared distances $v$ in units of squared minimum separation. The
[compact profile](../compact_profiles_20261212/PROOF.md),
[two-shell extension](../two_shells_20261225/PROOF.md) and
[separate outer blocks](../contact_layers_20261225/) provide the following inputs.

* A positive semidefinite rooted kernel $K$ has $K(0,0)=C>0$ and vanishes
  if either argument has squared length above $1+R$. Its sum over the
  three vertices of every triangle of distinct packing centers is nonpositive.
* For two nonzero displacements in the inner shell with squared lengths
  $u,v$ and direction cosine $t$, the kernel is
  $C h(u) h(v) Q(t)/B^2$, where $B=Q(1)$, $Q<0$ on $[-1,1/2]$ and $h$
  is positive and nonincreasing up to the cutoff. The verifier rechecks
  the Gram matrices, profile, angular signs and triangle inequalities.
* Define $g(v)=-(2K(0,x)+K(x,x))/C$ at squared length $v$. In the inner
  shell this is $h(v)(2-h(v))/B$. In the outer shell it is
  $h(v)(2a-dh(v))/B$ with the coefficients from the same proof. Beyond
  the support $g=0$.

Put $\theta=(1-R)/2-10^{-6}$. If $t\le\theta$ and $u,v\ge1$, the
opposite squared length satisfies

$$
u+v-2\sqrt{uv}\,t
=(\sqrt u-\sqrt v)^2+2\sqrt{uv}(1-t)
\ge 2(1-\theta)>1+R.
$$

Thus **only the term at this vertex can survive**. For a star with squared
cutoff $\tau$ strictly inside the inner shell, each such ordered pair of
neighbors earns at least $C h(\tau)^2(-Q(t))/B^2$ of negative contribution.
We will use the same negative term for several stars only subject to the
combined budget in Section 4.

## 2. Pole vectors that depend on distance

Fix a packing center. Its $N$ neighbors at squared radii $1\le v_i<\tau$
have distinct directions $x_i$ with inner products at most
$c=1-1/(2\tau)$, where $1<\tau<2$. Put $l_i=(\tau-v_i)/(\tau-1)$.
For $u,v\in[1,\tau]$, the derivative in $u$ of $(u+v-1)/(2\sqrt{uv})$
is $(u-v+1)/(4u^{3/2}\sqrt v)\ge (2-\tau)/(4\tau^2)$. The analogous
bound holds in $v$. The separation condition therefore gives

$$
t_{ij}=\langle x_i,x_j\rangle
\le c-\delta(l_i+l_j)/2,\qquad
\delta=(\tau-1)(2-\tau)/(2\tau^2).
$$

We use the [Bachoc–Vallentin matrices and triple test](../nested_counts_37_20261225/PROOF.md#1-spherical-certificates)
from each linked spherical input. Write $b=b_{11}>0$ and let $G_k$ be its
positive definite matrices. Write $Y_k(t)$ for the ordinary Gegenbauer column
of parameter $(n-2)/2+k$ through degree $d_{\rm bv}-k$. With $i$ as pole,
the features of neighbors $j\ne i$ have Gram kernel

$$
b+W(u,v,t)=b+\sum_k z^{k/2} P_k^{(n-1)}((t-uv)/\sqrt z)
Y_k(u)^T G_k Y_k(v),
\qquad z=(1-u^2)(1-v^2).
$$

Here $u=t_{ij}, v=t_{ik'}, t=t_{jk'}$, and $P_k^{(m)}$ denotes the
dimension-$m$ Gegenbauer polynomial normalized at one. The addition theorem
on the directions perpendicular to $x_i$ proves positivity. At a zero
projection use polynomial continuation. The constant feature is $\sqrt b$
and the $k=0$ block is $G_0^{1/2}Y_0(u)$. The squared norm at $u$ is

$$
D(u)=b+\sum_k(1-u^2)^kY_k(u)^TG_kY_k(u).
$$

The unmodified C11 checker verifies the matrices and that the sum of
$b+W$ over the three poles is nonpositive for distinct directions. We
use no count from its scalar endpoint.

Choose $\beta>0$ and multiply all the neighbor features above by
$\sqrt\beta$. Give the pole its own vector with components

$$
\frac{1}{\sqrt\beta}
\left(\frac{e(l_i)}{\sqrt b},G_0^{1/2}p(l_i),0,\ldots,0\right).
$$

Both $e,p$ interpolate linearly between the two supplied poles, outer at
$l=0$ and inner at $l=1$. Thus the cross term between the pole and a
neighbor is $e(l_i)+p(l_i)^TG_0Y_0(t_{ij})$. Also use a new positive
semidefinite angular polynomial $A(t)=\sum_{j\ge1}a_j P_j^{(n)}(t)$,
$a_j\ge0$.

## 3. From the spherical sum to a weighted count

For each pole take the squared norm of its vector plus all its neighbor
vectors. Add these $N$ squared norms and $\sum_{i,j} A(t_{ij})$.
The result is nonnegative. The terms with three distinct directions
sum to a nonpositive number by the triple test. The diagonal terms are
$M(l_i)-1$ and the ordered pairs with distinct indices contribute,
after averaging the two orientations, $E((l_i+l_j)/2,t_{ij})-1$, where

$$
\begin{aligned}
M(l)&=1+A(1)+\big(e(l)^2/b+p(l)^TG_0p(l)\big)/\beta,\\
E(l,t)&=1+A(t)+\beta D(t)+2\big(e(l)+p(l)^TG_0Y_0(t)\big).
\end{aligned}
$$

This averaging uses the affinity in $l$. In particular the diagonal
neighbor norm $\beta D$ enters **once** per ordered pair. For $\kappa\ge0$
the verifier proves

$$
E(l,t)\le \kappa(-Q(t))\,{\bf1}_{t\le\theta}
\quad(0\le l\le1,\ -1\le t\le c-\delta l).
$$

It checks both endpoint polynomials with $\kappa Q$ added on $[-1,\theta]$,
the outer polynomial on $[\theta,c]$, the inner polynomial on
$[\theta,c-\delta]$, and $E((c-t)/\delta,t)$ on $[c-\delta,c]$.
For fixed $t$ these cover the extremes of the allowed $l$ interval.
The five checks use rational polynomials and outward-rounded ball
arithmetic on closed subintervals. No sampling assumption enters.

Let $J$ sum $-Q(t_{ij})$ over ordered pairs of distinct neighbors with
$t_{ij}\le\theta$. Then

$$
N^2 \le \sum_i M(l_i)+\kappa J
\le \sum_i [(1-l_i)M(0)+l_i M(1)]+\kappa J.
$$

The second inequality uses convexity of squared norm. For any scale
$L>0$ use $N^2\ge 2LN-L^2$. This yields

$$
\sum_i w(v_i)\le 1+\gamma J,\qquad
w(v_i)=\frac{2L-(1-l_i)M(0)-l_iM(1)}{L^2},
\qquad \gamma=\frac{\kappa}{L^2}.
$$

We extend $w$ by zero from $\tau$ onwards. The verifier rounds the two
endpoint weights down and $\gamma$ up. The bound is a **joint inequality**
with the angle sum on the right. In particular $1/w(1)$ is not asserted
as a standalone bound for the number of neighbors.

## 4. Density and total cost

Use the [normalized Laguerre basis and Fourier convention](../compact_profiles_20261212/PROOF.md#1-functions-and-normalization)
with $s=2\pi |x|^2=s_0 v$. Write $f(x)=e^{-s/2}P(s)$ and use alternating
Laguerre signs to form its Fourier polynomial $H$. For stars $r$ with
nonnegative costs $D_r$ the two crucial tests are

$$
f(x)\le Cg(v)+\sum_r D_r w_r(v)\quad(v\ge1),
\qquad
\sum_r \frac{D_r\gamma_r}{h(\tau_r)^2}<\frac C{B^2}.
$$

For each ordered pair in a star, $h(u)h(v)\ge h(\tau_r)^2$.
The second test therefore charges at most the available negative term
in Section 1, even if every star uses that pair. The two orientations
of an unordered pair occur twice in both the kernel and the star sum.
Other triples keep their original nonpositive cyclic sum.

On a periodic packing of number density $\rho$ at minimum separation
$\sqrt{s_0/(2\pi)}$, Poisson summation and $H>0$ give a mean displacement
sum of $f$ at least $\rho H(0)$. Add the nonnegative rooted kernel sums,
including the origin. The two tests and Section 3 leave an upper bound
of $P(0)+C+\sum_r D_r$. Only finitely many nonzero kernel terms occur
per period. By the [usual periodization with a guard strip](../compact_profiles_20261212/PROOF.md#4-summation),
arbitrary packings satisfy

$$
\Delta_n\le \frac{(s_0/8)^{n/2}}{\Gamma(1+n/2)}
\frac{P(0)+C+\sum_r D_r}{H(0)} .
$$

For center density divide this by $\pi^{n/2}/\Gamma(1+n/2)$. The verifier
checks each radial segment and both limits at every jump by interval
subdivision with derivatives. Certified root isolation proves the signs
of $H$ on $[0,\infty)$ and $-P$ on $[s_0(1+R),\infty)$. It then checks
the strict decimal endpoints in both normalizations.

## 5. How much can the same input do with scalar counts alone?

Fix $n=37$ or $44$, the same angular kernel, $s_0$, cap thresholds and
the integer upper bounds $M_r$ printed by the spherical checks. In 37D
these are exactly the [ten previous counts](../contact_layers_20261225/results.json).
Consider **all** radial polynomials through degree 135 with these inputs,
including free nonnegative costs $C,D_r$. Normalize $H(0)=1$ and replace
Section 4's right hand side by

$$
Cg(v)+\sum_r (D_r/M_r){\bf1}_{v<\tau_r}.
$$

Let $x$ consist of the 136 Laguerre coefficients and the costs. Thus the
objective before the volume factor is $p^Tx$ for $p$ all ones, and
$e^Tx=1$ for $e$ alternating in the first 136 entries and zero thereafter.
Each positive node $t$ imposes the necessary inequality

$$
r_t^Tx=P(t)-e^{t/2}\left[Cg(t/s_0)+
\sum_{t<s_0\tau_r}D_r/M_r\right]\le0 .
$$

For negative $t$ use $r_t^Tx=-H(-t)\le0$. In 44D also include the row
$-D_6\le0$. This gives 146 rows in [37D](nodes37.json) and 142 rows in
[44D](nodes44.json). The [dual replay](dual.py) solves the square system

$$
p+\sum_t y_t r_t=\lambda e
$$

by a verified 768-bit Arb linear solve and proves every $y_t>0$. Hence
$p^Tx\ge\lambda$. After multiplying by the volume factor, the following
strict comparisons hold for the objective of this fixed scalar program.

| Dimension | Scalar program must exceed | Weighted certificate is below | Decrease exceeding |
| ---: | ---: | ---: | ---: |
| 37 | 0.00002058388288234 | 0.000020565830858465 | 0.087699% |
| 44 | 0.0000018081277320523 | 0.0000017987593325276 | 0.518127% |

The 37D scalar limit allows less than 0.000033% improvement over
0.000020583889674533, even with the degree raised from 121 to 135.
These are limits on a proof method. They say nothing about the
achievable density of a packing or about scalar programs with different
thresholds, counts, angular kernels, scales or higher degrees.
