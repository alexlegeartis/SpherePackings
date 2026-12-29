# A variable vector at the pole of a weighted star

This proves the [unrestricted density bounds](BOUNDS.md) for 9–23 and
25–48 dimensions. The separate [Voronoi argument](EXTERIOR.md) covers 5–7.
Use squared distances in units of the squared minimum separation. A star is
a center together with all neighbors at squared distance $v<T$.

The [earlier vector construction](../weighted_stars_20261225/PROOF.md)
tested pairs at individual vertices. Urban's [cyclic test][cyclic] lets
the three vertices of a complete triangle cancel, with a [power weight and
a scalar shift][power]. Here we optimize the **whole vector** at the pole
inside that cyclic test. We also let a two-dimensional radial feature
interact with each spherical harmonic. Section 5 measures the effect of
the extra vector coordinates with all harmonic degrees allowed.

## 1. Two positive sums

At a fixed center let $x_i$ be the unit directions of the neighbors,
$t_{ij}=x_i\cdot x_j$, $q_i=v_i^{-k}$ and $r_i=1-q_i$ for an integer $k\ge0$.
Here $1<T=1/(2-2c)<2$. Then $t_{ij}\le c$ by separation, since
$(v+w-1)/(2\sqrt{vw})$ is increasing in both arguments on $[1,T]^2$.

Use the [spherical three-point test](../nested_counts_37_20261225/PROOF.md)
at threshold $c$. Write $P_j^{(n)}$ for the zonal polynomial normalized at
one, and $Y_j(t)$ for the column of ordinary Gegenbauer polynomials of
parameter $(n-2)/2+j$ up to degree $d-j$. With $i$ the pole, the feature
vectors $V_{ij}$ for $j\ne i$ have Gram entries, at $u=t_{ij},v=t_{il},t=t_{jl}$,

$$
 b+\sum_{a=0}^d z^{a/2}P_a^{(n-1)}((t-uv)/\sqrt z)
 Y_a(u)^T G_a Y_a(v),\qquad z=(1-u^2)(1-v^2).
$$

Positivity follows from the addition theorem on the orthogonal sphere,
with polynomial continuation at zero projection. The pinned C11 checker
verifies the positive Gram blocks and the nonpositive sum over the three
poles of any three distinct directions in this domain. Only $b=b_{11}>0$
and $G_a$ enter those claims. The other scalar entries and the auxiliary
coefficients supplied to that checker serve its separate count test,
whose endpoint is unused. The squared length of $V_{ij}$ is

$$
 D(t_{ij})=b+\sum_a (1-t_{ij}^2)^a Y_a(t_{ij})^T G_a Y_a(t_{ij}).
$$

A coordinate list $u=(e,y)$ represents the vector
$(e/\sqrt b,G_0^{1/2}y,0,\ldots)$. Denote its inner product with another
such vector by $\langle u,u'\rangle_b=ee'/b+y^TG_0y'$ and its cross
term with a neighbor by $C_u(t)=e+y^TG_0Y_0(t)$. Take $u$ from **root**,
$v_0$ from **zero** (default $u$), and $d_0=u-v_0$. With $\beta>0$ the
first nonnegative sum is

$$
 \sum_i q_i\left\|\frac{u-r_i d_0}{\sqrt\beta}
       +\sqrt\beta\sum_{j\ne i}q_j V_{ij}\right\|^2.
$$

The terms with three distinct directions sum to at most zero because
$q_i q_j q_l$ is symmetric. Dropping them increases the expression.

For each degree $j\ge0$ take a positive semidefinite matrix
$\left(\begin{smallmatrix}a_j&s_j\\ s_j&z_j\end{smallmatrix}\right)$
with $a_0=1$. Let $A,S,Z$ be the three expansions in $P_j^{(n)}$
with these coefficients. The **odd** terms add nonnegative multiples
of odd powers to $A$, which are positive semidefinite by tensor powers.
Absent **slope** and **square** columns are zero. The second sum satisfies

$$
 \sum_{i,j}q_i q_j[A(t_{ij})-(r_i+r_j)S(t_{ij})+r_i r_j Z(t_{ij})]
 \ \ge\ W^2,\qquad W=\sum_i q_i(1-r_i s_0).
$$

Indeed use the feature $(1,-r_i)$ tensored with each harmonic. Completing
the square in the constant block gives the stated lower bound. Here $s_0$
is the constant coefficient of $S$, unrelated to the radial scale below.

## 2. Diagonal cost and ordered pairs

Add the two sums. After averaging the two orientations, an ordered
off-diagonal term is $q_i q_j E(t_{ij},r_i,r_j)$ with

$$
\begin{aligned}
 p(t)&=A(t)+\beta D(t)+2C_u(t),\\
 f(t)&=\beta D(t)+2C_{d_0}(t)+2S(t),\\
 E(t,r,s)&=p(t)-(r+s)f(t)/2+rsZ(t).
\end{aligned}
$$

In particular the neighbor norm has factor $(q_i+q_j)/2$, from the
two terms $q_i q_j^2$ and $q_j q_i^2$. The diagonal at $i$ is

$$
 q_i\|u-r_i d_0\|_b^2/\beta
 + q_i^2\,[A(1)-2r_i S(1)+r_i^2Z(1)] .
$$

Choose a tangent mass $M>0$ and use $W^2\ge 2MW-M^2$. For a cost $a>0$
the resulting inequality at the center is

$$
 \sum_i w(v_i)\le a+\frac{a}{M^2}\sum_{i\ne j}q_i q_j E(t_{ij},r_i,r_j),
$$

where $w=0$ outside the star, and inside it

$$
\begin{aligned}
 w(v)&=\frac{a}{M^2} q[2M-N+r(H-rL+r^2Z(1))],\\
 N&=A(1)+\|u\|_b^2/\beta,\\
 H&=A(1)+2\langle u,d_0\rangle_b/\beta+2(S(1)-M s_0),\\
 L&=\|d_0\|_b^2/\beta+2S(1)+Z(1).
\end{aligned}
$$

## 3. Cancellation over triangles

For one cutoff, consider the three possible rooted pairs on a triangle
of centers, counting both orientations throughout. If some edge is
missing, a contributing pair has cosine at most $1/2$, by the same
monotonicity as in Section 1 with the subtracted squared length now $T$.
Let $R$ be the last knot of the packing profile, $P$ its short angular
polynomial, and $\theta=(1-R)/2-10^{-6}$. The checker proves

$$
 E(t,r,s)\le \kappa J(t),\qquad -1\le t\le 1/2,
$$

where $\kappa\ge0$ is **credit**. Here $J=-P$ below $\theta$, equals
the nonnegative **band** price on the indicated intervals, and is zero
elsewhere. Each band row gives its left endpoint in thousandths and
its price in millionths up to the next row. Both closed sides of each
jump are checked. Multi-affinity and symmetry reduce the test to
$(0,0),(0,h),(h,h)$ with $h=1-T^{-k}$. When $Z=0$ the middle value
is redundant. Section 4 covers the cost of $J$.

For a **complete** triangle all cosines lie in $[1-T/2,c]$. If $k=0$,
rescale the squared sides to $1,A,B$ in $[1,T]$. As in [Urban's
corner test][corners], check $T\le1.05$, $p''>0$ and $p''>4p'$ on
that cosine interval. One cosine is affine in $A$, and each other is
$x=(A+e)/(2\sqrt{AC})$ with $|e|\le0.05$, $1\le C\le1.05$. Hence

$$
 0<-x''/(x')^2=2\sqrt{AC}(A-3e)/(A-e)^2<4 .
$$

Thus the sum is convex in each variable separately. Its maximum is at
a corner. The three tests are $3p(1/2)$,
$p(1-T/2)+2p(\sqrt T/2)$ and $p(c)+2p(1/(2\sqrt T))$.

For $k>0$ check $f\ge0$ and $f-2hZ\ge0$ there, making $E$ nonincreasing
in either deficit. Divide the cyclic sum by the positive product of the
three edge weights. The term opposite a side of length $a$ now has
factor $a^{2k}$. Scaling the shortest side to one removes a common
positive factor and decreases the deficits, so it suffices to check

$$
 \sum_{\rm cyc}a^{2k} E\left(\frac{b^2+c^2-a^2}{2bc},
                   1-b^{-2k},1-c^{-2k}\right)\le0
$$

for lengths $1,u,v$ with $1\le u\le v\le\sqrt T$. With $d$ the maximum
polynomial degree, [triangles.py](triangles.py) multiplies by
$2(uv)^{2k}(2uv)^d$ and a common positive integer denominator.
Use $u=1+R_*xy,\ v=1+R_*x$ with a dyadic $R_*>\sqrt T-1$ and
$x,y\in[0,1]$. After substituting $x=X/(1+X)$ and similarly for $y$,
clear denominators and check **every integer coefficient** is negative.
In 10D the $X$ range is split at one by $X=t/(1+t)$ and $X=1+t$ for
$t\ge0$. Boundary points follow by continuity. This extends the
[power triangle transform][power] to include the term $rsZ$.

## 4. Paying for the pairs and bounding density

Use the [two-shell](../two_shells_20261225/PROOF.md) and
[contact-layer](../contact_layers_20261225/) kernel with
$g(v)=\exp(-\phi(v-1))$ on $[1,1+R]$ and zero beyond. The profile is
convex, piecewise affine and nondecreasing. Put $B=P(1)$. Write
$P,L,O$ for **gegenbauer**, **between**, **long** in the normalized
angular basis. For two nonzero vectors the rooted kernel value is

$$
 \frac{V}{B^2}g(v)g(w)\times
 \begin{cases}P(t)&\text{both short},\\
 L(t)&\text{one short},\\
 O(t)&\text{both long}.\end{cases}
$$

With one vector zero the value is $-\alpha U g(v)/B$, with both zero
it is $C$. Here $\alpha=1$ on the short shell and is the constant
coefficient of $L$ on the long shell. This is positive semidefinite by
the checked two-by-two angular blocks, $P_0=1$ (constant coefficient)
and $U^2\le CV$ for the three positive **moments**. In the constant
block choose the origin vector along the short component with the
required inner product, adding an orthogonal component to reach norm
squared $C$. The earlier triangle routines recheck that the sum over
vertices is nonpositive on all triangles.

Every cutoff is strictly inside the short shell. Whenever $J>0$ and a
pair contributes, the opposite squared length $d=v+w-2t\sqrt{vw}$ is
at least $2(1-t)$, above **all** star cutoffs. Only that vertex can
contribute to any star. Below $\theta$ even $d>1+R$, so the normalized
kernel sum after removing $Vg(v)g(w)/B^2$ is just $P(t)$.

For an additional band $[a,b]$ in 10–12D the checker uses [Urban's
mixed-shell estimate][joint] with a piecewise constant price. If $d$
is still in support it lies in the long shell. The normalized sum is
$P(t)+J_1(v,w)+J_1(w,v)$, where

$$
 J_1(v,w)=e^{\phi(w-1)-\phi(d-1)}L(x),\qquad
 x=(\sqrt v-t\sqrt w)/\sqrt d .
$$

The checked bounds $0.115\le a<b\le0.164$, $R<0.886$ and
$R-(1-2b)\le0.165$ imply both partial derivatives of $d$ exceed $0.77$,
so $0.77(v+w-2)\le0.165$. This gives $v,w<1.22$, $0.59<x<0.77$,
$\partial_v x<0.29$ and $\partial_w x<0$. There $L>0$, $0<L'<32L$,
and the profile slopes below $0.22$ and above $1-2b$ are respectively
below 9 and above 14. Both log derivatives of $J_1$ are negative,
so $v=w=1$ suffices. For each of 1024 subintervals $[l,u]$ **per step**
the checker bounds the sum from above by

$$
 P(l)+2e^{-\phi(1-2u)}L(\sqrt{(1-l)/2})<-\text{price}
$$

using $P'<0$. This also covers $d$ outside the support.

Convexity of $\phi(v-1)-k\log v$ bounds $q/g(v)$ on each star by its
endpoint maximum. The single test

$$
 \sum_{\rm stars} a\kappa(B/M)^2\max(1,e^{\phi(T-1)}T^{-k})^2<V
$$

therefore covers all simultaneous charges. The remaining triangles
retain their original signs. Both orientations are counted for each
kernel term and for each star term.

Finally take the [normalized Laguerre pair](../compact_profiles_20261212/PROOF.md)
$e^{-s/2}A_*(s),e^{-s/2}F_*(s)$ with $s=2\pi |x|^2=\sigma v$,
where $\sigma$ is **s0** in the witness. The checker verifies $F_*>0$
on the positive ray and, for $v\ge1$,

$$
 e^{-s/2}A_*(s)\le (2\alpha U-\delta V g(v))g(v)/B+\sum w(v),
$$

where $\delta=1$ on the short shell and $O(1)/B$ on the long shell.
It uses Arb enclosures with derivatives on closed segments on both sides
of jumps and certified root isolation on the two infinite rays.

On a periodic packing of number density $\rho$, the mean displacement sum
is at least $\rho F_*(0)$ by Poisson summation. Add the nonnegative
rooted kernel sums including the origin. The radial inequality, Section 2
and the cancellations above give an upper bound $A_*(0)+C+\sum a$.
Enlarge a period if necessary before grouping finite-range triples.
Repeating large boxes with a guard strip extends the result to arbitrary
packings. Multiplying by the volume of a ball of radius
$\sqrt{\sigma/(8\pi)}$ yields

$$
 \Delta_n\le \frac{(\sigma/8)^{n/2}}{\Gamma(1+n/2)}
 \frac{A_*(0)+C+\sum a}{F_*(0)} .
$$

## 5. An all-degree comparison in 26D

Fix each of the three 26D matrix inputs, its angular polynomial $P$,
threshold and maximum credit $\kappa$. Here $k=0$ and there are no bands.
Restrict the pole to $u=(e,\lambda Y_0(1))$, allowing arbitrary real
$e,\lambda$, any $\beta>0$ and an arbitrary nonnegative harmonic
expansion above degree zero. We lower-bound $N$ even if we drop **all**
complete-triangle tests and retain just $p+\kappa P\,{\bf1}_{t<\theta}\le0$
on $[-1,1/2]$. This relaxation covers any smaller credit as $P<0$ there.

For each star take the positive discrete measure $\mu$ in
[control26.json](control26.json) and write $\mu(F)=\int F\,d\mu$,
$m=\mu(1)$ and $H(t)=Y_0(1)^TG_0Y_0(t)$. The [exact check](control.py)
proves

$$
 1+\mu(P_j^{(26)})>0\quad(j\ge1),\qquad
 \mu(D)> b m^2+\mu(H)^2/H(1).
$$

Add the integral of the necessary inequality to $N$. The harmonic
terms have nonnegative coefficients. Completing squares in $e$ and
$\lambda$ leaves a nonnegative multiple of $\beta$ by the second test.
Consequently

$$
 N\ge 1+m+\kappa\,\mu(P\,{\bf1}_{t<\theta}).
$$

Degrees 1 to 107 use the exact recurrence. For all $j\ge108$ use
$P_j^{(n)}(t)=\mathbb E[(t+i\sqrt{1-t^2}X)^j]$, with $X$ a coordinate
of a uniform point of $S^{n-2}$. Indeed average the homogeneous powers
of the linear forms with complex null vector $e_1+i\omega$ over unit
$\omega\perp e_1$. They are harmonic, zonal after averaging and equal
one at $e_1$. The modulus of the base is at most one. Bound the absolute
value by $\mathbb E[(t^2+(1-t^2)X^2)^{54}]$. Its integral against $\mu$
is strictly below one by the rational moments
$\mathbb E X^{2l}=\prod_{i=1}^l(2i-1)/(n+2i-3)$.
The argument also allows absolutely summable harmonic expansions.

| Star in file order | Scalar lower bound, rounded down | Vector cost, rounded up | Certified reduction exceeding |
| ---: | ---: | ---: | ---: |
| 1 | 376520.0816 | 373577.9656 | 0.781% |
| 2 | 370439.8175 | 367313.6463 | 0.843% |
| 3 | 388443.8096 | 383255.1474 | 1.335% |

These compare local diagonal costs for fixed data. The decrease of the
final 26D density upper bound from the better previous endpoint is
0.081104% rounded down. The comparison imposes no limit on methods
that change the matrices, the credits or the form of the triangle test.

[cyclic]: https://github.com/JUrban/sp2/blob/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/sprint/a09/README.md
[power]: https://github.com/JUrban/sp2/blob/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/sprint/a19/bv3/README.md
[corners]: https://github.com/JUrban/sp2/blob/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/sprint/a06/bv3/README.md
[joint]: https://github.com/JUrban/sp2/blob/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/sprint/a02/bv3/JOINT.md
