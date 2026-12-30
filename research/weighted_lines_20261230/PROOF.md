# Density bounds from matrix coefficients of spherical harmonics

Each row of [results.csv](results.csv) claims a strict upper bound on the
occupied volume fraction in its stated scope. The argument for the rows
marked **harmonics** is given below. The **joint classes** rows use a
separate lattice theorem, recalled in the final section. The two arguments
use the same Fourier normalization.

## Averaging the pair sum

Let the minimum distance be $r_0=\sqrt{s_0/(2\pi)}$. For a displacement
$x$ define $v=|x|^2/r_0^2$ and $s=s_0v$. Put $a=n/2$ and use the Laguerre
basis of parameter $a-1$ normalized to take value 1 at the origin. Write

$$
P(s)=\sum_i p_i L_i(s),\qquad H(s)=\sum_i(-1)^i p_i L_i(s).
$$

For the Fourier transform with phase $-2\pi i x\cdot y$, the function
$f(x)=e^{-s/2}P(s)$ transforms into $e^{-\pi|y|^2}H(2\pi|y|^2)$.
This follows from the [Laguerre generating function](../compact_profiles_20261212/PROOF.md).
All the proofs check $H\ge 0$ on $[0,\infty)$ and $H(0)>0$.

Consider a periodic packing with $M$ centers $u_i$ per period lattice
$\Lambda$ of covolume $V$. Put $\rho=M/V$. Averaging over the choice of a
root $u_i$, Poisson summation gives

$$
\frac1M\sum_{i,j=1}^M\sum_{w\in\Lambda}f(w+u_j-u_i)
=\frac1{MV}\sum_{\xi\in\Lambda^*}\widehat f(\xi)
\left|\sum_i e^{2\pi i u_i\cdot\xi}\right|^2
\ge \rho H(0).
$$

In the lattice case take $M=1$. If we bound the left hand side above by
$P(0)+C$, multiplication by the volume of a ball of radius $r_0/2$ yields

$$
\Delta_n\le \frac{(s_0/8)^a}{\Gamma(1+a)}\frac{P(0)+C}{H(0)}
$$

in the appropriate scope. An unrestricted periodic bound extends to all
packings. Arbitrarily large cubes of density approaching the upper density
can be repeated with a gap of width $r_0$ between copies. The relative
loss from boundaries tends to zero. Equivalently, one can partition large
balls into such cubes and discard the boundary layer first.

## One square for each root

The support consists of squared lengths $1\le v\le R$ with $1<R<2$.
Put $r(v)=(R-v)/(R-1)$ and $g(v)=(r(v)^{p_i})_i$ there, and put $g=0$
outside. The powers are strictly increasing positive integers.
For degree $j$, let $Z_j$ be the zonal polynomial of the unit sphere in
$\mathbb R^n$ normalized at 1. Its recurrence is

$$
 Z_0=1,\quad Z_1(t)=t,\quad
 (j+n-2)Z_{j+1}(t)=(2j+n-2)t Z_j(t)-j Z_{j-1}(t).
$$

The spherical harmonic addition theorem gives a Euclidean feature map
$Y_j$ on the sphere with inner products $Z_j$. In particular $Y_0=1$.
For unrestricted packings the matrices in the file correspond to
$j=0,1,\ldots$. For lattices the degrees are $j=0,2,4,\ldots$.
For a supported nonzero displacement define the vector

$$
 F(x)=\bigoplus_j v^{(j\bmod 2)/2}
        A_j^{1/2}g(v)\otimes Y_j(x/|x|).
$$

Its inner product with another such vector, for squared lengths $v,w$
and cosine $t$, is

$$
 K(v,w,t)=\sum_j (vw)^{(j\bmod 2)/2}\,
          Z_j(t)\,g(v)^T A_j g(w).
$$

The diagonal is $D(v)=K(v,v,1)$. Every matrix is checked to be symmetric
positive definite by exact leading principal minors. Other than requiring
positivity, this construction lets the dependence on the two lengths vary
independently for each degree. The extra length factor for odd degrees
makes every triangle test rational.

Let $\lambda$ be the positive mass in the file and $y$ its origin column.
Take $u$ supported in degree zero with coordinate
$\lambda^{-1/2}A_0^{-1/2}y$. Thus $\|u\|^2=y^TA_0^{-1}y/\lambda=C$.
At each root add the nonnegative square

$$
 \left\|u+2\sqrt\lambda\sum_x F(x)\right\|^2 .
$$

In the unrestricted case sum over all supported displacements from the
root. In a lattice use one representative of each opposite pair. Even
degrees make that choice immaterial. Let $b=1$ in the first case and
$b=2$ in the second. Exactly $b$ copies of $f$ in the pair sum correspond
to each representative. The diagonal terms are paid for by checking

$$
 b f(x)+4y^Tg(v)+4\lambda D(v)\le 0
 \quad(1\le v\le R),\qquad f(x)\le 0\quad(v\ge R).
$$

The remaining terms are $8\lambda K$ per unordered pair at the root.

## Counting the cross terms

For unrestricted packings, if the third squared side of the triangle
is at least $R$, the check is $K\le0$ for

$$
 -1\le t\le (v+w-R)/(2\sqrt{vw}).
$$

If all sides are supported, sum the three contributions over choices
of the vertex. They occur with identical weights in the average over
roots, including triangles meeting neighboring period cells. More
precisely, translations by the period lattice act freely on finite
triangles, and each orbit contributes one rooted term at each vertex.
We check for every $v,w,h\in[1,R]$ that

$$
 \sum_{\rm cyc} K\left(v,w,\frac{v+w-h}{2\sqrt{vw}}\right)\le 0 .
$$

In a lattice, use signs so $t\ge0$. At most one of $x+y,x-y$ is supported,
since their squared lengths sum to $2(v+w)\ge4$. If neither is supported
we need only the nonnegative part of the preceding cosine interval.
Otherwise the shorter choice supplies a third line. The three lines are
distinct, and any pair among them has the remaining line as its unique
supported completion. Indeed all three angles are acute since $R<2$.
Thus the completed pairs partition into triples and the same cyclic
inequality suffices. Distinct supported collinear vectors cannot give
distinct lines in a lattice of minimum distance $r_0$.

After summation the only remaining terms are $P(0)+C$. In the unrestricted
case this step is a bound on the average over roots. A single rooted sum
need not satisfy it.

## Polynomial proof on the entire domain

The [verifier](harmonic.py) divides out the common positive taper in the
interior and proves the resulting inequality on the closed cube.
At the boundary the original inequality follows by continuity.
For sorted sides define

$$
 r(v)=x,\qquad r(w)=xy,\qquad r(h)=xyz,\qquad 0\le x,y,z\le1.
$$

Put $p=p_0$. After factoring out $r(v)^p r(w)^p$, each radial exponent
becomes $p_i-p$. The three multipliers on pairs $(v,w),(v,h),(w,h)$
are respectively $1,z^p,(yz)^p$. The cosine squares have common
denominator $4vwh$. For the first pair the numerator is $h(v+w-h)^2$.
For an odd power the one extra factor is $\sqrt{vw}\,t=(v+w-h)/2$.

For a pair without a supported completion the nonnegative cosine is
$z(v+w-R)/(2\sqrt{vw})$. Its square has denominator $4vw$. In the
unrestricted case the interval of negative cosines is tested separately.
Use $t=-z$ and independent length coordinates

$$
 \sqrt v=1+(U-1)x,\qquad \sqrt w=1+(U-1)y,
 \qquad U=\frac{\lfloor 10^7\sqrt R\rfloor+1}{10^7}.
$$

The verifier obtains $U$ by integer square root and checks $U^2\ge R$.
This parametrization covers a slightly larger length box, even when
$R$ is a rational square. Only the polynomial after removal of the taper
is tested on the extension.

Clearing positive denominators gives an integer polynomial for a positive
multiple of the **negative** of the required sum. Convert to tensor
Bernstein coefficients. In one variable of degree $d$, the coefficient
of $t^j$ in $(1+t)^d P(t/(1+t))$ is $\binom{d}{j}$ times Bernstein
coefficient $j$. Reversing the input coefficients, shifting by one and
reversing back implements this identity. The verifier multiplies all
coefficients by a common positive integer in each coordinate.

Subdivision at one half uses de Casteljau averaging rounded down.
By induction, each stored number is a lower bound for its control
coefficient at a common scale. Nonnegative lower bounds prove the
inequality by the Bernstein convex hull property. For speed, initial
controls can be shifted right by a single common number of bits.
Their absolute values are at most $2^{59}$, so sums and second
differences fit signed 64-bit arithmetic. Unresolved cells cause a
restart from the original integer controls. Any remaining failure
stops verification. The second differences only choose a split axis.

For the Fourier and physical rays we reuse the [half-line check](../natural_upper_20261230/compact.py).
The [finite-interval test](../compact_profiles_20261212/verify.py)
uses Arb ball arithmetic with 896 bits of precision and recursively
bounds the function and its derivative. The density is rounded strictly
upwards and compared to that rational endpoint using interval arithmetic.

## Joint classes in the lattice problem

These files use the [joint class theorem](../cyclic_lattice_20261229/joint_classes/PROOF.md).
The global even harmonic form on short lines is combined with two
additional forms within each nonzero class modulo $2L$. They retain
both lengths and the second harmonic of the angle between output lines.
The identity $|x+y|^2+|x-y|^2=2(|x|^2+|y|^2)$ couples the constraints
on short triangles to those with two long outputs.

The new searches enlarge the Chebyshev bases of the global forms.
All frozen files use five short and five long class features and taper
power four. We minimize the two constant entries on the integer grid
by the Schur complement. For a fixed column $v$ and strictly positive
lower block $A$, the least integer making the full matrix positive
definite is $1+\lfloor v^TA^{-1}v\rfloor$.

The [joint verifier](../cyclic_lattice_20261229/joint_classes/verify_joint.py)
reconstructs the forms, checks the scalar inequalities, the rays, all
long pairs and the cyclic sum. It includes a rigorous bound on the
omitted terms of each local radial approximation. We can increase the
truncation order to reduce this error while keeping the same inequality.
In its notation the numerator in the Fourier quotient is
$P(0)+\epsilon+h/2+g/(2(2^n-1))$, using the common integer scaling
of the witness. The [replay](verify.py) independently evaluates this
quotient and checks the strict decimal endpoint.

For the rows here the local approximation degree is 20 from 26D
upwards and 14 below. The default for earlier proofs remains 14.
After all tensor additions the joint verifier can convert a control
array to signed 64-bit integers if every entry has magnitude at most
$2^{61}$. Subsequent operations on this array are maxima and the
upper average $\lfloor (a+b+1)/2\rfloor$. The bound on magnitude
is preserved and intermediate magnitudes are at most $2^{62}+1$.
All other arrays keep arbitrary precision.
