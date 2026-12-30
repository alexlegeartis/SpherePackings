# Density bounds by short lines and compact kernels

The claims are the **strict** upper bounds on occupied volume fraction in
[results.csv](results.csv). Each claim uses only the witness in its own row
and the dependencies identified below. Previously known numerical bounds
enter only the comparison. In particular a lattice certificate does not rely
on an upper bound for a neighboring dimension, a dual gap, or integrality.

## Fourier normalization

Take the Fourier transform with phase $-2\pi i x\cdot y$. Put $a=n/2$ and
choose minimum distance $r_0=\sqrt{s_0/(2\pi)}$. For a displacement $x$ write
$v=|x|^2/r_0^2$, $s=s_0v$. Normalize the Laguerre polynomials of parameter
$a-1$ to have value one at zero. With the rational coefficients of a compact
certificate, set

$$
 P(s)=\sum_j p_j L_j(s),\qquad H(s)=\sum_j(-1)^j p_j L_j(s).
$$

The transform of $f(x)=P(s)e^{-s/2}$ is $H(s)e^{-s/2}$ in the frequency
variable. This follows by the Laguerre generating function, as in the
[compact profile argument](../compact_profiles_20261212/PROOF.md).
If $H\ge0$, Poisson summation on a lattice of point density $\rho$ gives
$\rho H(0)\le\sum_{x\in L} f(x)$. An upper bound of $P(0)+C+D$ on the sum
therefore gives

$$
 \Delta \le \frac{(s_0/8)^a}{\Gamma(1+a)}
               \frac{P(0)+C+D}{H(0)} .
$$

All compact witnesses have $H(0)>0$, $P(0)>0$ and $C>0$. We round the
last expression strictly upwards. General 5–7D and the joint class
certificates use their previously established normalizations below.

## One even polynomial for a lattice

This argument applies in 45D, 46D and every dimension from 49 through 96.
It specializes the [cyclic lattice inequality](../cyclic_lattice_20261229/PROOF.md).
Measure squared lengths in minimum-distance units. Identify opposite
vectors, using one representative of each pair. The support is
$1\le v\le B=1+R<2$. The only angular data are

$$
 Q(t)=\sum_j c_j C_j^{(n)}(t),\quad c_0=1,\quad c_j\ge0,\quad
 c_{2j+1}=0,\quad b=Q(1).
$$

Here the zonal harmonics on the unit sphere have value one at 1.
The addition theorem supplies a feature vector $Y$ with inner product
$Q$ and constant coordinate 1. Evenness makes $Y$ independent of
the choice of sign. Write $e$ for the unit vector of its constant
coordinate. Let $h(v)=t_0\exp(-\phi(v-1))$ on the support and zero outside,
where $t_0>0$ is the amplitude and $\phi$ is convex, nondecreasing and
piecewise affine with $\phi(0)=0$.

Add the following nonnegative square to the Poisson sum,

$$
 C\left\|e-b^{-1}\sum_{\{\pm x\}} h(v_x)Y(x/|x|)\right\|^2 .
$$

Besides the constant $C$, each line now contributes
$2f(x)-C(2h-h^2)/b$. The verifier checks

$$
 f(x)\le C\frac{2h(v)-h(v)^2}{2b}\qquad(v\ge1).
$$

The factor 2 in the denominator records the two vectors in a line.
The cross terms are positive multiples of
$h(v_x)h(v_y)Q(|\cos\angle(x,y)|)$, with the same multiplier for all pairs.

### Why pairs can be grouped into triangles

Choose signs with $x\cdot y\ge0$. At most one of $x-y,x+y$ can be in
the support, since their squared lengths sum to $2(v_x+v_y)\ge4$.
If neither is supported, the smaller squared length exceeds both
$v_x,v_y$, hence $|\cos\angle(x,y)|\le 1/2$. This term is nonpositive
by the sign test for $Q$ on $[0,1/2]$.

Otherwise the shorter output completes a triangle of three distinct
lines. Each other pair has the remaining line as its unique supported
output, by the same parallelogram identity. Consequently the completed
pairs partition into triples. All angles of such triangles are acute
because all squared sides lie in $[1,2)$. Their cosines are the absolute
cosines used by the even kernel.

Order the squared sides as $T,TU,TW$, where $T\ge1$, $U=1+x$, $W=1+z$,
$0\le x\le z\le R$. In order of increasing cosine put

$$
 u=\frac{1+x-z}{2\sqrt U},\quad
 v=\frac{1+z-x}{2\sqrt W},\quad
 w=\frac{1+x+z}{2\sqrt{UW}}.
$$

Divide the three terms by $h(T)h(TU)$. At $T=1$ the required inequality is

$$
 Q(u)+e^{\phi(x)-\phi(z)}Q(v)+e^{-\phi(z)}Q(w)\le0 .
$$

The verifier covers this entire closed triangle. For larger $T$, the last
two multipliers $A=h(TW)/h(TU)$ and $B'=h(TW)/h(T)$ and their ratio
$B'/A$ are nonincreasing by convexity and monotonicity of $\phi$.
The first term is nonpositive. If both later terms are nonpositive the
test is immediate. If both are nonnegative the largest sum is at 1.
In the mixed case the sum of those terms is $A[Q(v)+(B'/A)Q(w)]$ with
$Q(w)>0$, bounded above by its positive part at 1. The reverse mixed case
is ruled out by $Q\le0$ on $[0,1/2]$ and $Q'\ge0$ on $[1/2,1]$.
This proves the upper bound with $D=0$.

## Several radial powers and a price for a class

In 37–44D and 47–48D let $1<R<\sqrt3$ be the **squared** cutoff, now
called radius in the witness. Set $g_i(v)=((R-v)/(R-1))^{p_i}$ on
$[1,R]$ and zero otherwise. Use the positive semidefinite matrices
$A_j$ from the witness, indexed by even degrees $2j$. Put $M=\sum_j A_j$.
The mass $\lambda>0$ and origin vector $y$ pay exactly
$C=y^T A_0^{-1}y/\lambda$. The angular kernels have inner products

$$
 K(x,x')=\sum_j g(v_x)^T A_j g(v_{x'}) C_{2j}^{(n)}(\cos\angle(x,x')).
$$

Take the squared norm of an origin vector plus twice the sum of line
features of $\lambda K$. In the constant component use the origin
$\lambda^{-1/2}A_0^{-1/2}y$. The cross terms with that origin give
$4y^Tg(v)$ per line. The diagonals give $4\lambda g(v)^TMg(v)$.
The pair grouping above applies verbatim using the cutoff $R$.
For uncompleted pairs of squared lengths $a,b$ the exact bound is
$4ab\cos^2\theta\le(a+b-R)^2$. For completed triples use the three
cosines given by the law of cosines. The verifier checks both signs
with the Bernstein routines in the pinned [Zubrilina archive](https://github.com/AstroNinja389/sphere-packings/tree/7b63ee2094b7489aea3da83349c547c8da4cb388/proofs).
These are the same two polynomial tests used by the
[November refits](../../verifications/lattice/joint_fourier_plane_20261122/README.md).
The conversion to the archive's notation uses unit coefficients and
multiplies the matrices by the square of the number of blocks to cancel
its normalization.

### A one-parameter family of counts

There are $N=2^n-1$ nonzero classes modulo $2L$. Two different lines
in a class have both half-sums in the lattice, with squared length
at least one. Thus $a+b\ge4$ and $2\sqrt{ab}|\cos\theta|\le a+b-4$.
The zero class has no nonzero vector below four.

Fix $0<h<1$ and $\beta=h/(2+h)$ with $n\beta^2<1$. Inside one class,
lines in $[2,2+h)$ have pairwise absolute cosines at most $\beta$,
by maximizing $(a+b-4)/(2\sqrt{ab})$ over this square.
If there are $m$ such lines their unit Gram matrix has rank at most
$n$. Squaring its trace yields $m^2\le n[m+m(m-1)\beta^2]$. It follows that

$$
 M_h=\left\lfloor n\frac{1-\beta^2}{1-n\beta^2}\right\rfloor,\qquad
 w_h(v)=\mathbf1_{[1,2-h)}(v)+\frac{\mathbf1_{[2,2+h)}(v)}{M_h}
$$

give a weight of at most one per class. Indeed a line below $2-h$
excludes every other line below $2+h$ in its class. Also use
$w_0=\mathbf1_{[1,2)}$. For nonnegative prices $d_h$ the verifier proves

$$
 f(x)+2y^T g(v)+2\lambda g(v)^TMg(v)
 \le \frac1{2N}\sum_h d_h w_h(v).
$$

Summing over lines counts each $f$ twice as required and costs at most
$D=\sum_h d_h$. This short proof needs no population tables. In 37–39D
and 42D the sum is empty. In the six other dimensions the keys in the
price dictionary are $1000h$. All breakpoints are tested from both
sides, including the zero allowance at the final cutoff.

## Joint classes in 13–15D, 17–23D and 25–36D

Use the [joint class theorem](../cyclic_lattice_20261229/joint_classes/PROOF.md)
with the integer data in the joint directory. These tests retain the
angles and correlations between outputs in the same class. The replay
reconstructs the power basis, proves positive definiteness of the Gram
blocks and checks both scalar ranges, both rays, the all-long pair test
and the cyclic triangle test. No occupancy supplement is needed.

For a fixed lower block $A$ and origin column $v$, the smallest integer
top entry allowed by **strict** positive definiteness is
$\lfloor v^TA^{-1}v\rfloor+1$. We use this twice, once in each constant
harmonic. The short-line contribution of the two origin rows is linear
in their entries. A polynomial $(2-x)q(2x-3)$ common to the two feature
spaces may be moved from one row to the other without changing any
constraint except the two Schur complements. The sum of their costs
is quadratic. We first optimize the transfer, then allow both short
origin rows to vary against the scalar constraints and recompute the
two charges exactly. The final verifier checks every inequality anew.
The [23D obstruction](../cyclic_lattice_20261229/joint_classes/LIMIT.md)
is specific to the stated class of inequalities. It gives no obstruction
to the packing itself.

## General packings

In 49–96D use the [rooted periodic summation proof](../compact_profiles_20261212/PROOF.md)
and pass to arbitrary packings by periodizing large finite boxes
with a boundary buffer of the minimum distance. The lost fraction tends
to zero. Every displacement is retained and the pair cap has denominator
$b$ instead of $2b$. Here $Q$ is tested on $[-1,1/2]$ and odd coefficients
are allowed. A common amplitude multiplies nonzero features, leaving the
cyclic sign unchanged. In 49D, 50D and 72D the
[two-shell test](../two_shells_20261225/PROOF.md) also checks mixed
triangles and the cross polynomial, with the same amplitude on both
shells. In 51D reuse the [three-power geometry](../../verifications/general51_jointp6_20261117/THEOREM_REVIEW.md)
with its six corner tests and 53,227 leaves. For coefficients $c_j$,
$q=\sum c_j$, blocks $B_j$ and origin $y$, check
$C\lambda=y^TB_0^{-1}y$ and the compact correction
$-2y^Tg/q-\lambda g^T(\sum c_jB_j)g/q^2$. The basis is
$g_i(v)=((19-13v)/6)^{p_i}$ for $p_i=6,10,14$.

### General 5–7D

Use the [exterior volume proof](../variable_poles_20261228/EXTERIOR.md)
with the same crops, transition payments and units. Raise the rational
lower bound on $\cos(2\pi/5)$ to $k=309016994/10^9$, checked by
$(1+4k)^2<5$. The exterior targets in millionths are $8.57$, $81.35$,
$925.5$ respectively.

For 5D and 6D the first branch gives $0\le u=\arcsin z\le\gamma$
when $z>0$. The exact error divided by $z$ is $1-u\cot u$.
Its derivative is $(u-\sin u\cos u)/\sin^2u\ge0$. Let $G$ be the
rational upper bound for $\gamma$ in the replay. Alternating Taylor
bounds at $0<G<1$ now give the valid charge

$$
 s=1-\frac{1-G^2/2+G^4/24-G^6/720}{1-G^2/6+G^4/120}.
$$

The signed estimate for $z\le0$ is unchanged. For 7D the older,
coarser remainder already suffices. All three interval covers are
rechecked. The independent crop inputs can be replayed separately.

## Numerical validity

The compact and plane tests compute exact rational polynomials before
applying Arb. On a ray use $s=s_*+nx$ for $x\ge0$. A polynomial with
positive coefficients is positive throughout this range. If necessary
split at 1 and substitute $x=1+2t$ or $x=1/(1+2t)$, clearing the latter
denominator by multiplying by the positive power $(1+2t)^d$. This is
the coefficient reversal test from
[Urban's radial search](https://github.com/JUrban/sp2/tree/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/sprint/a18).
The compact interval tests use direct ball enclosures or an interval
derivative and the midpoint. The proof fails on an unresolved sign.
The last rounding step checks the reported decimal strictly against
the enclosed expression. No numerical optimality assertion enters any
of the upper bounds.
