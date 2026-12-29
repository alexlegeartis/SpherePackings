# A local certificate and a joint radial and origin replacement in dimension 16

Let $\Delta_{16}$ be the supremal upper density of arbitrary packings of unit
balls in Euclidean 16-space. The [local data](claim.json) and
[replacement](origin.json) give

$$
\Delta_{16}\le
\frac{1543183633811422683262969223}{68808478261977625539608815050}
< 0.0224272309574409 .
$$

This is a computer-assisted bound. It relies on J. Urban's
[unrestricted packing criterion][criterion], [weighted trace estimate][flat],
[overlap inequality][diamond] and [radial comparison][radial].
We use the same degree-21 spherical certificate and his two multivariate
verification programs. All links to that work below use the same commit.

## 1. Normalization and local certificate

Write $r=\|x-y\|^2/4$ for the parameter of an edge. Then $r\ge1$.
Set $N=65535$. Divide the integers for $G_j,g,c,z,C,W,\rho$ in the JSON
by $10^{22}$. The embedded spherical data have their own dyadic encoding.
Use

$$
A_j(v)=\frac{L_j^7(v)}{\binom{7+j}{7}},\quad
P(v)=\sum_j z_j A_j(v),\quad Q(v)=\sum_j(-1)^j z_j A_j(v),
\qquad H(r)=N e^{-8r}P(16r).
$$

For a periodic packing of number density $\lambda$, Poisson summation with
$Q\ge0$ on $[0,\infty)$ gives
$$
N P(0)+\operatorname{av}_x\sum_{y\ne x}H(r_{xy})
\ \ge\ \lambda N(\pi/2)^8 Q(0).
$$
Indeed the Fourier transform, in the $e^{-2\pi i x\cdot\xi}$ convention,
is $N(\pi/2)^8 e^{-\pi^2\|\xi\|^2/2} Q(\pi^2\|\xi\|^2)$.
The average is over centers in a fundamental domain, and the sum includes
all translates except $x$ itself.

Here are the changes from [Urban's flat input][source]. Each column uses
the same $h=1$, $\sigma=16$, $m=2$, $k=10$, $p=8$, $a=0.016$ and $K=23.3$.

| Parameter | Urban | New local certificate |
| --- | ---: | ---: |
| Short edge threshold $T$ | 161/100 | 321/200 |
| Maximum share width $e$ | 1/40 | 1/25 |
| Projection cutoff factor $f$ | 421/250 | 3339/2000 |
| Number of projection rows $\ell$ | 4 | 6 |
| Overlap coefficient $10^{15}\gamma$ | 210537467 | 364177384 |
| Initial Laguerre degree | 79 | 83 |

The projection, overlap and share **rules** are Urban's. We solved again
for all 17 harmonic blocks, the origin entries, $C,W,\rho,\gamma$ and $z$.
In particular we do not transfer the old triangle inequalities to these
new matrices. Both tests are run afresh on the exact new local data.

For a short edge $1\le r<T$ put $x=(r-1)/(T-1)$, $w=1-x$,
$v=(T_i(2x-1))_{0\le i<10}$, $V=wv$ and $u=v_{0:6}$, with $T_i$
the Chebyshev polynomials of the first kind. The degree-zero block is
$$
\begin{pmatrix}g&c^\top\\c&B\end{pmatrix}.
$$
Use $G_0=B$ in sums over degrees. Set $E=\sum_{j\ {\rm even}}G_j$ and
$O=\sum_{j\ {\rm odd}}G_j$. The diagonal term is
$$
D_c(r)=c^\top V+\tfrac12 V^\top(E+rO)V
  +w(1-fx)_+^2 u^\top C u
  +\gamma\,540^2 w\bigl(1-((r-1)/0.0045)^6\bigr)_+.
$$
Here $b_+=\max(b,0)$ and the vector $u$ contains six entries.
For a pair of different short neighbors let $L$ be the sum of

* the harmonic kernel $\sum_{j=0}^{16}(rs)^{(j\bmod 2)/2}
  v(x)^\top G_jv(y) C_j^7(t)/C_j^7(1)$, with $t=(r+s-d)/(2\sqrt{rs})$
  and opposite edge parameter $d$,
* the projected term of the [criterion][criterion], with the single cap
  and matrices in [claim.json](claim.json),
* the last pair correction in the [overlap inequality][diamond], with
  constant 540 and the same cutoff $0.0045$ as in $D_c$.

By the addition formula, the projected squares and the overlap inequality,
$g/2+\sum D_c+\sum_{i<j} w_i w_j L_{ij}\ge0$ at each center.
In particular, $g$ and $c$ have no occurrence in $L$.

Use the share $S$ in the last section of the [weighted trace estimate][flat]
with the second width rule of the [trace argument][trace] and the
[variable-width estimates][varying]. In detail, for $D=d/2-1$ the width is
$a+(e-a)\min(1,\max(0,(|D|-.026)/.024))$. The share is the clipped
maximum specified there times the positive part of one minus
$(r+s-2)$ divided by this width. This uses $T\ge8/5$ and
$0<a\le.016\le e\le.04$. The sum of shares over the common neighbors of a
fixed long edge is at most one.

The two [replays](README.md#replay) check positive definiteness, the
spherical input, $Q(0)>0$, $Q\ge0$, $H+D_c\le0$ on $[1,T]$ and $H\le0$
on $[T,\infty)$. They also check both triangle inequalities on their
entire domains.

1. For three short sides the sum of the three contributions $w_iw_j L_{ij}$
   is nonpositive.
2. For $1\le r,s\le T$ and $T\le d\le(\sqrt r+\sqrt s)^2$,
   $L+2S H(d)\le0$.

Add the local inequality to the Poisson estimate. The first test accounts
for complete short triangles. For each long opposite edge, the second
test and $0\le w_iw_j\le1$ bound all contributions by $-2H(d)$ in total.
This cancels at most the two oriented occurrences of that long edge.
Thus when $Q(0)>0$ the occupied density is at most
$$
b(z,g)=\frac{256\,[P(0)+g/(2N)]}{8!\,Q(0)}.
$$
Periodic approximation gives the same bound on upper density. One can
take arbitrarily large cubes of near-average density in large balls and
repeat them with a gap of two. The boundary losses tend to zero by
separation. For the local input alone the quotient is
$$
b_*=\frac{514419613829549337461178973}{22937249999999976343878235200}
<0.02242725757575777.
$$

## 2. Changing the origin and the radial function together

Keep this new local input fixed except for $g,c,z$. Use a star for the
values before replacement. The whole origin row **and column** are
changed. The condition $B\succ0$ makes the new degree-zero block positive
definite as soon as $g>c^\top B^{-1}c$. After rounding $c$ we take the
next integer above that quadratic cost in integer units. Equivalently,
the last pivot after eliminating the integer block $B$ lies in $(0,1]$.
No other matrix changes.

The [degree-115 replacement](origin.json) satisfies the following conditions.

* $Q(0)>0$ and $Q\ge0$ on the nonnegative ray.
* $H+D_c\le0$ on $[1,T]$, with the **new** $c$.
* $P(16d)\le P_*(16d)$ on $[T,4+2e]$ and $P(16d)\le0$ thereafter.

The last condition suffices by [Urban's support argument][radial].
A positive share requires $r+s<2+e$, so $d\le2(r+s)<4+2e=102/25$.
On that interval the long-edge term can only decrease. Elsewhere no
positive share is possible. The pair kernel is unchanged, so both triangle
tests continue to hold. The quotient $b(z,g)$ is the fraction at the top.

[check.py](check.py) uses the explicit coefficient
$[s^i]A_j(s)=(-1)^i\binom{j}{i}\,7!/(7+i)!$. It multiplies the short inequality
by $e^{8r}$ and tests both ends of a polynomial enclosure for this
exponential. The lower polynomial is the Taylor sum through degree 100.
The upper one adds $(8r)^{101}/(101!\,(1-13/102))$. The successive
tail ratios are at most $13/102$ because $8T<13$. Testing both ends
handles either sign of $D_c$. The intervals meet at $2009/2000$ and
$1+(T-1)/f=4549/3339$.

On bounded intervals the program transforms to Bernstein form and
subdivides at midpoints by exact integer additions and shifts until
every control is positive. For a ray starting at $l$, substitute
$l+64u/(1-u)$ and multiply by $(1-u)^n$ for a degree-$n$ polynomial.
Positive controls on $[0,1]$ suffice. A second check in [replay.py](replay.py)
uses Urban's recurrence, Taylor bounds for the negative exponential and
positive-ray substitutions.

## 3. A limit on refitting Urban's original data

This comparison is independent of the density proof. Go back to Urban's
original local input in the **middle column** of the table. Allow real
coefficients of any degree up to 155 in the same Laguerre basis. Allow
arbitrary new $g,c$ subject to the positive semidefinite block condition,
keep $B$ and all other local matrices fixed, and impose the three replacement
conditions of Section 2 relative to that original input. Every such
quotient is **strictly greater than 0.02242833**. This is a lower bound
on an optimization problem over auxiliary functions. It makes no claim
about a lower bound for packing density.

Here is a finite dual certificate. Write $D_0$ for the diagonal with
$c=0$ and $\lambda_0=0.02242833\cdot8!/256$.
Each [node](nodes.json) selects one linear inequality
$R_i z+d_i+v_i^\top c\le0$ using the following convention.

| Kind | Range of $r$ | $R_i z$ | $d_i$ | $v_i$ |
| ---: | --- | --- | --- | --- |
| 0 | $r\ge0$ | $-Q(16r)$ | 0 | 0 |
| 1 | $1\le r\le T$ | $P(16r)$ | $e^{8r}D_0(r)/N$ | $e^{8r}V(r)/N$ |
| 2 | $T\le r\le4+2e$ | $P(16r)$ | $-P_*(16r)$ | 0 |
| 3 | $r\ge4+2e$ | $P(16r)$ | 0 | 0 |

[control.py](control.py) uses Arb at 768-bit precision to enclose the
solution of the square system
$$
 \sum_i p_i R_{ij}=\lambda_0(-1)^j-1,\qquad 0\le j\le155 .
$$
It certifies all 156 weights $p_i>0$ and, for $y=\sum_i p_i v_i$,
$$
 \sum_i p_i d_i-\frac N2 y^\top B y>3\cdot10^{-7}.
$$
The checker uses integer units for $B,d_i$ and divides the last expression
by $10^{22}$ before this comparison. Positive dyadic column scaling in
the solve is undone in the weights.

Adding the weighted inequalities to $P(0)+g/(2N)$ can only decrease it.
The result is $\lambda_0Q(0)+\sum_i p_i d_i+c^\top y+g/(2N)$.
Testing the positive semidefinite origin block on $(1,Ny)$ gives
$c^\top y+g/(2N)\ge-Ny^\top By/2$. This proves the claimed floor since
$Q(0)>0$. The conclusion applies to this comparison class only. A different
scale, a higher degree or a fresh long-edge proof can change the optimum.

[criterion]: https://github.com/JUrban/sp2/blob/1c2859a5cce0ea4d6d034d2df13ee5efffece8cf/followup/solo16/universal/criterion.md
[flat]: https://github.com/JUrban/sp2/blob/1c2859a5cce0ea4d6d034d2df13ee5efffece8cf/followup/general16/flat/criterion.md
[trace]: https://github.com/JUrban/sp2/blob/1c2859a5cce0ea4d6d034d2df13ee5efffece8cf/followup/general16/trace/criterion.md
[varying]: https://github.com/JUrban/sp2/blob/1c2859a5cce0ea4d6d034d2df13ee5efffece8cf/followup/general16/varying/criterion.md
[diamond]: https://github.com/JUrban/sp2/blob/1c2859a5cce0ea4d6d034d2df13ee5efffece8cf/followup/general16/diamond/README.md
[radial]: https://github.com/JUrban/sp2/blob/1c2859a5cce0ea4d6d034d2df13ee5efffece8cf/followup/general16/radial/README.md
[source]: https://github.com/JUrban/sp2/tree/1c2859a5cce0ea4d6d034d2df13ee5efffece8cf/followup/general16/flat
