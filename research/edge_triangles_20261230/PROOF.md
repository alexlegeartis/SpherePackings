# Edge sums for unrestricted sphere packings

This argument extends the [matrix harmonic proof](../weighted_lines_20261230/PROOF.md).
The [earlier 16D argument](../origin16_20261229/PROOF.md) already used a
budget shared by the common neighbors of a long edge. Here all three
sides of a triangle can be in the support. Each side can have its own
charge. No line identification, congruence classes or lattice closure
are required.

## Pair average and rooted squares

Use squared distances in units of the squared minimum distance
$r_0^2=s_0/(2\pi)$. Write $a=n/2$ and let $L_i$ be the Laguerre
polynomials of parameter $a-1$ normalized to take value 1 at zero. Put

$$
P(s)=\sum p_iL_i(s),\quad H(s)=\sum (-1)^ip_i L_i(s),\quad
f(v)=e^{-s_0v/2}P(s_0v).
$$

The transform with phase $-2\pi i x\cdot y$ takes $f(|x|^2/r_0^2)$
to $e^{-\pi |y|^2}H(2\pi |y|^2)$. We require $H\ge0$ on the positive
half-line and $H(0)>0$. For a periodic packing of number density $\rho$,
the average over roots of the sum of $f$ over all centers, including
the root, is at least $\rho H(0)$ by Poisson summation. The
[normalization and periodic approximation](../weighted_lines_20261230/PROOF.md#averaging-the-pair-sum)
are the same throughout.

Use $1<R<2$, $r(v)=(R-v)/(R-1)$ and $g(v)=(r(v)^{p_i})_i$ on $[1,R]$,
extended by zero outside. Set $p=\min p_i$. Let $Z_j$ be the zonal
polynomials of the unit sphere in $\mathbb R^n$, normalized at 1.
For two displacements of squared lengths $v,w$ and with opposite squared
side $d$ define

$$
K(v,w;d)=\sum_j (vw)^{(j\bmod 2)/2}
 Z_j\!\left(\frac{v+w-d}{2\sqrt{vw}}\right)g(v)^T A_jg(w).
$$

The positive matrices $A_j$ make this a Gram kernel by the addition
theorem. Write $F$ for the feature vector and $D(v)=K(v,v;0)$.
With $\lambda>0$ the mass and $y$ the center column, take $u$ supported
on degree zero with coordinate $\lambda^{-1/2}A_0^{-1/2}y$. At each
root add the nonnegative square

$$
\left\|u+2\sqrt{\lambda}\sum_{x\ne0}F(x)\right\|^2.
$$

It contributes $C=y^TA_0^{-1}y/\lambda$ at the root,
$4y^Tg(v)+4\lambda D(v)$ per oriented neighbor and $8\lambda K$
per unordered pair of neighbors. In a periodic average these terms
can be counted by translation orbits of edges and triangles. A finite
set of points has no nonzero translational stabilizer. In particular
an edge has two ordered occurrences even when its endpoints represent
the same center modulo the period lattice.

## All apexes of a given edge

Fix an unordered edge $AB$ of squared length $1\le d\le R$. For each
other center $X$ with squared distances $v,w\le R$ to its two endpoints,
put $r=r(v)$ and $s=r(w)$. For nonnegative integers $a_0,k$ we bound

$$
\sum_X W_{a_0,k}(r,s)\le M_{a_0,k}(d),\qquad
W_{a_0,k}(r,s)=(rs)^p(1-(r+s)/2)^{a_0}(r-s)^{2k}.
$$

The three choices used in the search are $(0,0),(12,0),(0,8)$.
The last two distinguish the mean and the difference of the two squared
lengths. The coupling comes from separation between **different** apexes,
which need not follow from the three side lengths of any one triangle.

Let $u=(v+w)/2$. The midpoint identity gives
$|X-(A+B)/2|^2=u-d/4$. Thus all apexes with $u\le b$ lie in a ball
of squared radius $h=b-d/4$. For any positive upper bound $h$ on the
squared radii, append the coordinate $\sqrt{h-|z|^2}$ to each midpoint
vector $z$ and divide by $\sqrt h$. The resulting vectors in $\mathbb R^{n+1}$
are unit vectors with pairwise inner products at most $c=1-1/(2h)$.
Indeed the added coordinate cannot decrease pairwise distances.

The spherical bound uses zonal polynomials in dimension $n+1$. The
recurrence in dimension $N$ is $Z_0=1$, $Z_1=t$ and
$(j+N-2)Z_{j+1}=(2j+N-2)t Z_j-jZ_{j-1}$. Each tabulated certificate gives

$$
G(t)=(t-c)(1+t)^\ell\left(\sum_j q_j Z_j(t)\right)^2
    =\sum_j G_j Z_j(t),\qquad \ell\in\{0,1\}.
$$

We check $G_0>0$ and all $G_j\ge0$ by rational expansion. For $N_X$
points, summation over ordered pairs gives
$G_0 N_X^2\le\sum_{i,j}G(t_{ij})\le N_XG(1)$.
The table therefore bounds the count by $\lfloor G(1)/G_0\rfloor$.
Using coefficients originally found for a larger radius is harmless.
The verifier recomputes $c$ and all the signs at the radius actually used.

## A uniform bound on the weighted sum

Let $m$ be the grid denominator, divisible by four, and
$J=m(R-1)$ an integer. In edge cell $i$ we have
$1+4i/m\le d\le\min(R,1+4(i+1)/m)$. For $u\le1+(j+1)/m$ take

$$
h=\frac{3m/4+j+1-i}{m}.
$$

Denote the corresponding count bound by $N_{ij}$. All radii are
rounded outward in this construction. To bound the weights, put
$x=(u-1)/(R-1)=1-(r+s)/2$ and $t=(r-s)^2/4$. Then
$0\le t\le x^2$ and $rs=(1-x)^2-t$.
On $x\in[l,b]=[j/J,(j+1)/J]$ set $A=(1-l)^2$. A valid upper bound is

$$
U_j=b^{a_0}(A-T)^p(4T)^k,\qquad
T=\min(b^2,Ak/(p+k)).
$$

This maximizes $(A-t)^p(4t)^k$ on $[0,\min(A,b^2)]$.
Throughout, zeroth powers equal one. Take $w_J=0$ and
$w_j=\max(U_j,w_{j+1})$ in decreasing order. Every point in interval $j$
is counted in every cumulative count from $j$ onward, so

$$
\sum_X W_{a_0,k}\le \sum_{j=0}^{J-1}(w_j-w_{j+1})N_{ij}.
$$

The verifier bounds the right side by $C_{a_0,k}(2-d)^L$ at the
**right** endpoint of each edge cell. As $C_{a_0,k}>0$ and $L\ge0$, this
proves the bound throughout the cell. This polynomial is $M_{a_0,k}$.

## Charging each triangle

For each index $\alpha=(a_0,k)$ take a nonnegative price polynomial
$b_\alpha(u)$ on $[0,1]$. Each summand is a positive multiple of
$u^i(1-u)^j(u-c)^{2l}$ with $i\ge1$. In particular $b_\alpha(0)=0$.
On supported triangles require

$$
\sum_{\rm cyc} K(v,w;d)
\le \sum_{\rm cyc}\sum_\alpha
W_\alpha(r(v),r(w))\, b_\alpha(r(d)).
$$

If the opposite edge has squared length $d\ge R$ and both displacements
are supported, we keep $K(v,w;d)\le0$. When one of the three sides is
exactly $R$, all the extra terms vanish. Triangles with fewer than two
supported sides make no contribution.

Summing the right side first over apexes of each edge gives at most
$8\lambda\sum_\alpha M_\alpha(d)b_\alpha(r(d))$ per unordered edge.
The two orientations account for the factor four in the radial test

$$
 f(v)+4y^Tg(v)+4\lambda
 \left[D(v)+\sum_\alpha M_\alpha(v)b_\alpha(r(v))\right]\le0
 \qquad(1\le v\le R).
$$

We also require $P(s)\le0$ for $s\ge s_0R$. Only the constants at the
root remain. Multiplication by the ball volume yields

$$
\Delta_n\le \frac{(s_0/8)^{n/2}}{\Gamma(1+n/2)}
                  \frac{P(0)+C}{H(0)}.
$$

## Proof over continuous domains

[edge.py](edge.py) checks the matrices by exact principal minors, both
rays by the [half-line check](../natural_upper_20261230/compact.py)
and the finite radial inequality by Arb with a derivative enclosure at
896 bits. The two angular intervals with long opposite edges use the
[previous verifier](../weighted_lines_20261230/harmonic.py).
For sorted short sides put $r(v)=x$, $r(w)=xy$, $r(d)=xyz$.
After dividing by $(x^2y)^p$, the three terms of each price have
multipliers $1,z^p,(yz)^p$, respectively. The other weight factors
are polynomials. Division is only needed in the interior, and the original
inequality extends by continuity.

The old verifier returns a positive multiple of the negative cyclic sum.
The coefficient of the highest cosine power in entry $(0,0)$ recovers
the common positive integer scale of the angular expansion, since only
the last zonal polynomial contributes. The remaining factors are
$2q(4q^3vwd)^{\lfloor j_{\max}/2\rfloor}$ for $R=p_R/q$ in lowest terms.
We add the scaled allowance, clear remaining denominators and verify
nonnegativity by the [tensor Bernstein test](../weighted_lines_20261230/PROOF.md#polynomial-proof-on-the-entire-domain).
The calculation at a stored positive triangle uses rational evaluation
of the original kernel independently of that transformation.

Every shared-edge witness includes a realizable triangle with strictly
positive old cyclic sum. This proves that simply deleting the edge
charges from that witness fails. The extent of the comparison with
other witnesses is specified in the [dual argument](CONTROL.md).
