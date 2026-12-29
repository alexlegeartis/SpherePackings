# Transferring Voronoi flag volume across a Delaunay simplex

These are proposed strict upper bounds for unrestricted packing density. The last column compares with [Cohn's table on 25 December 2026](../cohn_listing_20261225/).

| Dimension | Upper bound | Listed upper bound |
|---:|---:|---:|
| 5 | 0.504437298798732 | 0.5044372988368534 |
| 6 | 0.400339961750010 | 0.4003400174053491 |
| 7 | 0.316373915453256 | 0.3163739550000000 |

Run **python verify.py** in this directory with assertions enabled. [Exact rational arithmetic](verify.py) checks the finite inequalities below. The geometric arguments are written proofs. External inputs are Li's pointwise bounds on cropped cells in [5D][li5] and [6D][li6], and the indicated lemmas and numerical certificates in [janahesse580's 7D preprint][hesse]. Their original verification suites are not rerun here. In particular the Lean proof in that project covers its own bound. Independent review of the refinements below is welcome.

## 1. Two ways to group a flag

Use centres separated by at least 2. It suffices to treat saturated packings periodic under a sufficiently large cube. One can repeat the centres from a large observation cube after adding a guard strip of fixed width, then saturate on the torus. The volume lost to the strip and boundary spheres is negligible in the limit. See also the [periodic reduction][periods]. In a periodic sum use one representative per translation orbit.

Use the [nearest-point flags][flags] of a Voronoi cell with centre 0. Write $p_i$ for the closest point to 0 on the codimension $i$ face, $a_i=2i/(i+1)$ and

$$
 b_0=a_{n-2},\quad c_0=a_{n-1},\quad a=a_n,\qquad
 Q=2-\frac{2(n-2)}{n(n-1)} .
$$

Write $b,c,q$ for the last three squared norms in that order. The thresholds $H$ are 1.708, 1.765 and 1.8 in dimensions 5, 6 and 7 respectively. Call a vertex short when $q<H$. All averages below use flag simplex volumes.

Successive coning partitions the cell up to null sets. The active centres and the centred squared-distance identity give $|p_i|^2\ge a_i$. Also $p_i\cdot p_j\ge |p_i|^2$ for $i\le j$ by closest-point minimality. Thus a comparator with entries $A_{\min(i,j)}$ in the Gram matrix gives a lower bound on squared length at the same barycentric coordinates whenever $A_i\le|p_i|^2$. For a fixed flag prefix ending at a two-face the volume weights are proportional to twice the remaining triangle areas $w$.

At any short vertex $v$ the nearest centres are affinely independent. Relative to $v$ their vectors have strictly negative mutual dot products, which precludes an affine dependence by separating positive and negative parts. By rank there are exactly $n+1$. The projection of $v$ onto the convex hull of any subset has positive barycentric coordinates throughout that subset. Otherwise a missing vector has negative dot product with the projection relative to $v$, contradicting the projection inequality. The projection is the subset circumcentre. Its squared circumradius $s$ is at most $q$. Every outside centre has squared distance at least $4-s>s$ from it by barycentric averaging. Consequently these circumcentres are the actual nearest-point pivots of the incident flags. Adding a site at distance $d\ge\sqrt{4-s}$ from such a pivot moves the circumcentre at least $(d^2-s)/(2d)$. The next squared radius is at least $4/(4-s)$.

**Regroup all flags ending at the same short vertex across all incident cells.** They are the circumcentric subdivision of the simplex of the $n+1$ sites. Indeed each ordering starts at its first site and adds the remaining sites one at a time. Every subset circumcentre is interior, so coning recursively over the facets gives exactly these simplices. If site $i$ is omitted at the penultimate step, the sum of the corresponding volumes divided by the whole simplex volume is the barycentric coordinate $\lambda_i$ of $v$ opposite that facet. Since $\sum_j\lambda_j|y_i-y_j|^2=2q$ we have $\lambda_i\ge1-q/2$.

Put $E=\sum_{i<j}(|y_i-y_j|^2-4)$. On a facet omitting $i$, the centroid inequality gives $c-c_0\ge E_{\hat i}/n^2$, with only the excesses of that facet. Each edge occurs in $n-1$ facets. Hence

$$
 \mathbb E_v(c-c_0)\ \ge\ \frac{(n-1)(1-H/2)}{n^2} E
 \ \ge\ k(q-a).
$$

For the second inequality use $e=1.25,1.8,2.2$ respectively and set
$x=1+e/4$, $M=x+(2-x)^2/(4-x-b_0)$,
$k=(n-1)(1-H/2)e/(n^2(M-a))$. Here $M\ge H$. If $E\ge e$ the claim follows directly. Otherwise the squared circumradius is convex in the squared edge lengths by the [Gram variational formula](../d4-d5-coupled-flag-exterior-20261214/). At the single-edge vertices of the excess simplex of size $e$ it is $M$. The stretched pair has half-distance $\sqrt{x}$, the remaining regular simplex has squared radius $b_0$, and their centroids are displaced orthogonally by $\sqrt{4-x-b_0}>0$. All endpoint Gram matrices are positive definite, hence so are their convex combinations. Mixing those vertices with the regular metric gives $q\le a+(M-a)E/e$.

This regrouping permits a payment depending only on $q$ to be returned to each short flag before summing by polygon. It does not assert an improved exterior fraction for each individual cell.

## 2. The 5D and 6D exterior integral

Let $R$ be the **squared** crop radius, 1.69 or 1.67. Let $f(c,q)$ be the comparator fraction outside the crop with the first squared radii $a_0,\ldots,a_{n-2}$ and final two radii $c,q$. Write $A(q)=f(c_0,q)$. We need joint convexity on $c_0\le c\le q\le H$.

For uniform simplex barycentric coordinates let $T_i$ be the tail sum starting at index $i$. They are ordered uniform coordinates with density $n!$. Squared length is $\sum_i(A_i-A_{i-1})T_i^2$ starting at $i=1$. Put $T_n=tT_{n-1}$, $W=c+(q-c)t^2$, $y_i=T_{i-1}^2-T_i^2$ for $1\le i\le n-1$, with $T_0=1$. The exterior condition is
$\sum_i(W-a_{i-1})y_i<W-R$. There is no contribution for $W\le R$. Otherwise set $p_i=(W-R)/(W-a_{i-1})$ and $y_i=p_i v_i$ on the unit simplex $\sum_i v_i\le1$, $v_i\ge0$. This already ensures $\sum y_i<1$. The Jacobian of the last tail substitution cancels the last inverse square root. Thus the integrand in $dt\,dv$ is $n!/2^{n-1}$ times

$$
 G=\prod_{i=1}^{n-1}p_i\ \prod_{i=1}^{n-2}(1-Z_i)^{-1/2},
 \qquad Z_i=\sum_{j\le i}p_jv_j.
$$

Put $x=W-R$ and use a dot for $x\,d/dx$. As in [the 7D integral][ext], $e_i=-\dot{(1-Z_i)}/(1-Z_i)$ is the mean of $p_j$ under weights proportional to $v_j(1-p_j)$ with unused mass assigned $p=0$. Hence $\dot e_i=\mathbb E[p(1-p)]-\operatorname{Var}(p)\ge-1/4$. We have

$$
 S=\dot G/G=\sum_i(1-p_i)+\tfrac12\sum_i e_i
 \ge \sum_{j=0}^{n-2}\frac{R-a_j}{H-a_j},
 \qquad \dot S\ge-(n-1)/4-(n-2)/8.
$$

The rational checks give $S^2-S+\dot S>0$. Thus $G$ is increasing and convex in $W$, also across $R$ by its zero extension. Integrating gives the asserted convexity.

For $q>R$, increasing $c$ from $c_0$ up to $R$ increases $f(c,q)$ by at least the factor $(q-c_0)/(q-c)$. In the [deficit-coordinate integral](../d6-full-flag-exterior-20261214/), this is exactly the change in the reciprocal product of deficits. The radial threshold there also increases weakly since the entries $1/\max(D_i,D_j)$ do, and there is no clipping for $c\le R$. The right derivative at $c_0$ is therefore at least $A(q)/(q-c_0)$. Convexity extends the tangent to **all** admissible $c$. Applying Section 1 at each short vertex, a valid redistributed exterior fraction is

$$
 B(q)=A(q)\left(1+\frac{k(q-a)}{H-c_0}\right).
$$

This holds also for $q\le R$ where $A=0$. It is convex and nondecreasing as the product of nonnegative nondecreasing convex functions on $[a,H]$. Long vertices receive $A(H)$ from the ordinary comparator.

## 3. Counting short vertices of a polygon in 5D and 6D

A two-face with a short vertex is dual to $h=n-1$ sites. Two additional sites at the vertex give its two outward normals after projection onto the face plane. We show that the turning angle exceeds $72^\circ$. The total squared edge excess of the $n+1$ sites is at most $E_*=(n+1)^2H-2n(n+1)$ by the centroid identity.

Take the hinge centroid as origin. Let $F$ be the excess inside the hinge and $A,B$ the sums of the two additional sites' excess vectors $u,v$ to the hinge. Thus $A+B\le T=E_*-F$. Write $f_i$ for the sum incident to hinge site $i$ inside the hinge. The raw additional vectors have squared norms $2+2/h+A/h-F/h^2$ and the analogue for $B$, and raw dot product at most $2/h+(A+B)/(2h)-F/h^2$ by separation. Their scalar products with the centred hinge vectors are the mean-zero parts of $(f/h-u)/2$ and $(f/h-v)/2$, by expanding squared distances.

On the mean-zero subspace the centred hinge Gram matrix is $2I$ minus half the compression of the symmetric excess matrix. The latter matrix has norm at most $F$ by its row sums. The inverse differs from $I/2$ in norm by at most $F/(2(4-F))$. The mean-zero parts of $u$ and $f/h$ have norms at most $sA$ and $rF$ for $s=0.9,r=0.25$. This follows by the triangle inequality on individual coordinate vectors and individual edge incidence vectors. The dot product of the mean-zero parts of $f/h-u$ and $f/h-v$ is at least $-AB/h-(A+B)F/h$, using $f_i\le F$ and nonnegativity.

Subtracting the projections into the hinge span, both squared normal lengths are at least

$$
 L=2+2/h-F/h^2+\min_{z\in\{0,T\}}
 \left(z/h-\frac{(sz+rF)^2}{8-2F}\right)
$$

by concavity. Their dot product is at most

$$
 U=2/h+T/(2h)-F/h^2+
 \frac18\left(T^2/(4h)+FT/h+\frac F{4-F}(sT/2+rF)^2\right).
$$

The verifier encloses $F$ in 1024 rational intervals, using the lower endpoint in $T$ and negative terms and the upper endpoint in the error terms. In the minimum for $L$ one may enlarge the entire interval for $z$ to the larger $T$. It checks $L>0$ and $U<0.308L$, with $0.308<\cos(72^\circ)$. Thus there are at most four short vertices.

## 4. Paying by polygon in 5D and 6D

The target fractions $p$ are $4.45\cdot10^{-10}$ and $1.47\cdot10^{-6}$. The verifier uses the first 31 nonnegative terms of the [Catalan moment formula](../d6-full-flag-exterior-20261214/) to prove $B(Q)>p$ and the long-vertex inequalities below.

If all vertices are short, the polygon has $m\le4$ vertices. The angle $\beta$ at the face pivot in each edge incidence triangle satisfies $w=(c-b)\tan\beta$ and $q-b=(c-b)(1+\tan^2\beta)$. Use the tangential-square estimate of Hashimoto as given in [the area lemma][flags]. With $d^2=(2-b)^2/(4-b)$, $\eta=(c-b)/d^2\ge1$ and $t=\tan\beta$,

$$
 w(q-b-2d^2)/d^4=\eta t(\eta(1+t^2)-2)
 \ge t^3-t\ge4(\beta-\pi/4).
$$

The last inequality is the tangent of a convex function of $\beta$ on $[0,\pi/2)$. The $2m$ angles sum to $2\pi$. Consequently the weighted mean of $q$ is at least $b+2d^2\ge Q$ by monotonicity for $b\ge b_0$. Jensen's inequality for the redistributed $B$ gives the target.

If some vertices are long, only short vertices with $q<Q$ can lose against $p$. If any exist, consecutive radius inequalities imply $b\le b_* =4-4/(4-4/Q)$. At each of at least two transitions the edge foot is internal, $c_0\le c\le4-4/H$, and the long half has $w^2\ge(c-b_*)(H-c)>0.054^2$ by checking both endpoints. For a short vertex with $x\le q\le y\le Q$, the combined two weights are at most $q-b\le y-b_0$. Its deficit is bounded by $(y-b_0)(p-A(x))$ when positive. Partition $[a,Q]$ at 1.722 in 6D and use one interval in 5D. Twice $0.054(A(H)-p)$ exceeds four times the maximum deficit bound. This completes the polygon sum.

Summing over a period, the cropped volumes are at most $1-p$ times the total volume. [Li's 5D][li5] and [6D][li6] pointwise inequalities bound each cropped volume below by unit ball volume divided by 0.504437299023206166 and 0.400340550250618 respectively. The first constant rounds up the density interval in the linked endpoint file. Multiplying these constants by $1-p$ gives the first two bounds.

## 5. A stronger aggregate exterior bound in 7D

Use the notation of [the 7D area lemma][flags] with our $Q=37/21$ in place of its $q_*$ and keep its squared crop radius $81/50$. For long incidences replace $(c,q)$ by $(c_0,H)$ for comparison only. Let $L$ be their indicator. The lemma gives a nonnegative weighted sum of $\ell=q-Q+(c-c_0)/2$. In fact

$$
 \mathbb E(\ell-0.004L)\ge0 .
$$

In the proof, polygons with all short vertices are unchanged. If there are no low vertices, even the reduced charge on each long incidence is positive. In the case with both a low and a long vertex the same two long transition incidences suffice since $2(11/250)(H-Q-0.004)>3/1008$.

Use [the exterior tangent inequality][ext] at $(c_0,Q)$ with the cited preprint's $F_0=0.0002805474856$. It gives $f(c,q)\ge F_0+I(c-c_0)+J(q-Q)$. We claim $I\ge0.62J$ and $J\ge 2F_0/(6(17/105-1/50))$. Indeed the cited upper logarithmic slope $9/2$ for the kernel derivative, evaluated with the actual $\delta=1/50$, gives a ratio at fixed $t$ of at most

$$
 \left(\frac{17/105-1/50}{4/35-1/50}\right)^{9/2}<7 .
$$

For $z=u/t\in[0,1]$ the positive integral of $1-1.62z^2$ is $P=2/(3\sqrt{1.62})$, and $P>7(P-1+1.62/3)$. This proves the first assertion by integration against the positive derivative. For the second, the cited lower logarithmic slope $515/252>2$ of the kernel gives $K'(W_0)\ge 2K(W_0)/(17/105-1/50)$. On the unit square $W_0=1/15+(t^2+u^2)/21$ and $K(W_0)$ increases in each coordinate. On the triangle $0\le u\le t\le1$, $u^2$ corresponds to $\min(t,u)^2$ on the square, whose mean is $1/6$. Its covariance with $K(W_0)$ is nonnegative by applying the integral inequality for two increasing functions successively in the two coordinates. Since the triangular integral of $K(W_0)$ is at least $F_0$, the second assertion follows.

By the adjacent-radius inequality and concavity, $c-c_0\le (4/a^2)(q-a)$, also for the assigned long comparison. Thus $\ell-0.004L\le(1+2/a^2)(q-a)-(Q-a)$. In the global volume average,

$$
 \mathbb E(q-a)\ge\frac{Q-a}{1+2/a^2},\qquad
 \mathbb E(0.12(c-c_0)+0.004L)\ge 0.12k\,\mathbb E(q-a).
$$

The second estimate is Section 1 on short vertices and $0.004\ge0.12k(H-a)$ on long ones. Adding the two charges in the exterior tangent proves an aggregate exterior fraction at least $F_0+\epsilon$ with $\epsilon=0.00000025$.

Use the [local assembly and Poisson summation][assembly] of the 7D preprint. Apply the improved exterior estimate **after summing** the local inequalities over a period, before replacing the total cropped volume. Its strictly increasing quadratic $P$ in number density then satisfies $P(\rho)\le1-F_0-\epsilon$. The preprint verifies $P(U/V)>1-F_0$ for $U=0.316373955$ and unit ball volume $V$. Both coefficients are positive and the constant term vanishes. Hence

$$
 P((1-\epsilon/2)U/V)\ge(1-\epsilon/2)^2 P(U/V)>1-F_0-\epsilon.
$$

This proves the claimed strict density bound, using the same periodic reduction.

[li5]: https://github.com/Felpix-Studios/sphere-packing/blob/c575eb63575aa1634cbf98afc3a47627136a9fce/preprints/D5-D7/data/D5/endpoint-2026-11-25.json
[li6]: https://github.com/Felpix-Studios/sphere-packing/blob/c575eb63575aa1634cbf98afc3a47627136a9fce/preprints/D5-D7/data/D6/endpoint-2026-11-25.json
[hesse]: https://github.com/janahesse580-star/sphere-packing-7d/tree/cdcbd96729f96af0f2a95ff294624ad380a4825d
[periods]: https://github.com/janahesse580-star/sphere-packing-7d/blob/cdcbd96729f96af0f2a95ff294624ad380a4825d/paper/periods.tex
[flags]: https://github.com/janahesse580-star/sphere-packing-7d/blob/cdcbd96729f96af0f2a95ff294624ad380a4825d/paper/flags.tex
[ext]: https://github.com/janahesse580-star/sphere-packing-7d/blob/cdcbd96729f96af0f2a95ff294624ad380a4825d/paper/exterior.tex
[assembly]: https://github.com/janahesse580-star/sphere-packing-7d/blob/cdcbd96729f96af0f2a95ff294624ad380a4825d/paper/assembly.tex
