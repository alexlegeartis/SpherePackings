# Rounding in dimension 23 with exceptional lines

We prove the [table](README.md) using the Fourier conventions of [the cyclic argument](../PROOF.md). We improve the [earlier criterion](../WINDOWS23.md) in two ways. A residual can be rescaled to a specified distance from the dual. Alternatively, the symmetry of the rounded map can be recovered using a basis even if some inner products fail to round correctly.

Let $L$ be perfect with squared minimum 4 and $D=\operatorname{covol}(L)^2\le4$. Use $q(x)=x\cdot x$, $0<a\le b<1/8$, $B=B_{a,b}$ as defined in the table, and

$$
X=\{x\in L:4\le q(x)\le 4+a\}/\{\pm1\},\qquad \delta=a+b/2.
$$

Choose a representative on each line. These vectors span the space by perfection. If $P_{22}$ is the rank-22 determinant floor from [the previous certificates](../PROOF.md), the squared minimum in $L^*$ is at least $P_{22}/4$. Indeed a primitive dual normal $v$ gives a section of Gram determinant $Dq(v)$ by the height formula. Divide out any integer content first. Each test below uses $r^2=h\le P_{22}/16$, so the closed ball of radius $r$ about zero is contained in the closed Voronoi cell of $L^*$. A tie on its boundary is harmless.

## The common certificate

The [verifier](check_thresholds.py) reads $a,b,h$ as `tol`, `beta`, `level` divided by 1000, and $c$ as `cos` divided by 10000. It uses coefficient vectors $f,g$, scale $s$, and positive caps $C_B,C_X$ from `bad` and `near`. Define

$$
\Phi_y(z)=e^{-t/2}\big(P_f(t)+P_g(t)\cos(2\pi y\cdot z)\big),\qquad t=sq(z),
$$

with the normalized Laguerre polynomials of [PROOF.md](../PROOF.md). It checks $Q_f(0)>0$, $Q_f\ge0$ on $[0,\infty)$, and $Q_g\ge0$ on $[4\pi^2h/s,\infty)$. If $\operatorname{dist}(y,L^*)\ge r$, ordinary and shifted Poisson summation give

$$
\sum_{z\in L}\Phi_y(z)\ge (2\pi/s)^{23/2} Q_f(0)/2.
$$

On $X$ the upper bound is zero when $\|y\cdot z\|_{\mathbb R/\mathbb Z}\le w$, and $C_X$ unconditionally. Indeed $c\le\cos(2\pi w)$ and the checker uses the two endpoints $c,1$ for the zero bound, as well as $-1$ for the cap. On the two intervals defining $B$ it checks the cap $C_B$, and elsewhere off $X$ and the origin it checks zero. The endpoints of the bad intervals also have the appropriate neighboring better bounds. For the upper tail it checks both cosine endpoints on an entire ray.

For $p=P_f(0)+P_g(0)>0$ the lower bound contradicts

$$
\left(p+2m C_B+2(d m+e) C_X\right)^2
    <(2\pi/s)^{23}Q_f(0)^2/4
$$

**if** $B\le m$ and at most $d m+e$ lines of $X$ have $\|y\cdot z\|_{\mathbb R/\mathbb Z}>w$. More explicitly, these two counting hypotheses give an upper bound on the sum whose square is at most the left side. The verifier finds the first integer $k\ge1$ for which the displayed strict comparison with the certified lower approximation to $\pi$ fails. Thus for $B<k$ and every such $y$, **more than $dB+e$** lines must violate the tolerance.

All polynomial signs are checked with rational Bernstein subdivision. The caps use $\sum_{i=0}^{100}(t/2)^i/i!\le\exp(t/2)$ for $t\ge0$. For $w$ the verifier uses $x^2=(2\pi_{\rm high})^2 w^2\le2$ and $c\le\sum_{i=0}^5(-x^2)^i/(2i)!$. The alternating series and monotonicity on this interval suffice. Machin’s identity supplies the outward bounds for $\pi$. The threshold tests use the exact coefficients of [thresholds.json](thresholds.json).

## Good partners

Fix $x\in X$. Except for at most $B$ lines $z\in X$ we have

$$
\|x\cdot z\|_{\mathbb R/\mathbb Z}\le\delta .
$$

Indeed the diagonal satisfies this. Otherwise orient $z$ to have $x\cdot z\ge0$. If $x-z$ is outside the bad intervals, its squared norm belongs to $[4,4+a]$, $[6-b,6+b]$, or $[8-b,\infty)$. Apply $2x\cdot z=q(x)+q(z)-q(x-z)$. The bad differences inject into the $B$ lines. Two different partners giving the same line would have to be $x+v,x-v$ for some nonzero $v\in L$. Their squared lengths would average at least 8.

## Rescaling the residual

For a `scale` record use

$$
w=2r\sqrt{4+a}\,\delta,\quad d=1,\quad
e=\left\lfloor\frac{2h}{(1-\delta)^2-h(2+a)}\right\rfloor .
$$

The denominator is positive and $w\ge\delta$. Assume $B<k$. We claim that any $x'$ pairing within $\delta$ of integers on all but $B$ members of $X$ has distance less than $1/(2\sqrt{4+a})$ from $L^*$. This includes every $x\in X$.

Since $w\ge\delta$, the common certificate first gives distance less than $r$. Subtract a nearest dual vector and write the residual as $v$. At most $e$ partners have $|v\cdot z|\ge1-\delta$. To see this, orient those $l$ partners toward $v$. Each pair of distinct partners has inner product at most $2+a$ by the minimum bound. Cauchy–Schwarz gives

$$
l^2(1-\delta)^2\le h\,q\Big(\sum z\Big)
    \le h\,\big(l^2(2+a)+2l\big).
$$

Thus outside at most $B+e$ partners we have $|v\cdot z|\le\delta$ as an ordinary real inequality. If $|v|\ge1/(2\sqrt{4+a})$, choose $y=rv/|v|$. Its distance to the dual is $r$, and the same partners now satisfy $|y\cdot z|\le w$, a contradiction.

In particular $X$ generates $L$. Otherwise an element of the dual of its span over the integers outside $L^*$ would have residual of length less than $1/(2\sqrt{4+a})$. Its integral pairings with $X$ would all vanish, impossible since $X$ spans. For each $x\in X$ a nearest dual vector $u_x$ now gives $|u_x\cdot z-x\cdot z|<1/2$ for **every** $z\in X$. Hence $u_x\cdot z=x\cdot u_z$.

## Recovering symmetry from a basis

For the paired `rank` and `span` records take $k$ to be the smaller returned threshold. Assume $B<k$. The `rank` test takes $w=\delta$, $d=1$, $e=0$ and $r\sqrt{4+a}<1-\delta$. It puts every $x\in X$ within $r$ of a nearest dual vector $u_x$. As above $X$ generates $L$, since a dual vector for its integer span has residual of length less than $r$ and integral pairings of absolute value less than 1. For a good pair the nearest integer to $x\cdot z$ is the only integer at distance less than $1-\delta$. Hence

$$
u_x\cdot z=x\cdot u_z
$$

except on a symmetric set of at most $B$ partners per row. The exceptional set can be defined by the failure of the good-partner inequality, independent of the chosen signs.

The `span` test takes $w=0$, $d=24$, $e=0$ with its own radius. Removing at most $24B$ lines leaves a spanning set. Otherwise take a vector of length equal to that radius perpendicular to all remaining lines. It has the required distance to the dual and too few exceptional pairings.

Choose a basis $x_1,\ldots,x_{23}$ in $X$ and define $A x_i=u_{x_i}$. For all but $23B$ lines $z$ we have $u_z=A^\top z$ by pairing against the basis. Fix any $x\in X$. Except for at most $24B$ lines $z$,

$$
u_x\cdot z=x\cdot u_z=(Ax)\cdot z .
$$

These $z$ span, so $u_x=Ax$ everywhere. Also $A=A^\top$ since the set where $Az=A^\top z$ spans.

## Conclusion

In the rescaling case the symmetric map $Ax=u_x$ follows immediately by defining it on a basis and pairing with the basis as above. In either case $AL\subseteq L^*$, and $x\cdot Ax=4$ on the minimum lines by the diagonal rounding. Perfection means the matrices $xx^\top$ of these lines span all real symmetric matrices. Thus $A=I$. The lattice is integral, and even since its generators in $X$ have integral squared lengths between 4 and $4+a<5$. By [Kedlaya, Theorem 1.1(a), Table 1](https://arxiv.org/pdf/2612.34060), $D\ge4$. Hence $D=4$ and all the window counts vanish. This proves the alternative in the table.
