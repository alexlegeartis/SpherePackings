# How much nonintegrality would a better optimum require?

Take $q(x)=x\cdot x$, minimum 4, and $D=\operatorname{covol}(L)^2$. Write $\|a\|_{\mathbb R/\mathbb Z}=\min_{m\in\mathbb Z}|a-m|$. Use one representative of each antipodal pair in

$$
X=\{x\in L:0<q(x)<10\}/\{\pm1\}.
$$

In particular both the minimum and the cutoff refer to **squared** lengths. A pair $(x,y)$ is counted as a violation if $\|x\cdot y\|_{\mathbb R/\mathbb Z}>1/25$. This convention includes the diagonal. All assertions are invariant under sign choices.

**Reduction.** Suppose $D\le d_n$ for the record determinant in [INTEGRAL.md](INTEGRAL.md). If $L$ is perfect, one of the following holds.

1. $L$ is even integral and $D=d_n$.
2. At least $k$ distinct members of $X$ each have at least $k$ violations against $X$. In particular there are at least $k^2$ ordered violations.

| $n$ | character count $a_n$ | directional count $b_n$ | $k=\min(a_n,b_n)$ | $k^2$ |
|---|---|---|---|---|
| 13 | 433 | 398 | 398 | 158404 |
| 14 | 279 | 837 | 279 | 77841 |
| 15 | 3051 | 1913 | 1913 | 3659569 |
| 17 | 10838 | 7769 | 7769 | 60357361 |
| 18 | 13190 | 14203 | 13190 | 173976100 |
| 19 | 9845 | 26897 | 9845 | 96924025 |
| 20 | 37379 | 58489 | 37379 | 1397189641 |
| 21 | 76419 | 122956 | 76419 | 5839863561 |
| 22 | 415964 | 305131 | 305131 | 93104927161 |
| 23 | 3661783 | 807701 | 807701 | 652380905401 |

Here perfection means the matrices $xx^\top$ of the minimal vectors span the real symmetric matrices. Every globally densest lattice is perfect, so if the record is beatable, a lattice as in case 2 exists. The argument is inspired by the rounding step in [Urban's packing paper](https://github.com/JUrban/hl-bw16-optimality/blob/6ed79913de70222b8ecdb5f67316003f019eb290/papers/lattice.pdf). We use two tests with a uniform bound per exceptional line. This gives a sufficient criterion that allows exceptional pairs.

## Inputs from one rank below

Let $P_{n-1}$ be a lower bound for the Gram determinant in rank $n-1$ with minimum at least 4. In ranks 12 and 16 we use respectively 729 from [Géraud-Stewart and Naccache](https://eprint.iacr.org/2026/2825) and 256 from [Urban](https://github.com/JUrban/hl-bw16-optimality/blob/6ed79913de70222b8ecdb5f67316003f019eb290/PROOF.md). For every other input use the squared determinant inequality of [PROOF.md](PROOF.md), substituting $3.14159$ for $\pi$ for a lower bound. Equivalently, `prior` reads the raw certificate and uses $(8\pi_{\rm low}/S)^{n-1}(Q_z(0)/F)^2$. The numerical replay must include `check.py` for these inputs.

By the section formula proved in [INTEGRAL.md](INTEGRAL.md), every nonzero dual vector has squared length at least $d_*=P_{n-1}/d_n$. Indeed we may first divide out any integer content and then use the perpendicular section of the primitive vector. No integrality assumption on $L$ is needed here.

## Two tests for many exceptional lines

Each test uses the Fourier convention and normalized Laguerre polynomials of [PROOF.md](PROOF.md). The coefficient vectors in its JSON file are $f,g$, the scale is $\sigma$ (field `s`), and the positive integer cap is $C$ (field `cap`). Use the file's own values separately in each test. In both tests we exhibit a real even Schwartz function $\Phi$, with $\Phi(0)=p>0$, satisfying

$$
\sum_{x\in L}\Phi(x)\ge (2\pi/\sigma)^{n/2} Q_f(0)/\sqrt{d_n},\qquad Q_f(0)>0.
$$

Off the origin the value is nonpositive except possibly on a specified subset of $X$ and its negatives. Everywhere on that subset it is at most $C$. If the subset contains $m$ lines, then

$$
(p+2Cm)^2\ge (2\pi/\sigma)^n Q_f(0)^2/d_n .
$$

[check_round.py](check_round.py) verifies the reverse strict inequality for $m=a_n-1$ or $b_n-1$ as appropriate, using a lower bound for $\pi$ on the right. This proves the claimed counts. The counts come from integer binary search.

### A. Characters far from the dual

Take $r^2=$ `level` $/1000$ in `rounding/roundN.json`. The checker verifies $0<r^2\le9/100$ and $9r^2\le d_*$. For **any** $y$ with $\operatorname{dist}(y,L^*)\ge r$, at least $a_n$ lines in $X$ have $\|x\cdot y\|_{\mathbb R/\mathbb Z}>1/25$.

Use $\Phi(x)=F_f(x)+F_g(x)\cos(2\pi x\cdot y)$, with $p=P_f(0)+P_g(0)$. Check $Q_f\ge0$ on $[0,\infty)$ and $Q_g\ge0$ from $4\pi^2r^2/\sigma$ onwards. The ordinary and shifted Poisson formulae give the lower bound. For $t=\sigma q(x)$ put $J(t,v)=P_f(t)+v P_g(t)$. The tests are

$$
J(t,1),J(t,121/125)\le0\quad(t\ge4\sigma),\quad
J(t,-1)\le0\quad(t\ge10\sigma),\quad
J(t,-1)\le C e^{t/2}\quad(4\sigma\le t\le10\sigma).
$$

If the distance of $x\cdot y$ to an integer is at most $1/25$, the cosine is at least $1-(2\pi/25)^2/2>121/125$. Linear interpolation in $v$ gives precisely the required upper bounds.

### B. Projections in every direction

For **any** unit vector $u$, at least $b_n$ lines in $X$ satisfy $|u\cdot x|>2/5$. This second test uses `rounding/widthN.json`. Write subscripts $n,n+4$ explicitly for the two Laguerre bases. Set $t=\sigma q(x)$, $v=\sigma (u\cdot x)^2$ and

$$
J(t,v)=P_{f,n}(t)+(v-t/n)P_{g,n+4}(t),\qquad
\Phi(x)=e^{-t/2}J(t,v).
$$

Here $p=P_{f,n}(0)$. At frequency $y$ the transform equals $(2\pi/\sigma)^{n/2}e^{-T/2}$ times

$$
Q_{f,n}(T)-(V-T/n)Q_{g,n+4}(T),\quad
T=4\pi^2 q(y)/\sigma,\qquad V=4\pi^2 (u\cdot y)^2/\sigma .
$$

To see the change of dimension and sign, let $H(x)=(u\cdot x)^2-q(x)/n$. Differentiating the Gaussian transform twice, the trace terms cancel since $H$ is harmonic. For $c>0$ the transform of $\sigma H(x)e^{-c q(x)/2}$ equals $(2\pi/c)^{n/2}(-4\pi^2\sigma/c^2)H(y)e^{-2\pi^2q(y)/c}$. In the Laguerre generating function set $c=\sigma(1+w)/(1-w)$. The factor $(1-w)^{-n/2-2}$ combines with the powers of $c$ to give $(1+w)^{-n/2-2}$, a minus sign and the factor $4\pi^2H(y)/\sigma$. Coefficient comparison gives the formula.

At every $T\ge4\pi^2 d_*/\sigma$ check nonnegativity at $V=0,T$. Interpolation and the dual minimum bound justify retaining just the origin in Poisson summation. The physical tests are

$$
J(t,0),J(t,4\sigma/25)\le0\quad(t\ge4\sigma),\quad
J(t,t)\le0\quad(t\ge10\sigma),\quad
J(t,t)\le C e^{t/2}\quad(4\sigma\le t\le10\sigma).
$$

Since $0\le v\le t$, these imply the claimed exceptional set and cap. In both tests the exponential on the right of a cap inequality is replaced by its lower Taylor sum through degree 100. All ray endpoints involving $\pi$ are decreased using $3.14159$. The tests use exact polynomial arithmetic.

## From the counts to an integral form

Assume fewer than $k$ lines have at least $k$ violations each. Let $G$ consist of the remaining lines, each having fewer than $k$ violations, so $|X\setminus G|<k$.

**Generation.** The chosen representatives of $G$ generate $L$ over $\mathbb Z$. Otherwise take $y\notin L^*$ pairing integrally with $G$. Such a $y$ exists by strict inclusion of duals for a proper full-rank sublattice, or by taking a sufficiently short nonzero perpendicular vector in the lower-rank case. By A the distance $e$ from $y$ to $L^*$ is in $(0,r)$ since every violation is outside $G$. Subtract a nearest dual vector and multiply the residual by $\lceil r/e\rceil$. This new vector still pairs integrally with $G$, has length in $[r,2r)$, and has distance at least $r$ from every dual vector by the dual minimum $3r$. This contradicts A.

**Rounding on $G$.** For each $x\in G$, test A supplies $u_x\in L^*$ with $e_x=x-u_x$ of length less than $r$. For $y\in X$ we have

$$
|e_x\cdot y| < (3/10)\sqrt{10}<1-1/25 .
$$

Whenever $(x,y)$ is not a violation, integrality of $u_x\cdot y$ therefore implies $|e_x\cdot y|\le1/25$. If $e_x\ne0$, apply B to $e_x/|e_x|$. At least one of its $b_n$ witnesses is among the nonviolations for $x$. This gives $|e_x|<(1/25)/(2/5)=1/10$.

Now $|e_x\cdot y|<\sqrt{10}/10<1/2$ for every $y\in X$, including all exceptional partners. For $x,y\in G$, the integers $u_x\cdot y$ and $u_y\cdot x$ agree because each is the unique nearest integer to $x\cdot y$. Thus $x\mapsto u_x$ extends to a symmetric real linear operator $A$. Indeed any linear relation among the $x$ gives a relation among the $u_x$ on pairing with all $y\in G$, which span by generation. Moreover $AL\subseteq L^*$.

**Perfection.** Take a unit eigenvector $w$ of the symmetric operator $I-A$ for an eigenvalue $\lambda$ of largest absolute value. Test B gives $x\in G$ with $|w\cdot x|>2/5$ since fewer than $k$ lines were removed. Consequently

$$
|\lambda|\,|w\cdot x|=|w\cdot e_x|<1/10,\qquad \|I-A\|_{\rm op}<1/4 .
$$

For every minimal vector $x$ the integer $x\cdot Ax$ then differs from 4 by strictly less than 1. It equals 4, including for any minimal vectors outside $G$. Perfection forces $A=I$ by the spanning condition. Hence $L\subseteq L^*$ and [the integral argument](INTEGRAL.md) applies, giving case 1.

## What remains open

Existence of a minimizer follows from Mahler compactness after rescaling to covolume 1. Along a minimizing sequence the covolumes are bounded above, bounded below by the volume of a unit ball and the nonzero lengths are at least 2. At a minimizer lack of perfection would give a nonzero symmetric $T$ vanishing as a quadratic form on all minimal vectors. Both $I\pm\epsilon T$ would preserve the length constraints for sufficiently small $\epsilon>0$ by discreteness of the next length and uniform relative control. Their determinants multiply to $\det(I-\epsilon^2T^2)<1$, contradicting minimality. Thus a counterexample to record optimality yields a perfect counterexample.

It remains to exclude case 2 for perfect contenders of smaller determinant. One concrete sufficient target is an upper bound below $k^2$ for the ordered violation count. An average estimate that allows more violations does not give that conclusion. No exclusion of case 2 is asserted here.
