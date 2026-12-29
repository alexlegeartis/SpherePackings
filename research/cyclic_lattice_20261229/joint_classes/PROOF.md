# An upper bound from joint constraints on outputs

**Theorem.** For every full rank Euclidean lattice in any dimension listed in [results.csv](results.csv), its packing density is strictly below the decimal in the column `upper`. We use no hypothesis about integrality, perfection, the number of lengths, or the dual minimum.

This is a computer-assisted argument. We use the [Fourier conventions, geometry and angular inequality](../PROOF.md) of the previous bound, based on [Urban's cyclic argument, Proposition 4](https://github.com/JUrban/hl-bw16-optimality/blob/6ed79913de70222b8ecdb5f67316003f019eb290/papers/lattice.pdf). We replace the previous scalar prices with quadratic forms on the full list of sufficiently short lines in each class. The same proof works with only lengths in a class and with angles included. The two 23-dimensional controls in [the replay](REPLAY.txt) illustrate these choices.

## A pair of outputs determines its input

Normalize the squared minimum to 4. Set $r_x=|x|^2/4$, $D=\operatorname{covol}(L)^2$, $N=2^n-1$. A line denotes the pair of opposite nonzero lattice vectors $\{\pm x\}$, with multiples counted separately. Lines with $r_x<2$ are short. All others are long. Signs are immaterial modulo $2L$.

There are $N$ nonzero classes. The zero class has $r_x\ge4$. For two distinct lines in a class both half-sums and half-differences are nonzero lattice vectors. The two original parameters therefore sum to at least 4. In particular there is at most one short line per class.

For two distinct short lines of parameters $r,s$ the outputs are the lines of $x-y,x+y$. They are in a common nonzero class. In increasing order their parameters are

$$
a=r+s-2\sqrt{rs}\,|\cos\angle(x,y)|,\qquad b=2(r+s)-a.
$$

They are different lines even if $a=b$. Taking half-sums and half-differences inverts the operation on unordered pairs of lines. If both outputs have parameters at most $2+\tau$ with $0<\tau<1$, their inverse pair is short, since the two input parameters sum to at most $2+\tau<3$ and each is at least 1.

When $a<2$, the three short lines of $x,y,x-y$ (after choosing signs) form a triangle. Any two recover the third as their short output. These pairs partition into triples, with the three cyclic permutations of $r,s,a$. Each larger output $b$ occurs in at most one pair with a short output. Its class determines that short companion uniquely and the pair determines its inputs. This remains true above the cutoff. Every long line of parameter at most $2+\tau$ in a class with a short line occurs in exactly one such triple. These facts allow a diagonal term for a long line to be counted once, while every pair containing it is counted separately.

## Class forms

Use the normalized Gegenbauer polynomials $C_j$ of [the angular inequality](../PROOF.md#angular-inequality). Write $Y_j$ for their unit vector feature maps, so $\langle Y_j(v),Y_j(w)\rangle=C_j(v\cdot w)$ on the sphere. In particular $C_2(t)=(nt^2-1)/(n-1)$.

Use the following column $u$ with a short block of size $k_s$ and a long block of size $k_l$. Write $T_i$ for the Chebyshev polynomials and $t=(r-2)/\tau$ on the long interval. The parameter $w$ is a positive integer.

$$
u(r)=
\begin{cases}
((T_i(2r-3))_{0\le i<k_s},0)&1\le r<2,\\
(0,((1-t)^w T_i(2t-1))_{0\le i<k_l})&2\le r\le2+\tau,\\
0&r>2+\tau .
\end{cases}
$$

For a nonzero class $c$ consider the sum of two nonnegative terms

$$
\frac12 (1,U_c)^\top B(1,U_c)
+\frac12\left\|\sum_{x\in c}\frac{r_x}{2}\, A^{1/2}u(r_x)\otimes Y_2(x/|x|)\right\|^2,
\quad U_c=\sum_{x\in c}u(r_x),
\quad B=\begin{pmatrix}h&l^\top\\ l&M\end{pmatrix}.
$$

Each sum takes one representative per line. Both $B$ and $A$ are positive semidefinite. The constant term is $h/2$. The single-line term, with short and long branches denoted by $E_s,E_l$, is

$$
E(r)=l^\top u(r)+\tfrac12u(r)^\top M u(r)+\tfrac18 r^2 u(r)^\top A u(r).
$$

The cross term of two outputs is

$$
J(a,b;r-s)=u(a)^\top M u(b)+
\frac{n(r-s)^2-ab}{4(n-1)}\,u(a)^\top A u(b).
$$

Indeed the squared cosine of the outputs is $(r-s)^2/(ab)$ since their inner product is $\pm4(r-s)$. All nonzero cross terms arise from the short input pairs just described.

This is how different triangles interact. If a short output $z$ has several long companions, their weights are added **before squaring** in its class. Their pair terms are available through the inverse map, including the angle between the companions. At parameter 2 alone the order-two test on an indicator gives $J_8-2W/(n-1)\ge0$, with $J_8$ the number of lines of squared length 8 and $W$ the number of orthogonal minimum pairs. This recovers one of the [earlier counting inequalities](../windows23/README.md#two-additional-inequalities-valid-for-lattices). The computed forms use polynomial weights on intervals.

### Optional reduction on classes without a short line

For `occupied23.json` write $B=B_*+\sum_i F_i B_i F_i^\top$ with $B_*,B_i$ positive semidefinite. The map $F_i^\top$ discards the constant, keeps the short block and contracts the long block to one scalar, the sum of $\psi_i$ on the class. The three functions on the long interval are $(1-t)^w$ times $1,t,t(1-t)$, extended by zero. In the long Chebyshev basis the three contractions have leading coefficients $(1,0,0),(1/2,1/2,0),(1/8,0,-1/8)$ respectively. Further coefficients vanish.

In a class with no short line the contribution from $B_i$ is $\tfrac12 (B_i)_{ll}(\sum\psi_i)^2$, where $ll$ denotes its last diagonal entry. Since $\psi_i\ge0$, we may subtract the sum of individual squares from this square of a sum. The remaining cross terms are nonnegative. Thus in these classes use

$$
E_e(b)=E_l(b)-\tfrac12\sum_i(B_i)_{ll}\psi_i(b)^2
$$

for the long diagonal. Keep $E_l$ for the long lines in triangles. In records without this decomposition put $E_e=E_l$. This version distinguishes representations sharing a short line from pairs in classes without one. For example, a single indicator on short outputs and one nonnegative companion weight tests a square of their weighted multiplicities even when the remaining long lines have unknown class assignments.

## Inequalities and summation

Use $P_z,Q_z$ and $F_z$ as in [the Fourier conventions](../PROOF.md#common-conventions) with $\sigma=S/4$. Set $H(r)=2N e^{-Sr/2}P_z(Sr)$. Require $Q_z\ge0$ on $[0,\infty)$ and $Q_z(0)>0$. Use the [global forms](../PROOF.md#angular-inequality) on short lines with kernel $K$, single-line term $D_0$ and constant $g/2$. Their total is nonnegative. Take $\epsilon\ge0$.

The required scalar inequalities are

$$
H(r)+D_0(r)+E_s(r)\le\epsilon\quad (1\le r<2),\qquad
H(b)+E_e(b)\le0\quad (b\ge2).
$$

For $1\le r,s<2$ let $b=2(r+s)-a$ and require

$$
K(r,s,a)+J(a,b;r-s)\le0 \qquad (2\le a\le r+s),
$$

$$
\sum_{\rm cyc}\big[K(r,s,a)+H(b)+E_l(b)+J(a,b;r-s)\big]\le0
\qquad (1\le a<2).
$$

Recompute $b$ and the difference of the first two arguments in each rotation of $(r,s,a)$.

Add all nonzero-line $H$ terms to the global and per-class nonnegative forms, including the optional reduction. The pair tests account for every short input pair and every nonzero class cross term. The triangle test also uses each long diagonal paired with a short companion, exactly once. Every unpaired long line within support is in a class without a short line. Outside support only $H$ is needed for such unused lines, including the zero class. All remaining single-line terms satisfy the scalar tests. There are at most $N$ short lines. Removing the nonnegative forms gives

$$
\sum_{\{\pm x\}} H(r_x)\le N(\epsilon+h/2)+g/2.
$$

Poisson summation at zero and the nonnegative Fourier transform now give

$$
\frac{(8\pi/S)^{n/2}Q_z(0)}{\sqrt D}
\le \sum_{x\in L}F_z(x)
\le P_z(0)+\epsilon+h/2+g/(2N)=F.
$$

Consequently the ordinary density satisfies

$$
\Delta(L)\le \frac{(S/8)^{n/2} F}{\Gamma(1+n/2)\,Q_z(0)} .
$$

## Verification details

[verify_joint.py](verify_joint.py) reads integers. Fields `forms` are the global forms, `classes` are $B,A$ in that order, `occupancy` holds the optional $B_i$, `ks` is $k_s$, `power` is $w$, `width` is $100\tau$, and `pad` is $\epsilon$. All matrix and radial coefficients and the pad use the same homogeneous scale. `S` is the scale parameter in $H$. An exactly zero matrix is permitted. Every other matrix and the optional residual $64B_*$ pass integer positive-pivot tests.

The [earlier arithmetic audit](../PROOF.md#audit-of-the-finite-tests) explains the exact Laguerre polynomials, unbounded rays, exponential remainder estimates, tensor arithmetic and outward decimal rounding. The changes here are as follows.

* Scalar tests use the degree 160 Taylor polynomial for $\exp(Sr/2)$ and an error bound at the right endpoint of each interval. The short branch is checked up to its left limit at 2. At 2 the long branch applies. Beyond $2+\tau$ the polynomial $-P_z$ is checked on the ray.
* For two long outputs put $a=2+(r+s-2)v$ for $0\le v\le1$. Multiply by $(rs)^p$, with $2p$ the highest global harmonic order. Outside support the test can remove the nonnegative global factors $(2-r)(2-s)$. Inside support the test uses the full global polynomial plus the class cross term.
* Multiply the triangle sum by $(rsa)^p$. The sum is symmetric. Start with the 120 boxes of side $1/8$ with nondecreasing interval indices. Of the three larger outputs only $2(r+s)-a$ can be in support when $a$ is in the last interval. The other two parameters are at least $3-1/8>2+\tau$ by the interval ordering, including ties. All three radial terms use the degree 14 upper polynomials of the earlier audit.
* In each case `box` handles two polynomial branches. It discards a branch only if the corresponding subdomain is absent or the Bernstein upper coefficients are all nonpositive. Otherwise it bisects. At the cutoff both polynomials give the required sign independently because all terms involving $u(b)$ vanish. Intermediate Bernstein rounding is upwards. An unresolved box aborts verification.

The exact replay uses neither the sampled search grid nor a numerical solver. It is a check of the displayed inequalities for the stored data. The mathematical reduction and software remain open to independent review.
