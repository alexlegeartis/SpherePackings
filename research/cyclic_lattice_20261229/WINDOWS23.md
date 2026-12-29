# A necessary short-vector count for a denser 23D optimum

**Update.** The [stronger 23D tests](windows23/README.md) increase these four thresholds to 5,715, 5,337, 4,853 and 4,243. They also give a limitation of direct upper bounds for these counts and two additional geometric inequalities. The original argument and its certificates remain below.

Normalize the squared minimum to 4, write $q(x)=x\cdot x$ and let $D$ be the Gram determinant. Count one line for each pair $\{\pm x\}$ of nonzero vectors, with distinct multiples counted separately. Define

$$
B_a(L)=\#\{\{\pm x\}\subset L:q(x)\in (4+a,6-a)\cup(6+a,8-a)\}.
$$

**Proposition.** If the 23-dimensional lattice record can be improved, then every global maximizer of the density satisfies all four bounds below.

| $a$ | Lower bound on $B_a$ |
|---:|---:|
| 0.005 | 1753 |
| 0.010 | 1401 |
| 0.015 | 974 |
| 0.020 | 452 |

More precisely, the counts hold for every perfect lattice of squared minimum 4 with $D<4$. There is no assumption on rationality, shell moments or generation. As explained in [ROUNDING.md](ROUNDING.md), a maximizer exists and is perfect. The result gives a restriction on a hypothetical better optimum. It does **not** close the density gap. We do not assert these counts for arbitrary nonoptimal deformations.

## A test for a point far from the dual

Take one representative of each line with $4\le q(x)\le 4+a$ to make a set $X$. Set $r^2=172/1000$. Every nonzero vector in $L^*$ has length at least $3r$. Indeed its primitive perpendicular section in $L$ has rank 22 with Gram determinant at least the rank-22 floor $P_{22}$ from [PROOF.md](PROOF.md). By the section formula this implies a squared dual minimum of at least $P_{22}/D>P_{22}/4\ge 9r^2$.

Let $m$ denote the number in the second column for $a$. We claim that if $B_a<m$, then for each $y$ with $\operatorname{dist}(y,L^*)\ge r$ there are **at least $m$** lines $x\in X$ for which

$$
\|x\cdot y\|_{\mathbb R/\mathbb Z}>3a.
$$

To see this use [windows23.json](windows23.json) and the notation of [PROOF.md](PROOF.md). The coefficient vectors are $f,g$, the scale is $\sigma=$ `s`, the two positive integer caps $C_B,C_X$ are `bad` and `near`, and $c$ is `cos` divided by 10000. Use the function

$$
\Phi_y(x)=e^{-t/2}(P_f(t)+P_g(t)\cos(2\pi x\cdot y)),\qquad t=\sigma q(x).
$$

The [verifier](check_windows.py) checks $Q_f\ge0$ on $[0,\infty)$, $Q_f(0)>0$, and $Q_g\ge0$ from $4\pi^2 r^2/\sigma$ onwards. Ordinary and shifted Poisson summation therefore give

$$
\sum_{x\in L}\Phi_y(x)\ \ge\ (2\pi/\sigma)^{23/2} Q_f(0)/\sqrt D .
$$

On the near interval $[4,4+a]$ the upper bound is zero for cosines in $[c,1]$ and $C_X$ for all cosines. The former interval includes all pairings within $3a$ of an integer because $c\le 1-(6\pi a)^2/2$. On the two intervals defining $B_a$ the cap is $C_B$. Elsewhere off the origin the value is nonpositive.

These assertions follow by interpolation in the cosine. For each endpoint $v$ the verifier checks $P_f(t)+vP_g(t)\le C e^{t/2}$ with the relevant cap $C$, including $C=0$. It replaces the exponential on the right by its lower Taylor sum through degree 100 for $t\ge0$ and checks polynomial signs on closed intervals and rays by exact Bernstein subdivision. It uses $3.14159<\pi<22/7$ in the safe directions as in [ROUNDING.md](ROUNDING.md).

If at most $m-1$ lines were exceptions in $X$, the sum would be at most $p+2(m-1)(C_B+C_X)$ where $p=P_f(0)+P_g(0)>0$. The checked strict inequality

$$
(p+2(m-1)(C_B+C_X))^2<(2\pi/\sigma)^{23}Q_f(0)^2/4
$$

contradicts the lower bound. This proves the claim.

## From the count to an integral form

Assume $B_a<m$. The set $X$ generates $L$. Otherwise some $y\notin L^*$ pairs integrally with $X$. Subtract a nearest dual vector and use the claim to obtain a residual with length $e\in(0,r)$. Multiplying by $\lceil r/e\rceil$ preserves integral pairings and gives length in $[r,2r)$. Every nonzero dual vector has length at least $3r$, contradicting the claim.

Fix $x\in X$. For $z\in X$ other than $x$, choose its sign so $x\cdot z\ge0$. If $x-z$ is outside the two intervals counted by $B_a$, the formula

$$
2x\cdot z=q(x)+q(z)-q(x-z)
$$

puts $x\cdot z$ within $3a/2$ of an integer. Indeed $q(x-z)$ lies within $a$ of 4 or 6, or it is at least $8-a$. The diagonal also meets this condition. The exceptional $z$ inject into the lines counted by $B_a$ via $z\mapsto\{\pm(x-z)\}$. If two distinct representatives gave one line, they would have the form $x\pm w$ with $w\ne0$, impossible since the average of their squared norms would be $q(x)+q(w)\ge8$.

Apply the claim to both $x$ and $2x$. Each has fewer than $m$ exceptional partners at tolerance $3a$, so both are within $r$ of the dual lattice. Write $e_x=x-u_x$ with $u_x\in L^*$ and $|e_x|<r$. The dual vector within $r$ of $2x$ must be $2u_x$, since its difference from $2u_x$ would otherwise be a nonzero dual vector shorter than $3r$. Thus $|e_x|<r/2$.

Now $|e_x\cdot z|<(r/2)\sqrt{4+a}<1/2$ for every $x,z\in X$, even for exceptional pairs. Hence $u_x\cdot z=x\cdot u_z$ since both integers round $x\cdot z$ to its nearest integer. As $X$ generates $L$, this defines a symmetric real linear operator $A$ by $Ax=u_x$ with $AL\subseteq L^*$. Any relation on the $x$ gives the same relation on the $u_x$ after pairing with every $z\in X$, which proves well-definedness.

For each minimal vector $x$, $x\cdot Ax=4$ by rounding. Perfection implies $A=I$. In particular $L$ is integral, and even since it is generated by $X$ with $x\cdot Ax=4$ also on the rest of $X$. The even rank-23 result of [Kedlaya, Theorem 1.1(a) and Table 1](https://arxiv.org/pdf/2612.34060) gives $D\ge4$, a contradiction.

## Reproduction

Run `sh verify.sh` to check all the numerical inputs, including the rank-22 determinant floor. The [four extra records](WINDOWS23.txt) can be checked separately with `python3 -B check_windows.py`. [find_windows.py](find_windows.py) searches for candidate coefficients with SciPy and the search dependencies in [README.md](README.md). Only the stored records and exact checks enter the proof.
