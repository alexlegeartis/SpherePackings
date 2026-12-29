# Exact 23-dimensional bound with a design in the minimal shell

**Proposition.** Scale a 23-dimensional lattice $L$ to minimum squared length 4. Suppose that among its shortest vectors there is an antipodal spherical 7-design with $N$ antipodal pairs. Suppose either **$N$ is odd** or **the reduced denominator of the Gram determinant is not a multiple of $3^{23}$**. The design already implies rationality of the Gram determinant. Then

$$
D=\det\operatorname{Gram}(L)\ge4,\qquad
\Delta(L)\le \frac{\pi^{23/2}}{2\Gamma(25/2)} .
$$

Equality is attained by the laminated section $\Lambda_{23}$. The hypotheses do not require integral pairings in $L$, generation by the shortest vectors, or a design on the *whole* shell. The design is unweighted. Its points, divided by 2, must average each polynomial of total degree at most 7 as on the unit sphere.

This is a **conditional sharp packing result**. It leaves open whether every global optimum has the stated property. The same issue would arise if one assumed high symmetry of the optimum. Perfection alone does not provide these moment equations.

The starting point is the dual moment method of [G. Nebe and B. Venkov, sections 3–4](https://www.math.rwth-aachen.de/~Gabriele.Nebe/papers/bannai.pdf). We give the argument in full for this particular density question. We use the new all-lattice density estimate to restrict the dual minimum and then arithmetic of the multiplicity to restrict a determinant. [check_design23.py](check_design23.py) checks the finite arithmetic. The bound in rank 23 requires a separate replay of [check.py](check.py).

## 1. Two preliminary bounds

Put $\Gamma=L^*$. For any lattice with minimum at least 4 in rank 23, the determinant inequality in [PROOF.md](PROOF.md) gives $D>14/5$. Let $r$ be the minimum squared length of $\Gamma$. Rescaling $\Gamma$ to minimum 4 gives

$$
(4/r)^{23}/D>14/5,\qquad r<15/4,
$$

since $(14/5)^2(15/16)^{23}>1$.

Let $X$ contain one representative per pair in the design and put $N=|X|$. All distinct lines have absolute cosine at most $1/2$. For the even polynomial

$$
f(t)=t^2(t^2-1/16)^2(t^2-1/4),
$$

all five coefficients in the normalized Gegenbauer basis in dimension 23 are positive, with constant coefficient $f_0=1823/153676800$. The recurrence in [PROOF.md](PROOF.md) suffices to check this. Summing over ordered pairs gives $N^2 f_0\le N f(1)$ by positivity of the kernels and the sign off the diagonal. Thus $N\le101300625/1823<575\cdot97$.

## 2. Dual minimum and cardinality

For $v\in\Gamma$, $s=q(v)$, the integers $t_x=v\cdot x$ satisfy the three identities

$$
M_2=\sum_{x\in X}t_x^2=\frac{4N}{23}s,\qquad
M_4=\frac{48N}{23\cdot25}s^2,\qquad
M_6=\frac{960N}{23\cdot25\cdot27}s^3.
$$

These are the spherical moments, obtained for example by separating the radius and direction of a standard Gaussian. Every value of $s$ is rational by the first identity. For every integer $t$, $t^2(t^2-1)(t^2-4)$ is nonnegative and divisible by 360. Indeed it is $t$ times five consecutive integers centered at $t$, whose product is a multiple of 120. There is a second factor of 3 either in $t$ or from a second multiple of 3 in the five integers. Thus

$$
H(s)=\frac{M_6-5M_4+4M_2}{360}
=\frac{2N}{575\cdot81}s(4s-15)(s-3)\in\mathbb Z_{\ge0}.
$$

Take a shortest nonzero $v$ of $\Gamma$. As $r<15/4$, $H(r)\ge0$ forces $r\le3$. Then $|v\cdot x|\le3$ by integrality and Cauchy–Schwarz. If $r<3$, the positive integer $h=H(r)$ counts the lines with absolute pairing 3. Orient them positively. The sum $b$ of the resulting $h$ vectors has

$$
9h^2\le r q(b)\le r\big(4h+2h(h-1)\big).
$$

The last step uses the off-diagonal bound $x\cdot y\le2$. Thus $h\le 2r/(9-2r)<2$ and $h=1$. The sum $\sum_{x\in X}t_x(t_x^2-1)(t_x^2-4)x$ is proportional to $v$ by differentiating the moment identities with respect to the real vector $v$. The identities hold on the entire real space. Only the single line with pairing 3 contributes, so $v$ is parallel to it. This gives $r=9/4$, whence $H(r)=1$ yields $N=2300$, so this case has $N=575\cdot4$.

In the remaining case $r=3$ the integer $(M_4-M_2)/12$ at this minimum equals $11N/575$. As $11$ and $575$ are coprime, **both cases** give $N=575u$ with a positive integer $u\le96$.

## 3. Restricting every squared norm in the dual

For each $v\in\Gamma$ the following numbers are integers.

$$
100u s,\qquad 48u s^2,\qquad (320u/9)s^3,\qquad
(2u/81)s(4s-15)(s-3).
$$

Write $s=a/d$ in lowest terms with $d>0$. The first and third tests imply $d\mid100u$ and $d^3\mid\operatorname{num}(320u/9)$, where the numerator is reduced. In particular $d<32$. A factor of 5 in $d$ would require $125\mid u$ by the last test since $a(4a-15d)(a-3d)$ is prime to 5 in that case. No prime at least 7 can divide $d$ since $u<97$. The exponent of 3 in the reduced numerator of $320u/9$ is at most 2. Consequently $d$ is a power of two.

**A restriction independent of parity.** If $u\ne81$ then $81\nmid u$ because $1\le u\le96$. The last test implies $3\mid a$ for every $s=a/d$. Indeed, if $3\nmid a$ then $a(4a-15d)(a-3d)$ has no factor of 3. Every dual squared norm is therefore in $3\mathbb Z[1/2]$. Polarization puts every dual pairing there as well. In a basis of $\Gamma$ this gives
$$
1/D=\det\operatorname{Gram}(\Gamma)\in 3^{23}\mathbb Z[1/2].
$$
In lowest terms the numerator of $D$ must then be a power of two and the denominator a multiple of $3^{23}=94143178827$. Thus the second hypothesis in the proposition implies $u=81$. In particular the proposition covers designs of either parity when the Gram matrix at minimum 4 has rational entries with denominators prime to 3.

**The odd case.** Under either hypothesis $u$ is now odd, so $r=3$. The 2-part of $d$ is at most 4 because $d^3\mid\operatorname{num}(320u/9)$. Hence $s=j/4$ for some integer $j$.

The last test now requires $8\mid j(j-15)(j-12)$. Its solutions modulo 8 are $0,4,7$. We have shown

$$
q(v)\bmod 2\ \in\ \{0,1,7/4\}\qquad(v\in\Gamma).
$$

## 4. Some dual squared norm is nonintegral

Suppose all are integral. For $v,w\in\Gamma$ write $a=q(v)$, $b=q(w)$, $t=v\cdot w$ so $2t$ is integral. Put $l=v\cdot x$, $m=w\cdot x$ inside sums over $X$. Polarizing the same three identities gives

$$
\sum lm=100ut,\qquad
\sum(l^3m+lm^3)=48u(a+b)t,\qquad
\sum l^3m^3=(64u/9)(2t^3+3abt).
$$

The last coefficient follows by comparing the cubic power of $z$ in the sixth moment for $v+zw$. Now $9\sum(l^3-l)(m^3-m)$ is divisible by 4, since both factors are even. If $2t$ is odd, the contribution $9\sum lm=900ut$ is 2 modulo 4 and the other terms are 0 modulo 4. This contradicts the divisibility. Thus $\Gamma$ would be integral, giving $\det\operatorname{Gram}(\Gamma)\ge1$, contrary to $1/D<5/14$.

## 5. Index four and the matching determinant

Fix $v$ with $q(v)\equiv7/4\pmod2$. For any $w\in\Gamma$, let $j=4q(w)$ and $k=8v\cdot w$. Both are integers by polarization. For all integers $t$,

$$
j+kt+7t^2\pmod8\ \in\ \{0,4,7\}.
$$

This forces $k$ even. Indeed if $k$ were odd, replacing $t$ by $t+4$ changes the residue by 4 and excludes 7. Then $j$ is divisible by 4 and the residue at $t=2$ would equal 2 modulo 4, impossible.

Let $B=\{w\in\Gamma:v\cdot w\in\mathbb Z\}$. The homomorphism $w\mapsto v\cdot w\bmod1$ has image contained in the quarter-integers modulo 1 and attained order 4 on $v$. Therefore $[\Gamma:B]=4$. For $w\in B$, the residues of $q(w)$ and $q(w+v)$ both belong to the three-element list and differ by $7/4$ modulo 2. This forces $q(w)\equiv0\pmod2$. Thus $B$ is even integral by polarization.

Its determinant $16/D<40/7$ is a positive even integer, because the reduction of an odd-rank even Gram matrix modulo 2 is alternating and singular. It is at most 4. Hence $D\ge4$ as claimed.

There is a further restriction if $D=4$. Then $B$ has determinant 4. If $81\nmid u$, the integer $(2u/81)s(4s-15)(s-3)$ for $w\in B$ forces every $s=q(w)$ to be divisible by 3. By polarization every entry of the Gram matrix of $B$ would be divisible by 3. Thus $u=81$ and the design must have exactly $46575$ lines.

## 6. Attainment

The standard section of the Leech lattice perpendicular to a minimal vector has Gram determinant 4 by unimodularity and the section formula. Its [93150 minimal vectors](https://mathworld.wolfram.com/LeechLattice.html) have integral pairings. They also give an immediate design check. For $p(t)=(16t^2)(16t^2-1)(16t^2-4)$ the normalized Gegenbauer coefficients in degrees $0,2,4,6$ are

$$
64/1035,\quad85888/6003,\quad765952/1395,\quad18743296/8091.
$$

The sum over ordered pairs of lines is $46575\,p(1)$ since all off-diagonal values vanish. This equals $46575^2\,(64/1035)$. The three positive-degree harmonic sums therefore vanish by the addition formula, and the two signs give all odd moments. This is the required 7-design with an odd number of pairs.

**Remaining gap.** Any strictly better lattice would have to avoid all such odd-size antipodal designs among its minimal vectors. Even a single antipodal 7-design there would force $D$ to have a power of two as numerator and a multiple of $3^{23}$ as denominator. No step above forces the existence of a design in a hypothetical optimum or excludes every determinant of that form.
