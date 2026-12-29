# A face-centered cubic lift of five E7 blocks in dimension 39

Project entry of 2026-12-29. This construction starts with the 35-dimensional code lattice used for the [38D triangular lift](../e7_triangular38_20261212/). It uses no 48-dimensional lattice. The squared minimum is **8**, the Gram determinant is **$27\cdot2^{26}$** and the number of minimum vectors is **538,768**. The center density is

$$
\delta=\sqrt{8192/27}=17.418593726458\ldots
$$

This reaches **94.87634%** of the 39D [Dorofeev–Sun–Wang density](https://arxiv.org/html/2607.20359v4), $18.359259484189\ldots$. The construction attains the upper bound proved below for a specific family of lifts. It leaves the global lower bound unchanged.

## Files and replay

[gram_times_four.json](gram_times_four.json) is a stand-alone integral Gram matrix of squared minimum 32. Divide the matrix by four for the normalization used here. [basis.json](basis.json) lists twice the horizontal coordinates followed by four ordinary vertical coefficients. The checker uses Python 3.10+, NumPy, SymPy and the local block routines in `../e7_triangular38_20261212/verify.py`. The optional upper bound also uses a C++17 compiler with OpenMP.

```sh
python3 verify.py
OMP_NUM_THREADS=8 python3 verify.py --bound
```

## Reconstructing the lattice

In each copy of $E_7$ use a simple-root Gram of diagonal 2 and entries $-1$ on edges $01,02,23,04,45,56$, zero otherwise. Identify the parity vector of each block with the binary sum of the columns $1,7,8,27,38,44,82$ selected by a seven-bit label $(x,e)$, with $x$ in the low six bits. This map, `phase`, is invertible. Interpret $x$ in $\mathbb F_{64}$ with binary modulus $t^6+t+1$. For slopes $\alpha=(0,1,14,15,22)$ let $H\subset E_7^5$ be the kernel of

$$
\left(\sum_i x_i,\ \sum_i\alpha_i x_i,\ \sum_i e_i\right).
$$

The map has rank 13 by the first two slopes, so $\det H=2^{31}$. Store the three outputs as successive fields of 6, 6 and 1 bits in an integer syndrome $s$. For $s=(x,y,e)$, take the integral lift $p(s)$ with parity labels $(x+y,e)$ in the first block and $(y,0)$ in the second, other blocks zero. Use zero-one coordinates for these parity vectors.

The four-dimensional orthogonal factor has Gram
$$
V=\frac14\begin{pmatrix}
2&0&0&0\\0&6&3&3\\0&3&6&3\\0&3&3&6
\end{pmatrix}.
$$
It consists of a line and a face-centered cubic lattice. To the four basis vectors add horizontal shifts $m/2+p(s)$, where each entry of $m$ encodes seven literal coordinate bits with the lowest bit first.

| $m$ | $s$ |
|---|---:|
| 82, 82, 82, 82, 82 | 3036 |
| 86, 10, 52, 104, 41 | 434 |
| 19, 19, 19, 19, 19 | 7116 |
| 39, 123, 69, 25, 88 | 1606 |

These four lifts together with $H$ generate the packing. The vertical determinant is $27/32$. The search looked for the other three shifts as vertices of a tetrahedron with the origin. Each edge needed horizontal squared distance at least $13/2$ at level zero, 6 after either unit step on the extra axis, and $9/2$ after two steps. The verification checks all levels, including longer edges.

## Minimum and contact verification

An exact rational triangular decomposition enumerates each $E_7$ residue modulo $4E_7$ through squared norm 32. This supplies every local minimum and its multiplicity in doubled coordinates. For a vertical coefficient vector, use the four specified shifts and minimize the sum of five local costs subject to syndrome zero. Dynamic programming stores the minimum and the number of minimizers for each of the 8,192 possible syndromes, adding a block by XOR convolution. Four times each shift lies in $H$. For the horizontal zero layer split according to the first nonzero parity block and separately count nonzero vectors of $2E_7^5$.

For vertical coefficients $(i,j,k,l)$ the squared norm multiplied by four is
$2i^2+3(j^2+k^2+l^2+(j+k+l)^2)$. This gives the finite search box $|i|\le4$, $|j|,|k|,|l|\le3$. The contributions to the minimum shell are

| Four times vertical squared norm | 0 | 2 | 6 | 8 | 12 | 14 | 24 | 32 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Vectors | 269,766 | 135,168 | 79,168 | 53,392 | 544 | 704 | 24 | 2 |

## Scope of the upper bound

Keep $H$ fixed. Place **one full translate** of $H$ over every site of any rank-four Euclidean lattice $V$. Allow shifts in $(\tfrac12 E_7^5)/H$. Write $\mu$ for the squared minimum. The center density cannot exceed $\sqrt{8192/27}$ in either of the following settings.

* The shifts are additive up to a global translation, at any radius.
* The shifts are arbitrary functions of the site and $\mu\ge7$.

The proof has two parts. A finite computation bounds possible triples of shifts. A three-dimensional reduction then bounds the determinant of the vertical lattice. Throughout, determinants refer to Gram matrices.

### The forbidden triangles

Write a shift as a fractional mask divided by two plus an integral vector. For a fixed mask, maximize the squared distance to $H$ over all integral syndromes. All distances are half-integral. The maximum over all masks is $15/2$. Exactly 46,379 masks have maximum at least $13/2$, of which 316 have maximum at least 7. Call these sets $A$ and $B$. The checker proves $(A+A)\cap B=\varnothing$, with addition here meaning bitwise XOR. Consequently no three shifts have two horizontal squared separations at least $13/2$ and the third at least 7.

Here are the details of the finite reduction used by [verify.py](verify.py) and [masks.cpp](masks.cpp).

1. Express masks and integral labels in `phase` coordinates. The local table $d(b,y)$ gives four times the minimum for fractional mask $b$ and integral label $y$. The subfield $F=\mathbb F_8$ consists of $0,1,14,15,22,23,24,25$. Write $\mathbb F_{64}=F+tF$. The maps $(x,y)\mapsto(y,x+by)$ for $b\in F$ include the swap and generate both elementary shears, hence $\mathrm{SL}_2(F)$.
2. For each such map $T$, use $P(x,e)=(Tx,e+q(x)+q(Tx))$ with $q(x)=\lfloor d(0,(x,0))/8\rfloor\bmod 2$. Check additivity, bijectivity and commutation of $T$ with the slopes. For every $b$ find an offset $o_b$ satisfying $d(Pb,Py+o_b)=d(b,y)$ for all $y$. The last-bit correction is linear in $x$, so its sum depends only on the first syndrome field. The first two fields transform by $T$. The fixed offsets translate the resulting syndromes. Thus this action preserves the maximum over syndromes.
3. Put the slope-zero block last. Among the first four field entries send the first nonzero one to 1 and the first independent one to $ct$ for $c\in F^\times$. This is possible by matching the determinant of the ordered independent pair. Enumerating all remaining entries and high bits gives 540,816 prefixes. The fifth mask is unrestricted.
4. Compute the minimum for every syndrome of each prefix. Each last mask has an integral label of cost at most six in doubled coordinates. Testing this label first is a bijection on target syndromes, so only prefix costs at least 20 can reach total cost 26. Minimize over all remaining last labels wherever the current upper bound can still matter. The local maximum cost is 24, so all four-block minima are at most 96 and byte arithmetic is safe. Expand the surviving tuples under the generators and check the XOR condition directly.

At $\mu=8$, a vertical squared length below $3/2$ requires horizontal squared distance at least 7. One below 2 requires at least $13/2$. Therefore **a triangle of sites cannot have one squared side below $3/2$ and the other two below 2**.

### Vertical determinant lemma

Assume this triangle condition. If $a$ is the squared minimum of $V$, then $a\ge1/2$ by the triangle $0,v,2v$. In dimension four one always has $\det V\ge(3/4)^6a^4$. Indeed projecting along a shortest vector leaves a lattice of squared minimum at least $3a/4$ because one can reduce the longitudinal coefficient into $[-1/2,1/2]$. Repeat in each smaller dimension. This bound suffices for $a\ge3/2$.

For $1/2\le a<3/2$ project along a shortest vector to a three-dimensional lattice $T$. Then $\det V=a\det T$. A projected nonzero vector of squared norm $s$ has adjacent lifts with longitudinal coefficients of absolute values $z,1-z$ for $0\le z\le1/2$. Their difference is the chosen shortest vector. The triangle condition and the minimum give

$$
s\ge\max\{a-az^2,2-a(1-z)^2\}\ge
L(a)=\begin{cases}2-a&a\le1,\\2-1/a&a\ge1.\end{cases}
$$

Define $h=7/4-a/4-1/(16a)$ and $b=3-a-1/(4a)$. If $s<h$, the second inequality inside the maximum gives $z<1/2-1/(4a)$, so the shorter lift has squared length below $3/2$. For any two such projected vectors, each nonzero sum or difference must have squared length at least $2-4a(1/2-1/(4a))^2=b\ge h$, by applying the triangle condition to their lifts.

Choose four vectors $v_0,\dots,v_3$ summing to zero, any three a basis of $T$, with all pair products nonpositive. To obtain these, whenever $v_i\cdot v_j>0$, negate $v_i$, keep $v_j$ and add the old $v_i$ to both others. This preserves the basis property and decreases the sum of squared lengths by $2v_i\cdot v_j$, so it terminates. Put $p_{ij}=-v_i\cdot v_j\ge0$. The squared length of a subset sum is the sum of the $p_{ij}$ across the cut separating the subset and its complement.

Represent the seven cuts by the nonempty subsets of indices $0,1,2$ encoded by bits $1,2,4$. For two different cuts the XOR cut is a sum or difference up to sign unless both belong to $\{3,5,6\}$. Mark the cuts of squared length below $h$. Impose floor $L$ on marked cuts, $h$ on the others, and $b$ on every forced XOR of a marked pair. Reject a pattern if a forced XOR is marked. Dropping upper bounds leaves 69 patterns.

[geometry.py](geometry.py) checks the remainder with exact rationals. On each interval $[1/2,1]$ and $[1,3/2]$ all three floors are concave. Their endpoint chords give weaker linear inequalities. Together with nonnegativity we have 13 inequalities on the six $p$ variables for a fixed $a$. A vertex in seven variables has six tight inequalities independent in the $p$ coordinates. For each of 1,080 invertible choices, solve for $p$ as an affine function of $a$ and clip to the feasible interval. Check both endpoints. Every Gram matrix is positive definite because all nontrivial cuts are positive, so the associated weighted graph is connected. The logarithm of the determinant of the block diagonal matrix with blocks $a$ and the Gram of $T$ is concave. Recession directions only increase edge weights and add positive semidefinite forms. Thus the vertex test proves $\det V\ge27/32$. The displayed vertical lattice attains equality.

### Other radii

For $7\le\mu\le8$ put $\tau=8-\mu$ and divide the vertical squared lengths by $c=1-2\tau/3$. The same triangle condition holds in these scaled lengths, since $(3/2)c=3/2-\tau$ and $2c\le2-\tau$. The density relative to the example is at most $(1-\tau/8)^{39/2}/c^2$. Its logarithm is convex on $[0,1]$ by two differentiations. The endpoint values are 1 and $9(7/8)^{39/2}<1$.

For additive labels and $\mu\le7$, four times every shift is in $H$, so the pure vertical lattice $4V$ is present after taking differences. Thus $a\ge\mu/16$. The previous elementary projection estimate gives a squared density ratio at most
$$
\frac{27}{32}(4/3)^6(16/\mu)^4(\mu/8)^{39}.
$$
It increases up to $\mu=7$, where it is still below one. This completes the stated comparison.
