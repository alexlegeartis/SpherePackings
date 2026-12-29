# Determinant at minimum at least 4 for integral lattices

**Claim.** For a positive definite integral lattice $L$ with minimum squared length at least 4, the Gram determinant $D$ satisfies $D\ge d_n$ in the following ranks. Equality requires evenness.

| $n$ | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 | 21 | 22 | 23 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| $d_n$ | 972 | 768 | 512 | 256 | 256 | 192 | 128 | 64 | 32 | 12 | 4 |

The numbers are attained by even lattices. We invoke [K. Kedlaya, Theorem 1.1(a), Table 1 and Remark 1.2](https://arxiv.org/pdf/2612.34060) for the even case, attainment and the lower bound in rank 12, $d_{12}=729$. The additional step here rules out odd lattices all the way through equality. Its data and exact tests are in [integral](integral) and [check_odd.py](check_odd.py). This is a research proof subject to independent review.

For ranks 25, 26, 27 we also prove $D\ge2,3,3$, respectively, for the same integral class. These values correspond to the [lattice record densities](https://cohn.mit.edu/sphere-packing/#lattice-data) at minimum 4. We make no claim of integral attainment or uniqueness for these three ranks.

**Scope.** Integrality means that *all pairings* in the scale being tested are integers. Equivalently a lattice basis has integral Gram matrix. Evenness requires all squared norms even. For the packing application one first scales to minimum squared length 4, then tests integrality. Integrality after some arbitrary rescaling would be a different hypothesis. The determinant claim itself also applies to an integral lattice of larger minimum, without rescaling it.

## The parity character

Throughout use the notation and Fourier pair of [PROOF.md](PROOF.md). Assume $L$ is odd. The map $x\mapsto q(x)\bmod 2$ is a nonzero homomorphism because the cross term is $2x\cdot y$. In a dual basis choose a vector $y$ with half-integer coordinates so that $\exp(2\pi i x\cdot y)=(-1)^{q(x)}$ on $L$. Then $2y\in L^*$ and $y\notin L^*$. Every $z\in y+L^*$ satisfies

$$
2z\in L^*,\qquad (2z)\cdot x\equiv q(x)\pmod 2 \quad(x\in L).
$$

In ranks 13 through 23 assume $D\le d_n$. For $u$ the primitive dual vector in the direction of $2z$, the section $K=L\cap u^\perp$ has rank $n-1$, is even by the congruence, and has minimum at least 4. The Gram determinant of $K$ equals $Dq(u)$. Indeed $u\cdot L=\mathbb Z$ by primitivity, so adjoining one vector of height $1/|u|$ to a basis of $K$ gives a basis of $L$. Kedlaya's theorem yields

$$
d_{n-1}\le Dq(u)\le 4D q(z),\qquad q(z)\ge \eta=\frac{d_{n-1}}{4d_n}.
$$

In ranks 25, 26, 27 suppose instead $D\le T$ for $T=1,2,2$ respectively. The determinant is a positive integer. When $D=1$ the dual equals $L$. When $D=2$ every $h\in L^*$ satisfies $2h\in L$ because $|L^*/L|=2$. Then $q(2h)=2 h\cdot(2h)$ is even. The congruence above gives $(2z)\cdot(2h)\in 2\mathbb Z$ for every $h$, so $2z\in(L^*)^*=L$. This holds in both cases. Since $z\ne0$, we may use $\eta=1$.

## An upper bound for a signed Poisson sum

Use the integer coefficient vectors $f,g$ and scale $\sigma$ (field `s`) in the data. Put $N=2^n-1$,

$$
H(m)=2N e^{-\sigma m/2}\big(P_f(\sigma m)+(-1)^m P_g(\sigma m)\big).
$$

Check $Q_f(0)>0$, $Q_f\ge0$ on $[0,\infty)$ and $Q_g\ge0$ on $[4\pi^2\eta/\sigma,\infty)$. Poisson summation at zero and at $y$, keeping the zero frequency of the first sum, gives

$$
(2\pi/\sigma)^{n/2}\frac{Q_f(0)}{\sqrt D}\le
P_f(0)+P_g(0)+\frac{1}{N}\sum_{\{x,-x\}} H(q(x)).
$$

All nonzero lines are included. We check $H(m)\le0$ at every integer $m\ge10$. There are $(N-1)/2$ nonzero even classes modulo $2L$ and $(N+1)/2$ odd classes. Norms within each class agree modulo 4 by expanding $q(x+2v)$. Two distinct lines in one class have squared norms adding to at least 16 by the half-sum argument. The zero class has no nonzero vector below 16.

It follows that in a nonzero class the list through norm 9 is empty or consists of a single short line of norm $4,5,6,7$, a collection of norm 8 lines, or a collection of norm 9 lines. In the last two cases apply $q((x\pm y)/2)\ge4$. For norm 8 the lines are orthogonal, so there are at most $n$. For norm 9 the absolute inner products are at most 1. The unit Gram matrix $G$ of $m$ such representatives satisfies

$$
m^2\le n\,\operatorname{tr}(G^2)\le n\big(m+m(m-1)/81\big),
\qquad m\le\left\lfloor\frac{80n}{81-n}\right\rfloor.
$$

The nonnegative class bounds $B_0,B_1$ in the data satisfy $n H(8)\le B_0$ and $\lfloor80n/(81-n)\rfloor H(9)\le B_1$. These bounds remain valid for any smaller number of lines, including when $H$ is negative. Except for rank 13 the short-line tests are just $H(i)\le B_{i\bmod 2}$ for $4\le i\le7$. Take $g_0=0$ in these ranks.

## The extra angular terms in rank 13

Use the positive definite matrices `forms` in the angular inequality of [PROOF.md](PROOF.md), now indexing by the **actual squared norms** $i=4,5,6,7$. The four columns $v(i)$ are the standard basis vectors. Let $g_0$ be the top left entry of the augmented matrix and $c$ the remainder of its first column. The third argument $h$ of $K(i,j,h)$ gives cosine $(i+j-h)/(2\sqrt{ij})$. Thus all evaluations use only rational cosine squares. Add the short-pair kernel and the short diagonal terms to the sum of all $H$ terms, at a cost of at most $g_0/2$ when bounding the original sum.

* For short singletons verify $H(i)+c^\top v(i)+K(i,i,0)/2\le B_{i\bmod 2}$.
* For a short pair whose smaller output has norm $h\ge8$, integrality gives $h=i+j-2|x\cdot y|$. Check $K(i,j,h)\le0$ for every such $h$ from $i+j$ down to 8 in steps of 2.
* When $h<8$ apply the triangle partition proved in [PROOF.md](PROOF.md). For all triples in $\{4,5,6,7\}^3$ of even sum verify
$$
\sum_{\rm cyc}\left[K(i,j,h)+H(2(i+j)-h)\right]\le0 .
$$
Each longer output is used at most once. Its norm is at least $16-h$ and congruent to $h$ modulo 4. These facts exclude 8 and 9, so no $H$ term used here has also been counted in the bounds for 8 and 9. All remaining tail terms are nonpositive.

## Contradiction and exact tests

In all the odd cases the right side of the Poisson inequality is bounded by

$$
F=P_f(0)+P_g(0)+\frac{(N-1)B_0+(N+1)B_1+g_0}{2N}.
$$

With $T=d_n$ up to rank 23, or $T$ as above for ranks 25 through 27, the final tests give

$$
F>0,\qquad D\ge (2\pi/\sigma)^n (Q_f(0)/F)^2>T .
$$

This contradicts $D\le T$. The intermediate numerical lower bound for $D$ used the latter assumption in the shifted Fourier condition. Only the exclusion of $D\le T$ follows unconditionally for odd lattices.

The checker uses $3.14159<\pi$ verified from the alternating series for Machin's formula. This moves the left endpoint for $Q_g$ down, strengthening the sign test. Polynomial rays are verified with exact Bernstein subdivisions as in [PROOF.md](PROOF.md). For the tail, check integers through 119 and then both parity polynomials on the full ray from $120\sigma$. For $m\le9$ bound $c e^{-t}$ from above using $c/E_{150}(t)$ for $c\ge0$ and $c/(E_{150}(t)+R_{150}(t))$ for $c<0$, at $t=\sigma m/2$. Every comparison uses the upper bound in the safe direction.

## Even cases above rank 24

For completeness, an even positive definite unimodular lattice has rank divisible by 8. This follows directly by applying Poisson summation to its theta series $\theta(z)=\sum_{x\in L}\exp(\pi i zq(x))$ on the upper half plane. It satisfies $\theta(z+1)=\theta(z)$ and $\theta(-1/z)=(z/i)^{n/2}\theta(z)$ with the analytic branch positive at $z=i$. Iterate $z\mapsto-1/(z+1)$ three times starting at $i$. The three bases for the powers are $1-i,(1-i)/2,1$. Their logarithms add to $-\pi i/2$. As $\theta(i)>0$, this forces $e^{-n\pi i/4}=1$.

This excludes $D=1$ in all three ranks. In rank 26 a singular even Gram matrix modulo 2 has corank at least 2 since alternating matrices have even rank. Thus at least two invariant factors are even, excluding $D=2$.

In rank 27 suppose $D=2$ and let $h$ represent the nonzero class of $L^*/L$. Then $q(h)$ is half-integral and nonintegral by nondegeneracy of the pairing on the discriminant group. Its residue modulo 2 is $1/2$ or $3/2$. For residue $3/2$ adjoin an orthogonal rank-one lattice generated by a vector of norm 2, whose dual generator has norm $1/2$. For residue $1/2$ adjoin the rank-seven orthogonal complement of a root in $E_8$. This lattice has determinant 2 by the section formula, and its dual has a nonzero class of norm $3/2$ obtained by projecting a root with pairing 1 onto the complement. Concretely use $E_8=D_8\cup(D_8+(\tfrac12,\ldots,\tfrac12))$, with $D_8$ the integer vectors of even coordinate sum, and roots $e_1-e_2,e_1-e_3$. The model is even unimodular by the index-two extension.

In either case add the sum of $h$ and the new dual representative to the orthogonal direct sum. This is an integral even extension of index 2 because the sum has even norm and both classes have order 2. Its determinant is $2\cdot2/2^2=1$ and its rank is 28 or 34, a contradiction.
## Extension to rank 28 and interpretation through rank 48

At rank 28 the target is $9/4$, so either $D=1$ or $D=2$ would have to be excluded. In ranks 28 and 29 an integral unimodular lattice has minimum at most 3 by the [Conway–Sloane table](https://neilsloane.com/doc/Me232.pdf) (also [Nebe–Sloane catalogue](https://www.math.rwth-aachen.de/~Gabriele.Nebe/LATTICES/unimodular.html)). The rank 29 target is $3/2$, so this settles rank 29 for the integral class. The alternating-rank argument for rank 26 also excludes even lattices with $D=2$ in rank 28.

Consider an **odd** rank 28 lattice with $D=2$. For all $h\in L^*$ we have $2h\in L$, hence $q(h)\ge1$ if $h\ne0$. For $z$ in the shifted coset of the parity character we proved $2z\in L$ above. In fact $q(2z)$ is odd. Reduce the pairing modulo 2. Its radical has dimension 1 since the Gram determinant is 2. On the nondegenerate quotient of dimension 27 the image of $2z$ represents the linear functional $x\mapsto x\cdot x$ over $\mathbb F_2$. In any nondegenerate symmetric space in characteristic 2 over this field, the representing vector has self-pairing equal to the dimension modulo 2. To see this, split off orthogonal lines of self-pairing 1 as long as possible. The remainder is nondegenerate alternating, of even dimension, with representing vector zero. Each split line contributes 1. This proves the assertion. Thus $q(2z)\ge5$ and $\eta=5/4$.

Apply the same signed Poisson certificate with `integral/odd28.json`, $T=2$ and this value of $\eta$. For $Q_f$ we check $Q_f(0)>0$ and require nonnegativity only on $[4\pi^2/\sigma,\infty)$ since $q(h)\ge1$ for nonzero frequencies. All other tests are unchanged. The resulting conditional bound exceeds 2, excluding this final case. We conclude $D\ge3$ in rank 28.

**Consequence for the record table.** At minimum 4, the center density is $1/\sqrt D$. The second column of [scope.csv](scope.csv) is the inverse square of the center density in [Cohn's lattice table](https://cohn.mit.edu/sphere-packing/#lattice-data), as checked on 2026-12-29. In ranks 30 through 48 these target determinants are all at most 1. Positivity and integrality of $D$ suffice there. In ranks 1 through 12 and 24 we can use the general lattice results listed in that table. Together with the arguments above, this shows that in ranks 1 through 48 **a strict improvement of the listed lattice density must have some nonintegral pairing after scaling to minimum squared length 4**. In the higher ranks this can be a very weak restriction. In particular it says nothing about optimality of the integral class at a different normalization, such as minimum 6 in rank 48.
