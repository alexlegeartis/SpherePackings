# Nine nested counts for unrestricted sphere packing in dimension 37

The [upper bound](result.json) follows from Sections 1–3. Section 4 gives a separate limitation of this particular optimization problem.

## 1. Spherical certificates

For each of the nine inner product caps $c$, the [input](caps/) gives a Bachoc–Vallentin three-point certificate. We use the [Calistra C11 checker](calistra/bv3_c11_verifier.c) with its basic inequality and no moment or colouring options. Each file specifies its polynomial basis and exact dyadic coefficients. The cap used for every comparison is the binary number in `s0_hex`.

For clarity, let $N$ be the size of a code of unit vectors in $\mathbb R^{37}$ and $m=N-1$. Write $A$ for the sum of nonconstant normalized Gegenbauer polynomials with the nonnegative coefficients in `a`. The two-by-two matrix $b$ and all matrices $G_k$ in the input are positive definite. The checker verifies the matrix assertions by exact factorization.

For three vectors with inner products $u,v,t$, take the first vector as pole, so that $u,v$ are its inner products with the other two. Write $z=(1-u^2)(1-v^2)$. In the notation of the files,

$$
W(u,v,t)=\sum_k z^{k/2}P_k^{(36)}((t-uv)/\sqrt z)\,
Y_k(u)^T G_k Y_k(v),
$$

where $P_k^{(36)}$ is normalized at one and $Y_k$ is the column of ordinary Gegenbauer polynomials of parameter $35/2+k$ through degree $24-k$. Interpret each summand by polynomial continuation at $z=0$. Let $S$ average $W$ over the three choices of pole. The sum of $S$ over all ordered triples, repetitions included, is nonnegative. At a fixed pole the addition theorem for the perpendicular directions and the Gram matrix $G_k$ give this result for each $k$. The factors of $z$ supply one radial factor for each projected vector. Likewise the sum of $A$ over all ordered pairs is nonnegative.

The checker establishes

$$
1+2b_{01}+b_{11}+A(u)+3S(u,u,1)\le e_1<1,\qquad
b_{11}+S(u,v,t)\le0
$$

on $[-1,c]$ and on its cube restricted to $1+2uvt-u^2-v^2-t^2\ge0$, respectively. It uses Bernstein subdivision with error enclosures. Add the two nonnegative sums to $N(1,m)b(1,m)^T$ and group by the number of distinct indices. The $Nm(m-1)$ terms with three distinct indices are nonpositive. Dividing by $N$ yields

$$
0\le b_{00}+A(1)+S(1,1,1)+m(e_1-1).
$$

Thus $N\le 1+(b_{00}+A(1)+S(1,1,1))/(1-e_1)$. The replay uses the integer ceilings $M_i$ in [result.json](result.json), allowing a small rounding cushion.

## 2. Passing from directions to neighbors

Use squared distances in units of the squared minimum separation. Let $\tau_i=1/(2(1-c_i))$. Two neighbors at squared radii $u,v\in[1,\tau_i)$ have direction cosine at most

$$
\frac{u+v-1}{2\sqrt{uv}}\le 1-\frac{1}{2\tau_i}=c_i.
$$

Both partial derivatives are positive on the closed square since $\tau_i<2$. The directions are distinct because $c_i<1$. Every center therefore has at most $M_i$ neighbors inside this radius. The largest of the nine radii is about 1.00213 times the minimum distance.

## 3. Density

Use the [previous 37D angular certificate](../two_shells_20261225/certificates/d37.json) and the [two-shell proof](../two_shells_20261225/PROOF.md). For squared radius $v$, write $g(v)=h(v)(2a_i-d_i h(v))/B$ on angular shell $i$, and zero beyond support. This kernel has two angular shells. The nine new counts concern a much smaller interval next to contact.

Let $P$ denote the physical polynomial in the normalized Laguerre basis and $H$ its Fourier partner with alternating signs, as in the [original normalization](../compact_profiles_20261212/PROOF.md). For $s=s_0 v$, the [radial input](radial.json) satisfies $C>0$, $D_i\ge0$ and

$$
e^{-s/2}P(s) \le Cg(v)+\sum_i\frac{D_i}{M_i}\mathbf{1}_{[1,\tau_i)}(v).
$$

Summing the extra terms at a given center costs at most $\sum_i D_i$ by Section 2. A close neighbor can contribute to several sums. Each has its own budget and every term is charged in full. At a count boundary the interval starting there uses the smaller allowance. The replay verifies both closed pieces, the two angular shells, all triangle shapes and scales, and both infinite rays. The Fourier polynomial is positive on the nonnegative ray. The original periodic summation and periodization argument gives

$$
\Delta_{37}\le\frac{(s_0/8)^{37/2}}{\Gamma(39/2)}
\frac{P(0)+C+\sum_iD_i}{H(0)}
<0.000020584246696046.
$$

## 4. How much freedom is left in the radial polynomial?

Keep $g$, $s_0$, the nine thresholds and their count ceilings fixed. Allow all Laguerre coefficients through degree 121 and all nonnegative costs. Normalize $H(0)=1$. We bound the objective of this optimization problem from below by retaining only 131 inequalities. This is a restriction on the proof method. It gives no packing construction.

Let $x$ contain the 122 Laguerre coefficients followed by $C,D_1,\ldots,D_9$. The vector $p$ of all ones gives the numerator $p^T x$. Let $e$ be the coefficient vector for $H(0)$. For each positive [node](nodes.json) $t$, use the row $r_t$ for

$$
P(t)-e^{t/2}\left(Cg(t/s_0)+\sum_{t/s_0<\tau_i}D_i/M_i\right)\le0.
$$

For a negative node use $-H(-t)\le0$. The [dual checker](dual.py) solves the square system

$$
p+\sum_t y_t r_t=\lambda e
$$

with 768-bit Arb enclosures and verifies $y_t>0$ for every node. Hence $p^T x\ge\lambda$ for every admissible normalized input. Including the volume factor, the optimum of this fixed program lies between **0.00002058383767659** and **0.000020584246696046**. The remaining relative improvement is below 0.002%.

The nodes came from a finite linear program followed by cuts at local maxima. The proof uses only their rational coordinates. Positive weights at contact, at each count boundary and at $v\approx1.362814$ explain why changing one part of the radial profile forces tradeoffs elsewhere. The weights are multipliers of inequalities and need not be realized by any packing.

## 5. A geometric obstruction to realizing the dual distances

Put $\tau=\tau_1$ and call the $N$ neighbors with normalized squared radius in $[1,\tau)$ near neighbors. Let $D$ consist of the **positive** nodes in [nodes.json](nodes.json) divided by $s_0$. Form the union of closed bands of radius $1/500$ around $D$ in normalized **squared** distance. Among the unordered pairs of near neighbors, let $E$ count those outside these bands. Then

- if $N\ge 18{,}000{,}000$, more than **1.75%** of pairs are outside,
- if $N\ge 18{,}513{,}300$, more than **2.45%** are outside,
- if $E=0$, then $N\le16{,}823{,}809$.

To prove this, use the [degree-24 polynomial](angles.json) $F=\sum_j c_j P_j^{(37)}$ in the normalized Gegenbauer basis. All coefficients are nonnegative. For any admissible pair its direction cosine is at most $c=1-1/(2\tau)$. For a squared distance in a band $[l,h]$ clipped to $[1,4\tau]$, the direction cosine lies in

$$
\left[\max(-1,1-h/2),\ 1-l/(2\tau)\right].
$$

Indeed $(u+v-w)/(2\sqrt{uv})$ increases with either squared radius for $1\le u,v\le\tau<2$ and $w\ge1$, and decreases with $w$. The [geometry checker](geometry.py) proves $F<1$ on $[-1,c]$ and $F<0$ on every band image by rational sign tests and certified root isolation. The addition theorem now gives

$$
c_0 N^2\le\sum_{i,j}F(\langle x_i,x_j\rangle)\le NF(1)+2E
$$

for the unit directions $x_i$. Thus $E=0$ forces $N\le F(1)/c_0<16{,}823{,}810$. For $N>1$ the outside fraction is bounded below by $(Nc_0-F(1))/(N-1)$, an increasing function. The checker compares it to the two stated fractions in exact arithmetic.

This also applies to the pooled pairs of near neighbors in a periodic packing if the **mean** neighbor count meets the threshold. Sum over centers and use $\sum N^2/\sum N\ge\operatorname{mean}(N)$ in the same increasing function. The exact dual equations for the first cost column give total physical weight $M_1=18{,}513{,}300$ in the first interval. A packing supported on those distances with this mean would violate the inequality above. This excludes a geometric interpretation of this particular dual solution. Section 3 does not use this extra restriction, so the outside fraction is not a further percentage reduction in the density bound.
