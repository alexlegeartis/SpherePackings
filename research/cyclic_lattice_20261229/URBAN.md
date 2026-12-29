# Urban’s 16-dimensional lattice results

This review uses [revision `6ed7991`](https://github.com/JUrban/hl-bw16-optimality/tree/6ed79913de70222b8ecdb5f67316003f019eb290). Both research preprints are dated 27 December 2026 and are open to independent verification.

## Lattice kissing number

In the [formal statement](https://github.com/JUrban/hl-bw16-optimality/blob/6ed79913de70222b8ecdb5f67316003f019eb290/kissing/statement.ml) the set `sk_shell L` consists of **lattice** vectors of length 2. The hypothesis `sp_min2 L` excludes shorter nonzero vectors. The quantification over `L` includes `sp_lattice L D`. Both signs count separately. The [HOL Light output](https://github.com/JUrban/hl-bw16-optimality/blob/6ed79913de70222b8ecdb5f67316003f019eb290/results/kissing-conclusions.txt) includes a standalone theorem `SK16_THEOREM` and a conditional theorem `SK16_IF_PACKING`. The standalone kissing theorem does not require the density theorem.

The maximum is 4,320. Equality characterizes the Barnes–Wall lattice up to similarity. For unrestricted packings the neighboring centers form an arbitrary spherical code of minimum angular separation $60^\circ$. On the date of the review, [Henry Cohn’s table](https://cohn.mit.edu/kissing-numbers/) gave $4320\le \tau_{16}\le7117$ for that problem.

**Where the lattice hypothesis enters.** Let $x,y$ have squared length 4. If $x\cdot y=2$, then $|x-y|^2=4$. Closure under subtraction puts this difference in the lattice. Identifying opposite vectors, two lines in contact belong to a unique triple whose representatives sum to zero. Reversing the sign of one vector gives the other possible sum, with squared length 12. An arbitrary spherical code need not be closed under this operation.

In [Sections 2–4 of the kissing paper](https://github.com/JUrban/hl-bw16-optimality/blob/6ed79913de70222b8ecdb5f67316003f019eb290/papers/kiss.pdf) each triple with contacts distributes its contribution equally among its contact edges. One then groups the shares around a distinguished triple and an external line. The group sum has the required sign even when individual terms are positive. Spherical harmonics and five positive definite matrices give a lower estimate. Together the estimates permit at most 2,160 antipodal pairs. Equality forces integral inner products and a spherical 7-design. A separate argument recovers the lattice.

Attainment can be checked by hand. In the model $\sqrt2(D_{16}+C/2)$ the code $C$ consists of the truth tables of the 32 affine functions on $\mathbb F_2^4$. The zero word gives $4\binom{16}{2}=480$ shortest vectors. Each of the 30 words of weight 8 admits $2^7$ sign choices with an even number of minus signs. The single word of weight 16 gives vectors that are too long. The total is $480+30\cdot128=4320$.

## Lattice density

The [packing paper](https://github.com/JUrban/hl-bw16-optimality/blob/6ed79913de70222b8ecdb5f67316003f019eb290/papers/lattice.pdf) considers all lattices of minimum length at least 2. The fundamental volume is at least 16, with equality again characterizing Barnes–Wall. The optimal density is $\pi^8/(8!\cdot16)$. In our normalization the Gram determinant is 256.

Here short vectors can have different lengths. The vectors $x+y,x-y$ belong to the same class modulo $2L$. When one is short it completes a triangle. Summing the three edge inequalities and using Poisson summation bounds both the number of near-minimal vectors and deviations in their pairwise inner products. Urban extracts enough well-behaved vectors to generate the lattice. Rounding to the dual lattice produces a symmetric operator $A$ close to the identity with an even integral form. On the shortest vectors this rounded form has to agree with the original. Perfection of the optimum then determines the entire metric. The equality case requires a final classification step. [The direct upper bound](PROOF.md) extends the part before rounding to arbitrary rank.

## Local reproduction

The comparison between the kissing paper’s appendix, the data files and the formalization matched all 100 matrix entries and three scalar coefficients. The local replay checked the structure of both archives and ran **all** their programs using the [repository’s C++ interpreter](https://github.com/JUrban/hl-bw16-optimality/blob/6ed79913de70222b8ecdb5f67316003f019eb290/scripts/evaluate.cpp). The resulting reports matched the stored reports byte for byte.

| Problem | Programs | Virtual machine instructions executed | SHA-256 of local report |
|---|---:|---:|---|
| Kissing number | 96 | 161,432,392,488 | `8b34642462647fbcebf4ea551c013b6a42e00092008175f2927584ba6de95f27` |
| Density | 276 | 1,028,128,768,754 | `ce74793bb75da23cfb9e9fef613403ae9e2062cdec95ad9865e64710252d8fa0` |

Run these commands from the root of Urban’s repository at the revision above.

```sh
mkdir -p build
python3 scripts/kissing_data.py
python3 scripts/inspect_results.py --bound
python3 scripts/inspect_results.py
g++ -O3 -std=c++17 -o build/evaluate scripts/evaluate.cpp
python3 scripts/replay.py --bound -j 16 results/kissing.xz >build/kissing-instructions.json
python3 scripts/replay.py -j 16 results/observations.xz >build/instructions.json
cmp build/kissing-instructions.json results/kissing-instructions.json
cmp build/instructions.json results/instructions.json
sha256sum build/kissing-instructions.json build/instructions.json
```

This verifies reproducibility of the finite computations. The review did not rerun the full HOL Light session, audit the proof compiler or verify the correspondence between every bytecode program and its logical goal. The author reports closed HOL Light theorems with an additional trusted rule [`X86_RUN`](https://github.com/JUrban/hl-bw16-optimality/blob/6ed79913de70222b8ecdb5f67316003f019eb290/NATIVE.md#what-is-trusted). The scope of this trust matters when assessing the formalization. See the author’s replay instructions for [the kissing number](https://github.com/JUrban/hl-bw16-optimality/blob/6ed79913de70222b8ecdb5f67316003f019eb290/KISSING.md) and [density](https://github.com/JUrban/hl-bw16-optimality/blob/6ed79913de70222b8ecdb5f67316003f019eb290/README.md).

## An independent check of the upper bound of 4,320

A [separate verifier](check_kissing16.py) works without Urban’s program archives. Its inputs are the [103 numbers](urban16.json) from Appendix A of the [kissing paper](https://github.com/JUrban/hl-bw16-optimality/blob/6ed79913de70222b8ecdb5f67316003f019eb290/papers/kiss.pdf). It constructs the polynomials from equations (2.2)–(2.5) and (3.1)–(3.5) over the rationals. It checks positive definiteness of five matrices, positivity of three coefficients, the values $q=552129151587$ and $E=0$, and all sign and zero conditions in Lemma 3. To reproduce the [local log](KISSING_REPLAY.txt), run the following command.

```sh
python3 -B check_kissing16.py
```

The script requires NumPy and SymPy. The argument proceeds in four steps.

1. Represent each antipodal pair of shortest vectors by a line. For two distinct lines put $a=x\cdot y/2$. The constraints on the norms of the sums and differences give $|a|\le1$ for representatives with $x\pm y$ in the lattice. The values $\pm1$ have separate contact flags. The limit of unflagged values can differ from the flagged value. If the product of the three arguments is negative, signs can be chosen to make all three negative. The squared length of the sum of the three vectors is $12-4(|a|+|b|+|c|)$. Apart from the distinguished zero sum this is at least 4, giving the cutoff $|a|+|b|+|c|\le2$ for $G_-$.
2. Let $X$ denote the set of shortest lines, $D(X)$ the number of **ordered** contact pairs and $T(X)$ the sum of $C$ over ordered triples of distinct lines. Each distinguished triangle contributes one term $q$ per ordered contact pair. Triples without contacts have nonpositive contributions by $G_\pm$. Distribute the other contributions as described above. For a fixed triangle with representatives $x+y+z=0$ the arguments with an external line sum to zero. Up to order and sign they are $a,b,-(a+b)$ with $0\le a\le b$ and $a+b\le1$. If $a+b<1$ the shares sum to $-J(a,b)$. If $a+b=1$ and $a>0$, the contact multiplicities are $1,2,2$ and the sum is $-B(a)/2$. For $(a,b)=(0,1)$ the multiplicities are $2,2,3$ and the sum is $-E/3$. This gives $T(X)\le qD(X)$.
3. For each subset $Y\subseteq X$ of $N=2160$ lines we have $T(Y)\ge qD(Y)$. At each center sum the kernel $K$ over the other two lines, allowing them to coincide. Projection onto the 15-dimensional orthogonal complement makes each harmonic term a squared norm by positive definiteness of the matrices. Summing over centers gives the symmetrized $F$ on distinct triples and the diagonal $K(a,a,2)$ for coincidences. Add three positively weighted squared norms of sums of spherical harmonics of degrees $2,4,6$ in dimension 16. Distribute their diagonal over the remaining pairs with factor $1/(N-1)$. Each ordered pair occurs $N-2$ times in each pair of positions in a triple. Substitution of the definition of $C$ now gives $T(Y)-qD(Y)\ge0$. At equality all three harmonic sums vanish. The vanishing degree-two sum suffices for the bound.
4. If $|X|\ge N$, choose $Y$ uniformly among subsets of size $N$. Let $p_i$ be the probability that a fixed set of $i$ lines is included in $Y$. Then $0<p_3\le p_2$ and
$$
p_2qD(X)\le p_3T(X)\le p_3qD(X)\le p_2qD(X).
$$
Equality must hold for **every** subset $Y$. If $|X|>N$, two subsets can differ by one line. Equality of their second moments would give identical orthogonal projectors for two distinct lines, a contradiction. Thus $|X|\le2160$ and $2|X|\le4320$. This argument makes no assumption that a random subset is itself closed under the triangle operation.

**Sign checks.** The script sets `cost` equal to $-3(N-2)C$. The factor $3(N-2)$ is positive. Polynomial identities verify symmetry. The test points for $G_\pm$ are all three-coordinate combinations of 0 and $1/2$. For $J$ they are $(0,0),(0,1/2),(1/2,0)$, and for $B$ the point is $1/2$. At each point both the value and the gradient must vanish. In the expansion $u^\top A u+\sum_{|\alpha|>2}c_\alpha u^\alpha$ the verifier checks positive definiteness of $A-I\sum |c_\alpha|(2^{-12})^{|\alpha|-2}$. This proves strict positivity away from the center of the cube of radius $2^{-12}$ in the maximum norm.

On the remaining domain the script uses Bernstein coefficients in each variable. It divides the initial coefficients by their maximum absolute value and rounds down to multiples of $2^{-60}$. Each subsequent average in a bisection also rounds down. Integer numerators have absolute value at most $2^{60}$, so signed 64-bit addition suffices. Boxes that violate the coordinate order or the sum constraint throughout are discarded. Every remaining box must have strictly positive lower bounds or lie entirely within a verified cube. The test passes including domain boundaries.

Classification at equality also requires the arguments of Section 4 of the paper on moments, classes modulo $2L$ and a binary code. The script checks the numerical hypotheses, including the zero sets. Formalizing the classification is outside its scope.
