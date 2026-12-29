# Two searches for a strict density gain in dimension 39

The reference is the center density from [Dorofeev, Sun and Wang, Theorem 1](https://arxiv.org/html/2607.20359v4),

$$
\delta_0=\frac{3^{16}}{2^{20}\sqrt5}=18.359259484189\ldots
$$

Neither search gives a new lower bound. The first gives a **strict upper bound within two families** that allow nonlattice packings and independent scale changes. The second excludes an improvement for the [708 specified sections and their dual shifts](AXIAL.md) for squared minimum at least 5.45. Both arguments leave open other packings.

## Result for four E7 blocks and A11

For either horizontal lattice below, take any of the specified additive maps on $A_{11}$, and the union of **up to 17 arbitrary translates** of its graph from the shift sets below. Multiply squared lengths horizontally and vertically by any positive factors $t,s$. The center density is **less than $0.97671\,\delta_0$**. With $t=s$ the bound improves to **less than $0.93093\,\delta_0$**. These bounds need not be attained.

The closest apparent opportunity in this argument is a six-copy configuration with $t=19/18$, $s=1$ and squared minimum eight. Its formal density ratio is **1.001394278900**. A horizontal squared distance of six before scaling would work over the closest pairs between consecutive copies. The next shell also has to fit. The calculation below proves that these two requirements cannot hold simultaneously.

## Replay

From this directory use Python 3 and a C++17 compiler. The first search is self-contained, uses integer arithmetic and needs roughly 1 GB of available memory. AVX2 and OpenMP speed up the enumeration. There is also a scalar code path.

```sh
g++ -std=c++17 -O3 -march=native -fopenmp verify.cpp -o /tmp/verify-e7-a11
OMP_NUM_THREADS=8 /tmp/verify-e7-a11
python3 bounds.py
```

The optional independent search uses NumPy, SymPy, OpenMP and five files in the [adjacent atlas](../nonisometric_packing_atlas/dim39_42_20261229/).

```sh
OMP_NUM_THREADS=8 python3 -B axial.py
```

See [replay.txt](replay.txt) for the output. [verify.cpp](verify.cpp) checks the finite distance statements. [bounds.py](bounds.py) uses rational arithmetic on squared density ratios, with floating point only for printing.

## Construction and normalization

In each copy of $E_7$ use the simple-root Gram matrix with diagonal 2 and off-diagonal entries $-1$ on edges $01,02,04,23,45,56$, zero elsewhere. Its determinant is 2. A parity label $(x,e)$ has six low bits giving $x\in\mathbb F_{64}$, with modulus $X^6+X+1$, and one high bit $e$. Its coordinate parities are the binary sum of the columns $1,7,8,27,38,44,82$ selected by its set bits. The least significant bit is coordinate zero. The two slope lists are
$$
(1,14,15,22),\qquad (0,1,14,15).
$$
For each choice take $H\subset E_7^4$ to be the kernel of the 13-bit syndrome
$$
S=\left(\sum_i x_i,\ \sum_i\alpha_i x_i,\ \sum_i e_i\right).
$$

Two distinct slopes suffice for surjectivity, so $H$ has covolume $2^{15}$. Doubled roots give squared norm 8. Any nonzero field digit in the kernel requires at least three nonzero field digits. The program rules out three root labels summing to syndrome zero in three different blocks. With only radical labels, at least two blocks have cost 6 unless all parities vanish. This proves squared minimum 8.

Let $I=E_7^4/H$, identified with the syndrome space. Let $r$ be the vector of binary mask 82, and $R=(r,r,r,r)/2$. Since $2R\in H$, $I+\langle R\rangle$ has exponent two. Choose twelve labels
$$
f_i=y_i+\epsilon_i R,\qquad y_i\in I,\quad\epsilon_i\in\{0,1\}.
$$
The base lattice comprises all $(x,z)$ with $z\in A_{11}=\{z\in\mathbb Z^{12}:\sum z_i=0\}$ and $x\bmod H=\sum z_i f_i$. Each copy may be translated independently by a vector from
$$
(\tfrac12 E_7^*)^4 \ \oplus\ A_{11}^* .
$$
Here $E_7^*$ is the dual in its Euclidean metric. Translations are specified before applying the common scales. Repeated copies may be dropped.

Normalize the squared minimum to eight by a common rescaling. Then $t\ge1$ by doubled horizontal roots, and $s\ge1$ by doubled vertical roots, which have zero label. With $m$ distinct copies the center density is
$$
\delta=\frac{m\,2^{39/2}}{2^{15}\sqrt{12}\,t^{14}s^{11/2}}.
$$

## Short pairs and the density calculation

Suppose first that $\delta/\delta_0\ge0.97671$. One or two copies do not suffice. The maximum squared distance to $H$ on $(\tfrac12 E_7^*)^4$ is at most 7 by the enumeration. Two copies in the same class of $A_{11}^*/A_{11}$ therefore require $t\ge8/7$, which excludes even 17 copies by the density formula. We now have $3\le m\le12$ and distinct classes on the cyclic group of order 12. The density formula gives $t<28/25$ and $s<33/25$. These same two bounds and the exclusion of repeated classes also follow if $t=s$ and the ratio is at least $0.93093$, by direct substitution.

Write $k$ for the smallest cyclic gap. Then $1\le k\le4$ and $m\le\lfloor12/k\rfloor$. For a pair at gap $k$, the shortest vertical differences are
$$
\sum_{i\in C}e_i-\frac{k}{12}\mathbf1,\qquad |C|=k,
$$
of squared norm $k(12-k)/12$. The horizontal labels are $u+\sum_{i\in C} f_i$ for a common shift $u$, since differences of the vertical representatives are in $A_{11}$. Write $d$ for the squared horizontal distance to $H$ before scaling. Each such pair requires $td+s\,k(12-k)/12\ge8$.

The finite checks give the following necessary inequalities. The final column is the upper density ratio at the largest possible number of copies, rounded up.

| Smallest gap | Copies at most | Required inequalities | Ratio at most |
|---:|---:|---|---:|
| 1 | 12 | $(51/8)t+(11/12)s\ge8$ | 0.976710 |
| 2, first case | 6 | $(47/8)t+(5/3)s\ge8$ | 0.745758 |
| 2, second case | 6 | $6t+(5/3)s\ge8$ and $4t+(11/3)s\ge8$ | 0.930924 |
| 3 | 4 | $(44/8)t+(9/4)s\ge8$ | 0.797229 |
| 4 | 3 | $(42/8)t+(8/3)s\ge8$ | 0.901175 |

To maximize density minimize $28\log t+11\log s$ subject to these inequalities and $t,s\ge1$. Concavity suffices to test the vertices, as the recession directions only increase the scales. For equal scales take the smallest common scale allowed. The checker compares all squared ratios to exact rational thresholds. This yields the stated contradictions.

## Enumeration of the horizontal distances

The vector $r/2$ generates $E_7^*/E_7$ by its integral pairings and the determinant. Thus in each block a fractional representative can be written
$$
b/2+\eta r/4,\qquad b\in\{0,1\}^7,\quad\eta=0,1.
$$
Any integral part adds a syndrome. A profile stores two arrays $P,Q$, one for the mask tuple and one for the tuple after adding $R$. In the second tuple one toggles mask 82 in all four blocks, absorbing carries into an integral offset. The two arrays contain **eight times** the squared distances for all 8,192 integral offsets. We allow *independent* offsets for the two arrays throughout. This relaxation keeps all genuine packings.

For the local costs the program checks $60G=F^\mathsf{T}\operatorname{diag}(w)F$ for the integer triangular matrix and weights in `verify.cpp`. In the case $\eta=0$ it enumerates twice the horizontal vector through squared norm 24, and for $\eta=1$ four times the vector through squared norm 112 in the required parity. Every one of $4^7$ residues for each case is covered. For each mask and integral parity the program takes the exact minimum modulo $2E_7$. Two blocks cover all syndromes. Adding each further block minimizes the sum of costs over every possible last label. Local costs are at most 56 in the chosen units and all four-block sums fit in a byte.

### Symmetry checks

View $\mathbb F_{64}$ as a two-dimensional vector space over the subfield $F=\{0,1,14,15,22,23,24,25\}$. For each of the 504 determinant-one matrices over $F$, let $T$ be its action in the basis $1,X$. The program checks the following facts directly.

* The permutation $p(x,e)=(Tx,e+q(x)+q(Tx))$, with $q(x)$ the norm divided by two modulo two for parity $(x,0)$, is linear and fixes the radical. $T$ commutes with the four slopes. The syndrome action therefore depends only on the syndrome, since $q(x)+q(Tx)$ is linear.
* For every fractional mask, applying $p$ on integral labels and adding a fixed offset preserves the entire local cost table after the mask transformation. On low field digits the transformation is $T$ for $\eta=0$ and $T$ plus a checked constant for $\eta=1$. Both transformations commute with toggling the radical bit on the fractional mask.
* When $\eta=1$, the two radical bits of the mask are equivalent by negation of the block, up to an integral offset. Negation preserves integral parities and the kernel. For $\eta=0$ both bits are enumerated.

It follows that the same syndrome permutation acts on both arrays up to separate translations and fixes the integral distance table. This preserves all subsequent tests. `visit` discards a prefix only if a transformation fixing the previous low digits decreases the next low digit. For each model this leaves **2,737,881** mask tuples, possibly with repetitions up to symmetry.

## Subset tests

Adding $R$ to all twelve labels has no effect on the graph on $A_{11}$. Group the labels according to the bit $\epsilon$, with the larger group $A$ having bit zero and the other group $B$ bit one. For two labels of the same group, a root within one copy requires integral depth at least 6. Indeed $4t+2s<8$ and integral squared distances are even. Form the graph of syndromes with an edge for a difference of depth at least 6. Each group is a clique. Enumeration with one vertex at zero finds no clique of size nine. Thus $n=|A|\in\{6,7,8\}$.

| Model | Size 4 | Size 5 | Size 6 | Size 7 | Size 8 |
|---|---:|---:|---:|---:|---:|
| 0 | 6,384 | 8,064 | 5,376 | 1,152 | 144 |
| 1 | 26,040 | 11,088 | 5,880 | 1,152 | 144 |

These counts identify cliques under translation. The two groups may be translated separately since the offsets for $P,Q$ are independent and the parity of the number chosen from each group is fixed in each array. Taking two distinct coordinates from each group in a vector of squared norm four also requires the integral depth of the sum to be at least 4, since $2t+4s<8$.

Write $S_j(A)$ for the set of binary sums of $j$ distinct labels of $A$. For $k=1,2,3,4$ the array cutoffs in units of $8d$ are respectively **52, 48, 45, 43**. We first count available entries in each array. Two distinct $k$-subsets having the same integral sum and the same parity of membership in $B$ give a pure vertical difference of squared norm equal to the size of their symmetric difference. Since $6s<8$, they must be disjoint four-subsets. Thus an allowed entry can serve at most one subset for $k<4$ and at most three for $k=4$. This eliminates every gap-one profile.

For gaps three and four the following entire sets have to fit in the indicated arrays after translating each column by a single syndrome. Addition of sets is pointwise XOR.

| Gap | Even number from B, array P | Odd number from B, array Q |
|---:|---|---|
| 3 | $S_3(A), A+S_2(B)$ | $S_3(B), B+S_2(A)$ |
| 4 | $S_4(A), S_4(B), S_2(A)+S_2(B)$ | $S_3(A)+B, A+S_3(B)$ |

For any required set the possible translations are exhausted by mapping its first member to each allowed entry. The program filters one clique at a time by fixing a summand from the opposite group, then combines cliques and checks the full requirements. There are 191,370,048 pairs of cliques and profiles left for these last tests, counting both models and gaps. None passes.

### Gap two and the second shell

If a pair on the first shell has $8d<48$, this is the first case in the density table. Otherwise the counting test leaves 10 and 98 profiles. All their entries are at most 48. Hence $6t+(5/3)s\ge8$.

The next vertical shell has squared norm $11/3$. Subtract $\mathbf1/6$ from either $2e_i$ or $e_i+e_j+e_k-e_l$ on four distinct coordinates. Their horizontal labels before the common offset are zero and the respective four-subset sums. If every second-shell distance had $8d>32$, then the following tests would have to pass.

* In two profiles per model all entries above 32 are at least 43. The four-subset sums would pass the gap-four test, already excluded.
* In the remaining profiles choose six coordinates in $A$. A single offset on $P$ must give at least 48 on all pair sums, and more than 32 on zero and all four-subset sums. No clique of size six has such an offset.

Consequently some second-shell pair satisfies $d\le4$, giving $4t+(11/3)s\ge8$. This is where the apparent six-copy improvement fails.

The scope is limited to the specified two kernels, the binary labels augmented by $R$, the prescribed translate sets and the two independent uniform scale factors. Other label groups, deformations, or partial copies are outside the bound.
