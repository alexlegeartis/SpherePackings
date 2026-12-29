# Independent half-radical shifts

Use the [28 + 11 grid and notation](A11.md) at $t=s=1$. At every vertical site the horizontal label can be any $(p,b)$, where $p\in I$ is a 13-bit syndrome and $b$ is a four-bit mask. Add $r/2$ in precisely the blocks indicated by $b$.

[expanded.py](expanded.py) computes $H(b,p)$, **twice** the least horizontal squared distance. It enumerates the blocks in order and minimizes over all integral labels with the target syndrome. Subtracting two labels with different masks may produce an integral carry of syndrome 4096. The verifier checks $H(b,p)=H(b,p+4096)$ for every nonzero mask, where addition is binary. Equal masks cancel. Thus pair distances can be computed on the ordinary binary group of order $2^{17}$ using XOR in both components. The condition for two distinct positions is
$$
6H+v\ge96.
$$
Here $v$ is twelve times the vertical squared distance. Since $H\le13$, at most one label may occupy each site.

## Result for unrestricted subsets in model 1

For slopes $(0,1,14,15)$, **at most 5,737** sites can be occupied out of 24,576, with complete freedom to choose the subset and the horizontal label at each occupied site. The bound is below the 5,757 needed for a strict improvement. Its density ratio is at most 0.996653268. The argument uses three additional inequalities on the distribution of differences, together with a test on 12-cycles. All local checks are independent of the numerical optimizer.

Write $N_{kw}$ for the number of ordered pairs of distinct selected points in vertical orbit $(k,w)$ divided by the number $m>0$ of selected points. Subscripts $(0,2)$, $(2,2)$ and $(2,0)$ will be abbreviated as $02,22,20$. For $02$, distances force $H\ge12$. The mask difference then has weight 0, 3 or 4.

For pairs of type $22$ one needs $H=13$. Every mask attaining it has weight 3, with exactly 72 integral labels. The verifier checks the following local fact. Among these 72 labels, the only partner at integral squared depth at least 6 from a given label is its translate by 4096. Different weight-three masks have XOR of weight two, whose maximum squared depth is 5. Thus any set of mutually compatible root-separated neighbors of a fixed point at these gap-two positions has at most two members, and if there are two, their masks agree and their integral difference is 4096. The graph on 72 labels in model 0 has degree 36. This is why the same proof does not cover that model.

## Three inequalities on neighbors

Let $e_i$ denote the projection of the $i$th unit vector into the sum-zero space. For any vertical site $a$ form two sets of indices
$$
X=\{i:a+e_i\text{ is occupied}\},\qquad
Y=\{i:a-e_i\text{ is occupied}\}.
$$
Put $x=|X|$, $y=|Y|$, $d=|X\cap Y|$. Within either set all differences have type $02$. Across sets they have type $22$ for distinct indices and $20$ for equal indices.

At most two distinct masks occur within one set. Indeed two different weight-three changes add to weight two, and adding the all-ones change to a weight-three change gives weight one. Neither is allowed. When the two masks differ in weight three, each mask group has size at most two by the same 72-label check. In this application the weight-three difference of depth at least 6 must have depth 6.5, as checked by the distance table. The other possibility for two masks is that they are complementary.

Use the graph on the 820 integral labels of squared depth 6, with an edge when the difference has squared depth 6. Its degrees are 0, 64 or 80. The unique degree-zero label is 4096. For an ordered type-$02$ pair, the following scores use the degree of the **difference** if the masks are equal.

| Difference type | $U$ | $P$ | $S$ |
|---|---:|---:|---:|
| Equal masks, degree 80 | 1 | 3 | 15 |
| Equal masks, degree 0 or 64 | 1 | 5 | 19 |
| Mask difference of weight 3 | 5 | 0 | 0 |
| Complementary masks | 1 | 0 | 3 |

Write $N_{02}(F)$ for the sum of scores $F$ over the corresponding ordered pairs divided by $m$. Let $N_{02}(R)$ count only equal masks with integral difference 4096, also divided by $m$.

For a set of size $x$ the total ordered $U$ score is at most $11x$. With a weight-three mask difference the only case to check has at most two vertices of either mask. For $P$, fix a vertex and translate its label to zero within its mask group. All its same-mask neighbors must form a clique of the 820-vertex graph. The program enumerates every clique by adding vertices in increasing order and intersecting their forward neighbor sets. It checks that the outgoing score never exceeds 21. For $S$, the highest total ordered score within a single mask group for sizes 1 through 8 is
$$
0,\ 38,\ 114,\ 228,\ 348,\ 522,\ 630,\ 840.
$$
No larger single-mask group occurs. Testing all pairs of group sizes $i,j$ with $i+j\le12$ and adding at most $6ij$ gives a total at most $105x$.

A stronger relation uses the two opposite sets together. Let $r_a$ count ordered pairs within $X$ and within $Y$ with equal masks and integral difference 4096. Write $S(X),S(Y)$ for the ordered score totals. Then
$$
S(X)+S(Y)+210(xy-d)\ \le\ 105(x+y)+124r_a+38d.
$$
If either set is empty the individual bound suffices. Otherwise both have size at most three. For every $j\in Y$ the set $X\setminus\{j\}$ has at most two members, and two give both orders of a pair counted by $r_a$. If $x=3$ then $Y\subseteq X$ and these forced pairs are distinct for distinct $j$. If $x=2$ and $y>d$, there is at least one forced unordered pair in $X$. Apply the symmetric argument in $Y$. The program checks the displayed inequality for every remaining $(x,y,d)$ using these lower bounds for $r_a$ and the crude upper bound $19(x(x-1)+y(y-1))$ on the two scores.

Sum over every site $a$. Each occupied point occurs 24 times in the two sets combined. Each ordered type-$02$ pair occurs four times, since each sign gives the two orders of its two indices modulo $2A_{11}$. The sum of $xy-d$ is $mN_{22}$, since each positive gap-two pair with distinct indices has two representations and the reverse order is the negative gap. The sum of $d$ is $6mN_{20}$, since $2e_i$ has the same class for all twelve choices. This proves
$$
\frac{N_{02}(U)}{66}\le1,\qquad
\frac{N_{02}(P)}{126}\le1,\qquad
\frac{N_{02}(S)-124 N_{02}(R)-57N_{20}}{630}+
\frac{N_{22}}{12}\le1.
$$

## Cycles and the final bound

Take all translates and all coordinate permutations of the 12-cycle with successive increments $e_1,\ldots,e_{12}$. At cyclic gap $k\le6$ the vertical orbit is $(k,k)$. Adjacent vertices cannot both be occupied. The checker enumerates all possible subsets and mask assignments subject to the mask-based pair test, after rotating a selected position to zero and translating its mask to zero. This yields 2,145 normalized cases including possible symmetry repetitions. For each case the diagonal weight $t_0$ per occupied vertex plus the ordered-pair weights $c_{k,j}$ sums to a nonnegative value. Here $j$ is the Hamming weight of the mask difference. The order of the 17 entries is given by `ROWS` in the program.

Average over the cycles. For a fixed starting site the multiplicity of a specified displacement relative to the starting multiplicity is $1/\binom{12}{k}$. Indeed for $k<6$ there are two directions and twice this binomial number of displacements. At gap six there is one direction and exactly this binomial number of displacements. Consequently the function on differences with value $t_0$ on the diagonal, $c_{k,j}/\binom{12}{k}$ on orbits $(k,k)$ for $k>0$, and zero elsewhere has nonnegative sum on ordered pairs.

The three neighborhood inequalities likewise give functions with nonnegative sums by using 1 on the diagonal and the negative of the respective coefficient on each off-diagonal difference. The verifier takes these functions with the nonnegative weights `root`, `integral` and `opposite`, adds the cycle function and the constant and character terms from the [Fourier test](A11.md). It checks nonpositivity at every allowed nonzero profile. All coefficients are stored in [cycles.json](cycles.json). The only rounding in this test is outward enclosure of the cosines. The total diagonal value divided by the constant $10^9$ and rounded down is 5,737. The argument uses arbitrary occupancy and does not assume that any level is full.

## Mixed maps

For both slope lists there is a separate constructive search at unit scales. Write a site in the [vertical coordinates](A11.md) with $0\le k<12$ and parity word $b$. Partition each level by the five parity equations with row masks
$$
2730,\quad 780,\quad 3120,\quad 4032,\quad 3.
$$
Let $l$ be the five output bits. Each cell $(k,l)$ has 64 sites. All rows have even weight, so changing a representative by the all-ones vector leaves $l$ unchanged.

For each of the 384 cells one may leave it empty or occupy all its sites. In an occupied cell choose any one of the twelve-column lists in [columns0.txt](columns0.txt) or [columns1.txt](columns1.txt) for the corresponding model, a free integral offset $p$, and any four-bit mask $m$. Use that mask throughout the cell and integral labels
$$
p+\sum_i b_i f_i.
$$
These choices are independent for every cell. The two fixed samples contain 2,950 and 2,482 lists, respectively. They were obtained by pairing two size-six cliques of integral depth 6, permuting their columns and filtering by the single-level distance constraints. The checker verifies that each list supports a full level by using the all-four shift exactly when the parity on its first six columns is odd. The samples do not classify all possible lists.

[mix.cpp](mix.cpp) gives each occupied cell a vertex $(k,m,l)$. To test a pair fix one point in the second cell and vary the first. Its parity differences $x$ run through the whole specified parity class of the difference. After reversing signs or complementing all bits to have $0\le k\le6$, the integral differences still have the form $p'+\sum_i x_i f_i$ with one constant $p'$. The program exhausts this offset by trying all integral labels that pass the strongest cutoff first. It retains a vertex difference if **any** list admits an offset, and even allows every mask of the same Hamming weight. This relaxation keeps all genuine mixtures of lists.

The vertex difference graph is translation invariant. To exclude a clique of size 65 the checker fixes one member at zero and searches for a clique of 64 among its neighbors. Greedy independent color classes bound every prefix of the branch order. Reverse branching fixes the last possible clique vertex and restricts to earlier neighbors until the size exceeds the prefix color bound. The search has no early termination budget. Both models give at most 64 occupied cells, or 4,096 positions. A strict improvement would require 90 cells. This bound covers the listed maps on the prescribed partition. It leaves unrestricted selection in model 0 open.
