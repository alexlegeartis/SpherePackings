# Mixed neighbors in dimension 39

29 December 2026 · [Original research log](https://github.com/alexlegeartis/SpherePackings/blob/9eb9ca66d7c6a0ad017e519c9a32eb2ab6613f1c/research/mixed_neighbors39_20261229/README.md) · [Research catalog](../CATALOG.md)

We test two families against the center density from [Dorofeev, Sun and Wang, Table 1](https://arxiv.org/html/2607.20359v4),

$$
\delta_0=\frac{3^{16}}{2^{20}\sqrt5}=18.35925948419\ldots
$$

The tests give restrictions within these families. The lower bound stays unchanged. All densities below are center densities.

| Family | Verified conclusion |
|---|---|
| [28 + 11, all 16 masks and arbitrary syndromes](A11.md) | The target is 5,757 sites. The original bound of 7,080 and the [later bound of 6,977](../packing_alternatives_20261230/LEVELS.md) leave it open. |
| [Uniform local occupancy](A11.md) | For levels two apart, some center on one side has at most four occupied sites in its neighborhood. |
| [Restrictions on close pairs](A11.md) | If the projection preserves close labels and short pairs realize at most two weight-three mask differences, the bound is 5,709. On a fixed line $L_0$ it is 3,415. |
| [34 + 5, two shifted copies of A₅](A5.md) | Full occupancy at unit scale would give $32/\sqrt3=18.4752\ldots$. On the tested grid every specified 51-site patch has a vacancy. The upper bound is 18.11295. |
| [Variable scales](A5.md) | The same bound holds for squared vertical scale at least 1/2. For D₅ the upper bound rounded up is 17.30098. |

The first family uses slopes $(1,14,15,22)$. Each of four graphs on 72 labels has 672 six-cliques. The [analysis](A11.md) includes compatible opposite cliques. Any improvement needs nonuniform occupancy and must violate at least one of the two projection conditions. Attainability of the upper bounds is open.

In the second family, vacancies and independent shifts at occupied sites are allowed, even without periodicity. Each occupied site carries a complete translate of one fixed 34D lattice. Shifts belong to a group of order $2^{57}$. Other bases, arbitrary real shifts and other five-dimensional grids remain open.

## Verification

Run here with Bash, Python 3.10+, NumPy and G++ with C++17 and OpenMP.

~~~sh
OMP_NUM_THREADS=8 bash replay.sh
~~~

The script rebuilds the tables offline without an optimizer. It runs the [character check](unrestricted.py) and [finite-field check](neighbors.py), then builds and runs the [34 + 5 patch check](patch.cpp) in a temporary directory. See the [log](replay.txt). Disabling AVX2 with `-U__AVX2__` gave identical C++ output. Feasibility decisions use integers or rational bounds.

## Common coordinates

Use simple roots of E₇ with diagonal 2 and off-diagonal −1 on edges 01, 02, 04, 23, 45, 56, numbering from zero. All other entries vanish. The programs verify $\det G=2$ and $60G=F^\mathsf{T}\operatorname{diag}(w)F$ for integral triangular $F$ and positive $w$. They enumerate residue classes from the last coordinate to the first, pruning by the accumulated weighted squares of completed rows of $F$.

An integral block phase $(x,e)\in\mathbb F_{64}\times\mathbb F_2$ is encoded as $x+64e$. XOR the selected columns 1, 7, 8, 27, 38, 44, 82 to obtain its coordinates modulo two. The vector $r$ corresponds to phase 64 and coordinate mask 82. The field polynomial is $X^6+X+1$. For the four blocks,

$$
S=\left(\sum_i x_i,\sum_i\alpha_i x_i,\sum_i e_i\right).
$$

Store the fields in 6, 6 and 1 bits from low to high. Write $H_p$ for the layer of syndrome $p$. Two distinct slopes give surjectivity, hence $H=H_0$ has covolume $4\cdot8192=2^{15}$.

The squared minimum of $H$ is 8, attained by a doubled root at phase zero. A nonzero binary component with all field components zero requires at least two blocks of squared norm 6. Nonzero field components require at least three blocks. A squared norm below 8 would require three roots. The scan in [patch.cpp](patch.cpp) rules out every such triple.
