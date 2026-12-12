# A triangular lift in 38 dimensions

The lattice has squared minimum **8**, Gram determinant
**$27\cdot 2^{26}$** and **476,900** shortest vectors. Its exact center
density is

$$
\delta=\frac{2^{19}}{\sqrt{27\cdot2^{26}}}=\frac{64}{3\sqrt3}.
$$

This improves the previous lattice and unrestricted lower bounds of
$8\sqrt2$ by **8.8662%**. The occupied fraction is at least
**$2.8265134205979\cdot10^{-7}$**.

## How to reproduce it

Run `python3 verify.py` with Python 3.10+, NumPy and SymPy.
The check takes a few seconds and uses only files in this directory.
Run `python3 verify.py --gram > gram38.json` for an integral Gram matrix
of squared minimum 32. Divide the matrix by four for the normalization
in this note. The reduced basis is in [basis.json](basis.json).
[results.json](results.json) includes the horizontal squared distances
multiplied by four and the contact counts in all 64 layer classes.

## Construction

Use the [five-block lattice](../e7_hermitian35_20261123/) $H$ in
$E_7^5$. The Gram matrix $G$ of one block has diagonal 2 and off-diagonal
$-1$ on edges $(0,1),(0,2),(2,3),(0,4),(4,5),(5,6)$, zero elsewhere.
Read each seven-bit mask with the least significant bit first, in
simple-root coordinates.

Identify a block modulo two with a phase $(x,e)$ by the binary linear
map taking the seven bits of $x+64e$ to the XOR of the corresponding
columns $1,7,8,27,38,44,82$. Multiply six-bit field elements in
$\mathbf F_2[t]/(t^6+t+1)$, with the low bit the constant coefficient.
For slopes $\alpha=(0,1,14,15,22)$, the syndrome is

$$
S=\Big(\sum_i x_i,\ \sum_i\alpha_i x_i,\ \sum_i e_i\Big).
$$

Pack the three components into bits 0–5, 6–11 and 12. The first two
slopes already yield all 8192 syndromes. For $(x,y,e)$ an integral
representative $p(S)$ uses the phases $(x+y,e)$ and $(y,0)$ in the
first two blocks, written as literal bits by the column map, and
zeros elsewhere. Set $H=\ker S$. Its Gram determinant is
$2^5\cdot8192^2=2^{31}$.

In an orthogonal three-space use a basis $a,b,c$ of Gram matrix

$$
V=\frac14\begin{pmatrix}2&0&0\\0&6&3\\0&3&6\end{pmatrix}.
$$

For each row of the table append a generator consisting of half the
listed binary vector plus $p(S)$ horizontally, paired with the indicated
normal basis vector.

| Normal | Five masks | Syndrome |
| --- | --- | ---: |
| $a$ | 82, 82, 82, 82, 82 | 3036 |
| $b$ | 60, 82, 1, 111, 41 | 2054 |
| $c$ | 104, 6, 85, 59, 125 | 4715 |

Together with $H$ these generate a lattice of determinant
$\det(H)\det(V)=2^{31}\cdot 27/32$. In the reduced basis file the
first 35 entries of a row are **twice** its horizontal coordinates.
The last three are its coefficients in $a,b,c$. The verifier subtracts
the required shifts, checks the resulting horizontal vector belongs to
$H$, and checks that the integer coordinate determinant is $2^{35+13}$.
That is precisely the index dictated by horizontal doubling and the
13 syndrome bits. This proves equality of the two descriptions.

## Finding and checking the layers

The short vertical step $a$ uses the radical of every $E_7$ block.
A useful second step must keep its horizontal squared distance at least
$13/2$ on the same level and at least 6 just above and below it.
The search tabulated half-shifts for four blocks, added the fifth,
then joined pairs of successful shifts whose **difference** passed the
same tests. The freedom to choose the integral syndrome on the radical
step matters here. It allows all three directions $b,c,b-c$ of a
triangular lattice to have squared length $3/2$. Relative to the
[earlier coupled lift](../e7_lattice38_20261123/), the normal Gram
determinant decreases from 1 to $27/32$.

For an exact check, multiply all squared distances by four. In each
$E_7$ block the verifier enumerates the integer ellipsoid $v^TGv\le32$
using rational LDL decomposition and integer square roots. The search
fills all $4^7$ residues modulo four with shortest norms and their
multiplicities. The largest minimum is 24. For a fixed layer, varying
one block of $H$ of parity $u$ changes the doubled horizontal vector by
$2u$ modulo four. A five-step dynamic program minimizes the sum of
these norms for each total syndrome, keeping the counts on ties.
The zero-syndrome entry gives the needed minimum. At the origin, the
program also checks all nonzero parity tuples by the location of their
first nonzero block. The all-zero tuple contributes the five copies of
the $4E_7$ minimum shell.

Each horizontal shift has order dividing four modulo $H$, so the 64
triples modulo four suffice for horizontal distances. The scaled
normal norm satisfies

$$
2i^2+6(j^2+jk+k^2)\ge 2i^2+3(j^2+k^2).
$$

Exactly 110 nonzero triples have normal norm at most 32. Checking
them individually accounts for multiple representatives of one
residue. Every combined nonzero vector has norm at least 32. The
horizontal sublattice contributes 269,768 shortest vectors, with
207,132 more from the other layers.

## Comparison on 12 December 2026

The [MIT archive of Cohn’s packing data](https://dspace.mit.edu/handle/1721.1/153311)
lists a Kravatskiy lattice in `[dimension_38]` of squared center density
128 in the checked `recordpackings.toml` file (SHA-256
`619d45d4458e4cb67a137f5e4d6505a51e8d38f93578f7a67473f69cda039e35`).
The [previous lattice](../e7_lattice38_20261123/) and the
[periodic construction](../e7_periodic38_20261123/) both attain that
value. The gain over the older
[Dorofeev–Sun–Wang construction, Table 1](https://arxiv.org/abs/2607.20359)
is **29.91%**. The field `cohn_center_density_squared` in the results
uses the [historical catalog input](../lattice_lower_bounds_1_48_20261122/cohn_inputs.json)
for that comparison. These comparisons establish lower bounds. They
do not establish optimality or exhaustive publication priority.
