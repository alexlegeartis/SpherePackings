# A 29-dimensional lattice of center density √(2/3)

The Gram determinant is **3/2** at minimum squared length **4**. This raises
the 29D lattice bound by **15.47%** over the
[quaternary-code section](../quaternary_29_30_20261122/) of center density
1/√2. The [unrestricted packing](../vardy28_stack29_20261122/) still has
higher center density 1.

## Construction

Let the rows of X be a basis of Bacher’s 26D lattice L, with Gram matrix G.
Use the first 26 rows and columns of
[Martinet’s bac27a_orig](https://jamartin.perso.math.cnrs.fr/Lattices/bacher.gp)
divided by two, as in the [earlier 22+4 calculation](../2026-11-26-27d-bacher-glue/).
The construction and the historical comparison trace to
[Bacher (1996)](https://doi.org/10.1007/S002220050180).
Both G and the three binary rows of B are in [inputs.json](inputs.json).

In an orthogonal three-dimensional space take the three rows of Y to be
$(e_i-e_4)/\sqrt{2}$ for $1\le i\le 3$. Use the 29 generator rows

$$
\begin{pmatrix}X&0\\ BX/2&Y\end{pmatrix}.
$$

The integral Gram matrix for twice this basis is

$$
H=\begin{pmatrix}
4G&2GB^T\\
2BG&BGB^T+2(I_3+J_3)
\end{pmatrix},
$$

where every entry of J is one. The Gram determinant for the displayed
generator rows is $\det G\cdot\det(YY^T)=3/2$.

## How the shifts were found

The search classified half-lattice shifts by enumerating short vectors
in the parity classes of L modulo 2L. Join two labels if the difference
of their half-shifts has squared distance at least 3 from L. A clique
with labels 0 and three linearly independent labels gives six compatible
edges. These cover every root of the projected A3 lattice. The remaining
nonzero label in their binary span is the sum of all three labels. It
only needs squared distance 2, because the shortest projected vectors
with three odd coefficients have squared length 2.

For this choice of B, the table lists squared minima and the number of
vectors attaining each minimum in the corresponding horizontal translate.
The zero row includes the origin.

| Parity of the three coefficients | Projected squared minimum | Horizontal squared minimum | Horizontal count |
|---|---:|---:|---:|
| 000 | 0 | 0 | 1 |
| Any weight 1 or 2 | 1 | 3 | 1,960 |
| 111 | 2 | 2 | 12 |

For the all-even parity, a nonzero projection has squared length at least
4. Within L the minimum is also 4. The total contact count is
$117936+12+12\cdot1960+6\cdot12=141540$.

## Replay

Run `python3 verify.py` with Python 3.10 or later. No dependencies or network
access are needed. To export H, run `python3 verify.py --gram`.

The verifier constructs H from scratch and checks a positive rational LDL
factorization by exact integer multiplication. It enumerates the entire
29D ellipsoid $v^T H v\le16$ up to sign. After fixing the higher-index
coordinates, the next term has form $w(ax+b)^2$ with positive integers w
and a. The remaining integer budget R gives the inclusive bound
$|ax+b|\le\lfloor\sqrt{\lfloor R/w\rfloor}\rfloor$.
The first nonzero coordinate encountered is taken positive. Only the
origin occurs below 16. The parity histogram of the shell at 16 agrees
with the layer calculation. This direct check also proves the minimum
without relying on the search or on external lattice data.

The historical comparison in [results.json](results.json) uses the
[22 November snapshot](../lattice_lower_bounds_1_48_20261122/cohn_inputs.json)
(B29, center density 1/√3). The preceding bound is the stronger 1/√2.

The [MIT sphere-packing data](https://dspace.mit.edu/handle/1721.1/153311)
checked on 12 December list squared center densities 1/2 and 1 in
`dimension_29.1` and `dimension_29.2`, respectively. The new value 2/3
improves the lattice entry. The 41.42% in the historical comparison
table uses B29 as its baseline. The data file `recordpackings.toml`
has SHA-256 `619d45d4458e4cb67a137f5e4d6505a51e8d38f93578f7a67473f69cda039e35`.
