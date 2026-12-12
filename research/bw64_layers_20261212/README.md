# Triangular and face-centered cubic layers in 66D and 67D

A [separate 55D section](SECTIONS.md) uses the same subcube basis with another binary subspace.

These two periodic sphere packings have **squared minimum 16** and
improve the unrestricted bounds. The 66D construction is a section
of the 67D construction.

| Dimension | Translates | Exact center density | Occupied density at least | Gain over preceding bound |
|---:|---:|---:|---:|---:|
| 66 | 9 | $2^{28}/\sqrt{3}$ | 4.54505730411327075767e−13 | 15.47005383% |
| 67 | 27 | $2^{28}$ | 2.40177368249381766281e−13 | 6.39542722% |

The gains use the [MW64 square grid](../mw64_parity_20261212/)
of center density $2^{27}$ and the
[12-translate projection of Γ72](../../constructions/dim67/)
of center density $(229/120)^{67/2}/10$, respectively.
The percentages and occupied densities are rounded down.

## Replay

Run `python3 verify.py` with Python 3.10 or later. The program uses
the standard library. The ten binary generators and 27 colors are in
[witness.json](witness.json). The proof below derives all facts about
the horizontal lattice directly from its basis.

Use `python3 verify.py --export output` to obtain both period Gram
matrices, a shortest period vector, and the complete lists of shifts
as rational coefficient rows in those bases. The export checks both
determinants by integer elimination.

## Horizontal coordinates

Index the 64 orthogonal coordinates by the subsets $x$ of a six-element
set, with squared length 8 for each coordinate vector. Use the
Barnes–Wall construction with basis

$$
 b_I(x)=2^{-\lfloor |I|/2\rfloor} [x\subseteq I],\qquad I\subseteq\{1,\ldots,6\}.
$$

Write $B$ for its integral span. The indicator matrix is triangular
with determinant one. Since the sum of the 64 exponents
$\lfloor |I|/2\rfloor$ is 80, the Gram determinant is $8^{64}/2^{160}=2^{32}$.
The Gram entries are
$2^{3+|I\cap J|-\lfloor |I|/2\rfloor-\lfloor |J|/2\rfloor}$.
These are integers, odd just for complementary even subsets. The
diagonal entries are 8 and 16.

For $b=\sum c_I b_I$ take the **label** $v$ to be the 32 bits
$c_I\bmod 2$ for the even subsets, in order of increasing subset mask.
The least significant bit is the empty set. The pairing formula gives

$$
 \|b\|^2/2\equiv q(v)=\sum_{j=0}^{15} v_j v_{31-j} \pmod 2.
$$

Let $S$ be the binary span of the ten supplied generators and $L$ its
full preimage in $B$. The checker obtains $|S|=1024$. Thus $[B:L]=2^{22}$
and the covolume of $L$ is $2^{38}$.

## Short-vector tests

For label zero, multiply the coordinates by 4 and call the resulting
integer vector $w$. The coefficients on the even subsets were even,
including that of the full subset. The indicator $[x\subseteq I]$ is
a Boolean polynomial of degree $6-|I|$. Hence the reductions of $w$,
$w/2$, and $w/4$ modulo 2, whenever the indicated division is integral,
have degrees at most 1, 3, and 5, respectively. Indeed the columns in
the expansion of $w$ are multiples of 8 for $|I|=0$, of 4 for
$|I|=1,2$, and of 2 for $|I|=3,4$. The indicators form a unimodular
integer basis, so divisibility holds coefficient by coefficient.

A nonzero Boolean polynomial of degree at most $d$ on six variables
has weight at least $2^{6-d}$. This follows by induction from the two
restrictions in the last variable. If they differ, their sum has degree
at most $d-1$. Otherwise their common weight counts twice. Applying this
bound at the first nonzero reduction above gives
$\|w\|_{\rm ordinary}^2\ge32$. If $8\mid w$ and $w\ne0$, its ordinary
square is at least 64. In every case the original nonzero vector has
squared length at least 16. A singleton basis row attains 16.

For the other labels we use two explicit isometries.

1. For an even set $D$, apply the normalized Walsh matrix
   $2^{-|D|/2}((-1)^{x\cdot y})$ in the coordinates indexed by $D$,
   leaving the other bits fixed. Summing the indicator over the
   free variables sends $b_I$ exactly to $b_{I\mathbin{\triangle}D}$.
2. For a pair $P=\{i,j\}$ multiply the coordinate at $x$ by
   $(-1)^{x_i x_j}$. If $P\subseteq I$ this subtracts from $b_I$ a
   coordinate translate of $b_{I\setminus P}$ by the mask $P$.
   Otherwise it has no effect. Coordinate translations preserve every
   label. Indeed a one-bit translation at $k\notin I$ sends $b_I$
   to $a b_{I\cup\{k\}}-b_I$ with $a=1$ for even $|I|$ and $a=2$
   for odd $|I|$. For $k\in I$ it fixes the row. Thus the sign operation
   adds bit $I$ to bit $I\setminus P$ for each even $I$ containing $P$.

After such an isometry, require that the full-subset bit is zero.
Again $w=4b$ is integral. Modulo 2 its coordinates are a polynomial of
degree at most two with quadratic coefficients $v_{\overline{\{i,j\}}}$.
Let $r$ be the binary rank of the alternating matrix of those coefficients.
The weight is at least $32-2^{5-r/2}$. To see this, square the sum of
$(-1)^{w(x)}$ over the 64 masks and group terms by the difference of the
masks. Only differences in the kernel of the alternating matrix can
contribute, each by at most 64.

Consequently $\|b\|^2\ge12$ at rank at least 4, and $\|b\|^2\ge14$
at rank 6. The congruence given by $q$ rounds the latter up to 16
when $q=0$, and the former up to 14 when $q=1$. The checker finds rank
6 and $q=0$ for all 1,023 nonzero elements of $S$. For 1,010 of these
a Walsh transform suffices. The other 13 use a sign change first.
This proves the minimum of $L$.

## Adding the layers

Use $k=2,3$ and the lattice $T_k$ with the first $k$ basis rows from
$(1,-1,0),(0,1,-1),(0,1,1)$. These give $A_2$ and $D_3$ with
ordinary squared minimum 2 and Gram determinant $k+1$.
For $z\in T_k$, reduce its three ambient coordinates to residues
$a,b,c\in\{0,1,2\}$ modulo 3 and look up entry $9a+3b+c$ of
`colors`, starting from entry zero. Place over $z$ the full translate
of $L$ specified by this label. A label specifies the integral lift in
$B$ with 0 or 1 for the even coefficients and 0 for the odd ones.

The vertical period is $3T_k$. Distinct residues in $T_k/3T_k$ give
distinct horizontal translates. For all 331 nonzero differences of
the 27 labels the checker tests each of the 1,024 possible additions
from $S$. All 338,944 cases admit a Walsh transform with rank at least
4, giving horizontal squared length at least 12. For a vertical
difference of squared length 2, exactly two of the three ambient
residues differ. For all such residue pairs the checker obtains $q=1$
throughout the difference class, giving horizontal squared length at
least 14. The other nonzero vertical differences outside the period
have squared length at least 4. A nonzero vertical period has squared
length at least 18. Together with the horizontal calculation this
proves the exact minimum.

The origin belongs to the packing. Tripling a center with nonzero
residue brings its vertical component into the period, while its
horizontal label modulo $S$ stays nonzero. Thus these are nonlattice
packings. The center density in dimension $n=64+k$ is

$$
 \frac{3^k 2^n}{2^{38}3^k\sqrt{k+1}}.
$$

## Search

The 64D parity construction suggested looking for layers using the
entire 32-bit quotient of the subcube basis. We grew ten-dimensional
binary subspaces by extending a partial basis subject to quadratic
and distance tests. For the selected $S$ we then chose representatives
from its orthogonal complement under the polar form of $q$, modulo
$S$. This gives 4,096 available colors. The search assigned the 27
vertices in lexicographic order, choosing among colors that avoided
short differences and gave $q=1$ across every earlier nearest-neighbor
edge. The verifier uses the resulting masks directly.
