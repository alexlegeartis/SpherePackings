# A run at 35–39D: a root-clique barrier for four E7 blocks

**No new packing lower bound.** The verified 34D construction uses
[D6 and four E7 blocks](../e7_d6_lattice34_20261125/README.md). Its
volume formula suggests a materially denser 35D packing if D6 can be
replaced by D7 while keeping two banks and squared minimum 8. This
note rules out that direct additive extension across **all 915 normalized
four-field models below**, using only exterior squared norms below six.
It also rules out even nonlinear labeling of a full D9-or-higher bank in
these models. It is not a bound for general sphere packings.

For the volume comparison, the horizontal 28D lattice has covolume
32768. A single bank projecting bijectively in fibers to standard D7
would have covolume 65536. A second disjoint bank at the same minimum
would give center density `4 sqrt(2)`, up `sqrt$3/2$-1` or about 22.47%
over the [verified 35D bound](../e7_d6_nonradical_lift35_20261125/README.md).
The obstruction already occurs within the first bank in the additive
case, irrespective of how a second bank might be shifted.

## Models and their exact short syndrome depths

Use the [E7 parity alphabet](../e7_hermitian35_20261123/README.md),
with local labels `(x,e) in GF(64) × GF(2)`. Rescale the field coordinate
separately in each block so the local quadratic form is
`q_i(x,e) = Tr(GF(8)/GF(2), lambda_i x^9) + e`, for nonzero
`lambda_i in GF(8)`. These rescalings are allowed because the norm
from GF(64) to GF(8) is onto on nonzero elements.

In the i-th block a symbol contributes `(x, alpha_i x, e)` to the
syndrome. The four finite slopes are distinct. After ordering blocks
and normalizing the two field checks by an affine change of slope,
take `alpha=(0,1,p,q)`, with `p<q` distinct and different from 0 and 1.
A common rescaling of the field symbols sets `lambda_0=1` without
changing the syndrome depth graph. The kernel lattice consists of the
integral E7 vectors with zero total syndrome. The syndrome map is onto
since two distinct slopes suffice to solve the two field checks and an
independent radical bit sets the last check.

At projected Hamming weight three, in slots i,j,k, any solution of the
two field checks has $x_i=(\alpha_j+\alpha_k)z$ and its cyclic variants
for some nonzero $z$. The condition
\[
\lambda_i(\alpha_j+\alpha_k)^9+
\lambda_j(\alpha_i+\alpha_k)^9+
\lambda_k(\alpha_i+\alpha_j)^9=0
\]
makes the sum of the three trace terms zero. The zero-syndrome parity
condition then forbids all three phases from being roots at once.
Outside those slots any nonzero radical has depth 6. Weight at least
four costs at least 8. With zero projected word, the even radical
parity requires at least two radicals unless the whole phase is zero.
The kernel therefore has squared minimum 8, attained by a doubled
root. Conversely, if one displayed equation fails, choose $z$ with
trace 1 against its nonzero coefficient, and take the three root bits.
Their sum is zero, giving a kernel vector of norm 6. Thus all four
equations are necessary as well as sufficient. There are exactly 915
normalized choices. The replay loops over the two free slope values
and two weights `lambda_1,lambda_2`; the equation on 0,1,3 determines the
last weight.

The local alphabet costs for `x ≠ 0` are 2 at quadratic bit 1 and
4 at bit 0. For clarity, the 126 E7 roots in the classical coordinate
model give 63 distinct residues up to sign, since if distinct
nonopposite roots agreed modulo $2E_7$ their half-difference would
have positive squared norm at most $3/2$. No root is radical. A root
pairing evenly with every simple root would either be zero or equal
up to sign to a simple root, and no simple root of connected E7 is
radical. The 63 nonradical quadratic-bit-1 classes are therefore
precisely the root classes. Every nonzero quadratic-bit-0 class
$v$ is the sum of two orthogonal root classes: choose the first
root class with field symbol different from 0 and that of $v$, in
the polar perpendicular of $v$, and add $v$ for the other. The
root representatives pair evenly and are not equal up to sign, so
they are orthogonal. Their sum has norm 4. The nonzero radical
class has norm at least 6 by parity and the absence of a radical
root, and the literal representative in the alphabet certificate
attains 6.

An exterior vector of squared norm below 6 thus contributes one
nonradical symbol or two root symbols at distinct sites. Conversely
each syndrome so obtained has a corresponding short vector. The
verifier computes all exact depths truncated at 6 using just this list.
In 732 models there are 316 syndromes of depth at least 6. In the
other 183 models there are 820.

## From root constraints to two finite graphs

Let $S$ be the labels of depth at least 6, and $d$ the truncated
depth function. A unit pair of D_r coordinate axes has root
differences $e_i\pm e_j$ of squared norm 2. A full normal bank
at packing squared minimum 8 must put a difference in $S$ on
every root edge.

For an additive phase assignment write $a_i=\ell(e_i-e_r)$,
$a_r=0$, and $h=\ell(2e_r)$. The phase group has exponent two,
so `ell(e_i-e_j)=a_i+a_j` and `ell(e_i+e_j)=a_i+a_j+h`.
Since $2e_r$ has squared norm 4, we need $d(h)\ge4$.
For each such $h$, the labels $a_i$ must be a clique in the
Cayley graph with difference set $S\cap(S+h)$. The replay finds
**no seven-clique** for any of the 915 models and eligible twists.
The only local vectors used are roots and $2e_r$.

Without assuming additivity, the D_r points $0,e_1-e_j$ for
$j=2,\ldots,r$ form a clique of r sites at squared distance 2.
Their labels must be a clique in the untwisted Cayley graph with
difference set $S$. In every model its clique number is **exactly
8**. Thus $r\ge9$ is impossible for this full-bank carrier even
with arbitrary, unrelated syndrome choices at its sites. The theorem
does not exclude nonlinear D7/D8 labelings, shifts outside the
integral E7 phase group, a re-shaped normal metric, or deletion of
selected sites or a part of any fiber.

## Replay

From this directory, compile `g++ -std=c++17 -O3 verify.cpp -o /tmp/e7-root-barrier`
and run `/tmp/e7-root-barrier`. The two clique checks translate the
origin to zero and exhaust the corresponding finite neighbor graph.
The bit-set search prunes only by greedy proper coloring of the
remaining graph. The twist check uses suffix intersections and a
cardinality bound. The replay makes 7,217,154 eligible twist checks.
There are no optimizer tolerances or node caps.
