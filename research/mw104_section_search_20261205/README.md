# Explicit MW104 parent and a five-dimension section search

This package reconstructs Shioda's full 104-dimensional Mordell–Weil lattice
from 240 explicit sections, then gives exact certificates for five new
section lattices in 92–96 dimensions. **None beats the current
project bound.** The point of keeping these witnesses is to make the
104D route reproducible and to measure how much a new section or glue
construction actually has to improve.

| Dimension | Certified section density / current project density | Minimum squared |
|---:|---:|---:|
| 92 | 0.2603% | ≥18 |
| 93 | 0.8636% | ≥18 |
| 94 | 2.8654% | 18 |
| 95 | 7.7681% | 18 |
| 96 | 21.0592% | 18 |

Percentages compare the certified bounds, not upper bounds on these
families. The exact squared ratios are in [results.json](results.json).
The minimum 18 in 94–96D is attained by source point 0, as checked
directly. The 92D comparator is MW92 itself. The 93–96D comparators
are the [MW92 cyclic-phase lattices](../mw92_cyclic_93_96_20261128/).

## Source and explicit Gram

Use \(p=53\), \(k=\mathbb F_p[\theta]/(\theta^2-2)\), and
\[
 y^2=x^3+1+t^{54}.
\]
The rank, minimum, and determinant are the \(p=53\) case of
[Schütt–Shioda, *Mordell–Weil Lattices*, §13.4](https://link.springer.com/book/10.1007/978-981-32-9301-4).
The same determinant and density normalization are also given in the
formula cited by [Chen, Theorem 5.2](https://doi.org/10.5802/jtnb.825).
These are the published parent facts, not a new packing at rank 104.
The new object here is a literal basis with verified coordinates and
normal banks for finite-dimensional sections.

A row \((a,b,c,d)\) of the unitary matrix data gives the point
\(x=-(at+b)^{18},\ y=(ct+d)^{27}\). Elements \(u+v\theta\) are
encoded as \(u+53v\). The replay checks every unitary identity and
substitutes all 240 points into the polynomial equation. They have
height 18, since they are disjoint from the zero section. In fact the
curve has only irreducible type-II singular fibers at the simple roots
of \(1+t^{54}\), and is smooth at infinity in the degree-9 model.
There are no local correction terms. For two distinct points neither
equal nor opposite, their height pairing is 9 minus the intersection
multiplicity. At finite places this is the degree of the polynomial gcd
of the coordinate differences. At infinity it is the lesser of the
orders of the two differences in the smooth chart with coordinates
\(t^{-18}x,t^{-27}y\). Coincident or opposite points are checked
separately. This determines all 28,680 unordered pairs by field arithmetic.

In [data.json](data.json), \(G\) is the explicit integral Gram and
\(Y\) gives the coefficients of the 240 sections. The verifier checks
the matrix of all pairings against \(YGY^{\mathsf T}\), positive definiteness,
and \(\det G=53^{16}\). It also checks that the rows of \(Y\) generate
\(\mathbb Z^{104}\), using bounded modular Euclidean elimination. To see the
latter, a nonsingular 104-row minor of determinant \(D\) shows that the
row module contains \(|D|\mathbb Z^{104}\) by the adjugate formula.
Eliminate the last coordinate successively using a row \(|D|e_j\) at
each step. The still-available \(|D|e_i\) in the remaining coordinates
justify reducing those entries modulo \(|D|\). Every resulting pivot is
one. The agreement with the published determinant now identifies the
full parent rather than a sublattice of unknown index. Finally the
integral matrix \(J=53G^{-1}\) is checked by multiplication.

## Symmetry split and section calculation

Coefficient conjugation and \(t\mapsto-t\) are independent commuting
involutions on the curve. The package checks their matrices against
freshly recomputed cross-pairings, verifies their Gram action, and
checks that each involution and their product has trace zero. The four
joint eigenspaces thus have dimension 26 each.

For discovery, the two 52-dimensional conjugation eigenspaces were
handled separately. Their projected primal Grams are
\((YGY^{\mathsf T}\pm H_S)/2\), where \(H_S\) is the cross-pairing
matrix under coefficient conjugation. Reducing the duals of these two
projected lattices yielded substantially shorter vectors than the
initial direct reduction. A mixed vector is \((u+v)/2\), with \(u,v\)
in the two integral dual eigenspace lattices. It is integral against the
parent exactly when their pairing bit vectors on the 240 generators
agree. This gives a constrained short-vector join. The join was capped,
and neither the least dual norm nor the optimality of the normal banks
is claimed. Subsequently a sample of 5,000 orbit vectors was used for
short-determinant bank selection. None of these numerical search
decisions are used as premises of the certificate.

For each saved bank \(B\), its rows are integral covectors on the parent,
and the physical dual normal Gram is \(K=BJB^{\mathsf T}/53\).
The section is the integer kernel of \(B\). If the pairing image
has index \(i\) in \(\mathbb Z^k\), its Gram determinant is exactly
\[
 \det G_{\mathrm{sec}}=\det G\cdot\det K/i^2.
\]
This follows by factoring covolume into the perpendicular section and
the projected lattice. Here exact row elimination gives \(i=1\) in
all five cases. The center-density square at squared minimum 18 is
\((9/2)^n/\det G_{\mathrm{sec}}\).

For the 96D bound the best saved normal determinant is approximately
7,778.47. An inherited-minimum 96D section would need a determinant
below
\[
 64\,\frac{(9/2)^{96}47^{14}}{4^{96}53^{16}}
 =344.9675358\ldots
\]
to beat the current record. The selected 96D section already contains
a literal vector of squared norm 18, so it cannot make up the gap by
having a higher minimum. This is a gate for the inherited-minimum
argument, not a proof excluding better banks, other sections, or
nonlattice motifs.

## Replay

Node.js 18+ with no external packages, from the SpherePackings root:

    node research/mw104_section_search_20261205/verify.cjs

The script reproduces [results.json](results.json) and does not run
a numerical optimizer.
