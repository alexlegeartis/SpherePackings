# A 55-dimensional lattice of center density 131,072

The lattice has squared minimum 16 and Gram determinant $2^{76}$.
Its **occupied density is at least 1.0727742249847613551259e−10**.
This improves the lattice and unrestricted lower bounds.

| Comparison | Center density | Gain, rounded down |
|---|---:|---:|
| [Previous verified lattice](../mw64_parity_20261212/) | $2^{17}\sqrt{2/3}$ | 22.47448713% |
| [Printed thesis value](../tilted55_20261116/PROOF.md#external-source-correction) | $\sqrt{(5/2)^{55}/(2\cdot3^{24})}$ | 12.23536991% |

Leterrier’s [thesis](https://infoscience.epfl.ch/record/307330/files/EPFL_TH10417.pdf),
Proposition 3.2.22, gives the second comparison. Its displayed construction
contains a vector of squared length 6 where it needs 10. The new lattice
exceeds the printed number even if one takes it as the target.

## Construction and proof

Use the [subcube basis and binary labels](README.md#horizontal-coordinates)
from the 66D and 67D constructions. This time use the **different** ten
generators in [section-55.json](section-55.json). The 32 bits are indexed
by the even subsets of six indices, ordered by increasing integer mask,
with the empty set at bit zero. Take the preimage $L$ of their binary span.

The same [minimum proof](README.md#short-vector-tests) applies. The span
has order 1,024. The verifier checks $q=0$ and finds rank six for each
nonzero label. A Walsh transform suffices in 1,010 cases and a sign
change followed by a Walsh transform handles the remaining 13. Thus
$L$ has minimum squared length 16 and Gram determinant $2^{76}$.

Let $w$ be eight times the vector of subcube coordinates, so the scalar
product is $w\cdot w'/8$ in these integer coordinates. The desired lattice
is the section

$$
w_0=\cdots=w_7=0,\qquad w_8+w_9=0.
$$

It contains $w=8(e_{16}+e_{17})$, a coordinate translate of a singleton
basis vector, with zero label and squared length 16.

The code first row-reduces the ten label generators over the binary field.
For a pivot it uses the corresponding sum of subcube rows, for a nonpivot
even mask it doubles that row, and it retains all odd rows. These vectors
give a basis of $L$ by containment and index $2^{22}$ in the subcube lattice.

For each equation in turn, integer row operations isolate the gcd of
the values of the functional on the current basis. Removing the pivot
leaves a basis of the entire integer kernel. The nine positive gcds, in
the order displayed, are

$$
2,2,2,4,2,4,4,4,4.
$$

A functional summing $m$ coordinates has squared dual length $8m$
and is orthogonal to the preceding functionals. With gcd $d$ the
spacing of parallel layers is $d/\sqrt{8m}$. The determinant of the
section is therefore multiplied by $8m/d^2$. The product of the
nine factors is one. The verifier also constructs the resulting
$55\times55$ Gram matrix and computes its determinant directly.
The center density is $2^{55}/2^{38}=2^{17}$.

## Search and replay

The search imposed orthogonality in the binary polar form to the
five masks $0,3,5,6,9$. This puts the corresponding half-basis
vectors in the dual and makes the last equation economical. For
each candidate generator we tested every new sum in the growing
binary span. Only the ten final masks are needed for verification.

Run `python3 section.py` with Python 3.10 or later in this directory.
It uses only the standard library and the local [rank and determinant
routines](verify.py). It checks [sections.json](sections.json) against the
recomputed results. Add `--export output` for the integral Gram, a shortest
coefficient vector and the one-point motif. The displayed occupied
density uses a lower rational endpoint of Machin’s formula for $\pi$
and a downward-rounded square root.
