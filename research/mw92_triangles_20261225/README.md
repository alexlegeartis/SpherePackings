# Two triangles of MW92 dual vectors give a denser 87D packing

The six-translate packing below has occupied density at least **2.85151639870858336e−19**, up **0.745027283%** from the [preceding six-translate construction](../mw92_dual_20261212/) at 2.83042893091907911e−19. This is an unrestricted improvement. The centers do not form a lattice.

## Construction

Use integer coefficient columns of [Shioda’s MW92 lattice](../mw92_sections_20261115/PROOF.md), with Gram $G$, squared minimum 16 and Gram determinant $47^{14}$. Let $B$ be [these five integral rows](normals.json). Number columns from zero. The minor in columns 0, 1, 4, 8, 9 has determinant $\pm1$, so $B$ maps onto $\mathbb Z^5$. For $s\in U=\{0,e_1,\ldots,e_5\}$ project the entire fiber $Bx=s$ orthogonally onto $\ker B$ in the parent metric.

The six vertices in the dual are the rows of $C$ formed by adjoining the negative row sum to $B$. They consist of two equilateral triangles. Each triangle has one preferred matching to the other, with the matched inner products twice the remaining cross inner products. Explicitly,
$$
47 C G^{-1} C^T=\begin{pmatrix}A&D\\D^T&A\end{pmatrix},\qquad
A=206I_3-22\mathbf1\mathbf1^T,\qquad
D=-35\begin{pmatrix}1&2&1\\1&1&2\\2&1&1\end{pmatrix}.
$$

For discovery, the order-three search paired triangles with opposite centroids. We used the [cyclic model’s](../mw92_cyclic_93_96_20261128/) parent isometries. On normal rows we combined the order-three power of a unitary symmetry of order 24 with the complex multiplication rotation. Matching opposite sums of three-point orbits led to these six normals. The proof needs only the explicit rows.

## Certification

Write $H=47BG^{-1}B^T$ and $Q=47H^{-1}$. If $R$ is an integral right inverse of $B$, representatives are
$$
(R-G^{-1}B^TQ)s,\qquad s\in U.
$$
The period is the full integer kernel. The columns of $R$ complete a kernel basis to a parent basis. Their normal components have Gram $Q$, so the period Gram determinant is
$47^{14}/\det Q=47^9\cdot79{,}256{,}170{,}980$.
The checker also computes this determinant directly.

A difference in fibers $s,t$ loses precisely $(s-t)^TQ(s-t)$ in squared length under projection, independently of the parent translate chosen. Within a fiber the loss is zero. Across all 15 pairs the losses are

| Loss | Multiplicity |
|---:|---:|
| $12549/33740$ | 3 |
| $2606479/5769540$ | 6 |
| $19364/41211$ | 6 |

The largest loss $\beta=19364/41211$ gives squared minimum $16-\beta=640012/41211$. Parent coordinate column 6 (zero-based) has norm squared 16 and label equal to the last coordinate vector, so its projection attains the bound. All six translates are distinct. Doubling a projected vector of label $e_1$ cannot give another center. Otherwise some nonzero parent vector with label $2e_1-s$, $s\in U$, lies entirely in the normal space, but each of those normal squared norms is below 16.

The exact density is
$$
\frac{6 V_{87} ((16-\beta)/4)^{87/2}}
 {\sqrt{47^9\cdot79{,}256{,}170{,}980}}.
$$
The earlier packing uses the same formula with $\beta=141423/311413$ and $87{,}853{,}344{,}256$ in place of $79{,}256{,}170{,}980$. The smaller period more than compensates for the additional projection loss. The checker compares squared densities as rational numbers.

Run `python3 verify.py` with NumPy and SymPy. It reuses the [preceding verification functions](../mw92_dual_20261212/verify.py) for the pinned parent archive and the integral splitting. The decimal floors in [results.json](results.json) use a rational lower bound on π. Add `--export packing.json` for the period Gram and six rational shifts in its basis. The [source replay](../mw92_sections_20261115/) uses NumPy and python-flint.
