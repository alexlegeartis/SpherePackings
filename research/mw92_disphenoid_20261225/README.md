# A disphenoid of MW92 dual vectors gives a denser 89D lattice section

Three normals of equal length cut out an 89-dimensional lattice with squared minimum 16 and Gram determinant $47^{11}\cdot 3{,}638{,}880$. Its occupied density is at least **1.54105311561974259e−19**, a gain of **0.721684648%** over the [earlier lattice section](../mw92_dual_20261212/) of density 1.53001125924152924e−19. The four-translate packing there still gives the stronger unrestricted bound 1.98839756239036865e−19.

## Construction and proof

Use the Gram $G$ of [Shioda’s MW92 lattice](../mw92_sections_20261115/PROOF.md), of determinant $47^{14}$ and squared minimum 16. Write parent vectors as integer coefficient columns. Let $B$ be the three rows in [normals.json](normals.json) and retain precisely those columns $x$ satisfying $Bx=0$.

The geometric choice is a tetrahedron of dual vectors with equal opposite edges. Adjoining the negative sum of the rows to $B$ gives a matrix $C$ with

$$
47 C G^{-1} C^{T} =
\begin{pmatrix}
184 & -70 & -44 & -70 \\
-70 & 184 & -70 & -44 \\
-44 & -70 & 184 & -70 \\
-70 & -44 & -70 & 184
\end{pmatrix}.
$$

The four normals sum to zero. Any three give the same lattice section. The leading minor of order three is $3{,}638{,}880$, below the earlier $3{,}691{,}592$. The search used the isometry orbits of the preceding norm-184 normals, seeking dependent quadruples with small three-dimensional volume. The explicit rows suffice to check the result.

Columns 0, 9, 15 of $B$ (numbered from zero) form a unimodular matrix. Thus the label map is onto. Choose integer lifts of the three coordinate labels using this minor. Their orthogonal projections to the normal space have Gram $(BG^{-1}B^T)^{-1}$. Adjoining the lifts to a basis of the integer kernel gives a basis of the parent. Consequently the section Gram determinant is
$\det G\cdot\det(BG^{-1}B^T) = 47^{11}\cdot3{,}638{,}880$.
Every nonzero difference in the section has squared length at least 16 by the parent theorem. Coordinate column $e_1$ (zero-based) lies in the kernel and attains 16. At radius 2 the occupied fraction is therefore
$$
\frac{V_{89}2^{89}}{\sqrt{47^{11}\cdot3{,}638{,}880}},
\qquad
\text{density ratio}=\sqrt{3{,}691{,}592/3{,}638{,}880}.
$$

## Verification

Run `python3 verify.py` with NumPy and SymPy. It checks the pinned parent archive, reconstructs the full integer kernel, verifies the Gram determinant directly and by coarea, checks the contact and compares the exact squared center densities. Rational bounds from Machin’s formula give the decimal floors in [results.json](results.json). Use `--export gram.json` to write the complete section Gram. The [parent replay](../mw92_sections_20261115/) uses NumPy and python-flint.
