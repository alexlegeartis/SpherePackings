# Sections and projections of MW92 in 86–89 dimensions

Four lattices improve the previous lattice bounds. Three separate
periodic packings improve the unrestricted bounds. The earlier
[88D unrestricted construction](../packing_release8590_20261117/)
remains denser than the 88D lattice here.

| Dimension | Translates | Determinant of H | Occupied density at least | Gain over preceding bound in the same class |
|---:|---:|---:|---:|---:|
| 86 | 1 | 5331530818992 | 2.71056663602552064e-19 | 3.847325% |
| 87 | 1 | 53492291608 | 2.11545542170421622e-19 | 3.315412% |
| 88 | 1 | 402523969 | 1.89561225099336304e-19 | 2.113342% |
| 89 | 1 | 3691592 | 1.53001125924152924e-19 | 0.500455% |
| 86 | 7 | 12567441859155 | 3.29986635671396336e-19 | 2.614652% |
| 87 | 6 | 87853344256 | 2.83042893091907911e-19 | 0.823725% |
| 89 | 4 | 4150944 | 1.98839756239036865e-19 | 0.215942% |

Each one-translate row is a lattice. The comparisons use the
[earlier lattice sections](../lattice_lower_49_96_20261122/mw92_bare_results.json)
and the earlier projections in [86D](../mw92_small_simplexes_20261122/),
[87D](../mw92_87d_six_bank_20261129/) and
[89D](../packing_release8590_20261117/). The percentage and occupied
density columns are rounded down.

## Proof

Use the Gram matrix $G$ from the [MW92 certificate](../mw92_sections_20261115/PROOF.md).
The parent has minimum squared length 16 and Gram determinant $47^{14}$.
These data come from the Mordell–Weil lattice of
$y^2=x^3+1+t^{48}$ over $\mathbb F_{47^2}(t)$, as in
[Schütt and Shioda, *Mordell–Weil Lattices*](https://link.springer.com/book/10.1007/978-981-32-9301-4).
The parent replay checks the literal sections and their pairings.

Use column coordinates in the parent and put $k=92-n$.
For the integer matrix $B$ of size $k\times92$ from
[witnesses.json](witnesses.json), define
$$
 H=47BG^{-1}B^T,\qquad Q=47H^{-1}.
$$
Each B has a displayed unit minor. Thus the label map $x\mapsto Bx$
is onto $\mathbb Z^k$, with integral right inverse $R$. An integral
basis of its kernel comes from applying $I-RB$ to the standard basis
vectors outside the minor. The checker verifies a unimodular splitting
and computes the Gram determinant of this kernel directly. It equals
$47^{14-k}\det H$.

Use the kernel as the period. For the one-translate lattice use label
zero. For the other rows take all labels in $U=\{0,e_1,\ldots,e_k\}$.
Project the fiber of each label $s$ orthogonally to the kernel
space. One representative is $Rs-G^{-1}B^T Qs$. The squared length
removed from a parent displacement of label $s-t$ is exactly
$(s-t)^TQ(s-t)$. Let $\beta$ be the largest such loss between any
two labels. The minimum squared distance is at least $16-\beta>0$.
Thus the cosets are distinct. A literal parent vector in every witness
attains 16 and realizes the maximal loss, proving equality.

For $m$ translates, the squared center density is
$$
   \frac{m^2((16-\beta)/4)^n}{47^{14-k}\det H}.
$$
For $m>1$, doubling the projected representative of $e_1$
leaves the packing. Indeed membership at label $s$ would give a
nonzero parent vector entirely in the normal space with label
$2e_1-s$. Each of these normal squared lengths is strictly below
16, as checked exactly. This proves nonclosure under addition.

## Discovery

The normal search used the scaled dual Gram $47G^{-1}$. An
involution gives two orthogonal rank-46 subspaces. Enumeration in those
subspaces, matching parity classes and applying parent isometries
produced candidate dual vectors. For the lattice rows the successful
normals have scaled norm 184 and occur in pairs related by an
order-three isometry. The optimization criterion was the determinant of
the normal Gram. For the periodic rows the search instead balanced this
determinant against the worst projection loss across the whole simplex.
The 89D winner uses two normals of scaled norm 184 and one of norm 200.
None of the bounds depends on exhaustiveness of the search.

## Replay

From this directory run

```sh
python ../mw92_sections_20261115/verify.py
python verify.py
```

The first command requires NumPy and python-flint. The second requires
NumPy and SymPy. It checks the archive hash, all seven witnesses, the
prior values and the stored [results](results.json) with exact
arithmetic. Use `--write` to regenerate the results or
`--export DIRECTORY` to save a period Gram and rational motif in
period coordinates for each packing.
