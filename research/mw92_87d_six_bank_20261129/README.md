# Six translated MW92 sections in 87 dimensions

**Occupied density at least 2.807304451015927e-19.** This improves the [previous explicit 87D unrestricted bound](../mw92_small_simplexes_20261122/README.md) by more than **7.022338%**. It is a periodic nonlattice packing; it does not change the best verified lattice-only value or certify worldwide priority.

## Exact construction

Let G be the [reconstructed Gram of Shioda's 92D Mordell–Weil lattice](../mw92_sections_20261115/), of minimum squared length 16 and determinant 47^14. The minimum input is from [Schütt–Shioda, Chapter 13](https://doi.org/10.1007/978-981-32-9301-4_13), not a new lower-bound computation on the parent. The release's 8,464 Gram entries were independently matched to that source certificate. The companion script repeats this provenance check; the Node replay checks positive definiteness, the determinant, and GJ=47I for the literal J.

The five integer rows of B are literal in [verify.cjs](verify.cjs). They give a map of the ambient coefficient lattice onto Z^5: the minor on zero-based columns (0,1,2,4,7) has determinant −1. Let H=B G^(-1) B^T and let Π be orthogonal projection (for the inner product with Gram G) onto the kernel of B:
```
Π m = m − G^(-1) B^T H^(-1) B m.
```
Take all Πm with Bm in {0,e1,e2,e3,e4,e5}, i.e. six translates of the full kernel lattice. For a label difference w the squared length lost by projection is exactly w^T H^(-1)w. The verified maximum over the 15 unordered pairs is 40567361027/89343838186 and is unchanged under reversing signs. Every pair in distinct translates comes from a nonzero parent difference of length squared at least 16; same-translate differences lie in the kernel and keep that bound. The six translates are therefore distinct and have squared minimum at least
```
16 − 40567361027/89343838186 = 1388934049949/89343838186.
```
Literal source vectors of squared norm 16 in the checker attain the loss on both maximizing label pairs (1,4) and (2,5), so this minimum is attained. All cross-coset displacements are covered by the global parent minimum; the argument does not rely on checking only the chosen representatives.

The projected normal-coordinate lattice has Gram H^(-1). Coarea gives squared covolume det(G) det(H) for the full period. With K=B J B^T, the exact certificate gives det K=89343838186, hence period squared covolume 47^9 det K=99987411897915240196860662. For r²=m/4, where m is the attained squared minimum, center density is 6(r²)^(87/2) divided by the square root of that period determinant. The exact squared ratio to the previous six-translate bound is checked against rational bracketing values; a Machin-series enclosure produces the rounded-down occupied density. Compared with the named BCS section, the table propagates the verified older >298.7126% gain using the conservative new multiplier >1.07.

The packing is not a lattice: doubling the e1 phase would have to belong to one of the same six cosets. If the projection of a parent difference of label 2e1−u vanished for any of those six labels u, it would be a nonzero parent point supported purely in the normal space. The verifier checks its exact squared normal length is always below 16, a contradiction.

## Reproduce

From this directory:
```sh
python verify_parent.py
node verify.cjs mw92_gram.json
```
The first command (with NumPy) checks the pinned parent certificate's SHA-256 and the literal Gram; the second uses only Node standard libraries and exact integer arithmetic. No search or floating-point decisions are part of the proof.

An [independent exact Python replay](verify.py) uses [standalone literal witness data](witness.json) and reconstructs a full integer kernel basis and right inverse from the unit minor. It computes the period determinant directly from the resulting 87×87 Gram, independently of the coarea identity. Run `python verify.py` (NumPy and SymPy).
