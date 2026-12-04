# Literal norm-2 dual banks for 58–63D MW64 sections

The 64D jet-parity sublattice Λ of Elkies' MW64 with Gram determinant 2^76 and exact squared minimum 16 is unchanged. This supplement constructs six better *lattice* packings, also improving every live unrestricted row in dimensions 58 through 63. In each section the minimum is proved **at least** 16; exact attainment is not needed and is not asserted for this bank. The preceding 60–63D antipode constructions are not assumed optimal or reused as the new witnesses.

## Actual saturated integral basis and exact dual membership

Start with the 64 explicitly disclosed height-12 points (P_i) from the proof of Λ, exact Gram (G) and odd index (I=613351949165=5·19·577·11189491) in the true MW64 lattice (L). For each of these four distinct primes (p), the current actual sublattice (M) has (p)-valuation exactly one in its index. The map (M/pM	o L/pL) has one-dimensional kernel. Since the Gram determinant of (L) is (2^{52}), invertible at (p), that kernel is contained in the kernel of the current Gram matrix mod (p). The verifier checks that Gram mod (p) has rank 63, so these kernels are equal. Pick the literal normalised residue vector (r) with a pivot entry 1 as in the deterministic elimination; then ((sum r_i P_i)/p) is an actual point of (L). Replacing the pivot column by this vector reduces the index by exactly (p). All recomputed Gram entries are checked integral and the final determinant is exactly (2^{52}). This gives a complete finite, exact saturation proof, not a choice of an unnamed isometry to a catalogue Gram.

Apply the published jet and radical construction in these coordinates: the ten binary jet rows and the two rows of pairing with the anisotropic quotient generators give the actual subspace of (L/2L) that defines Λ. Binary elimination gives an explicit integral basis: binary free-column lifts with their pivot entries, together with twice each pivot basis vector. Its Gram determinant is checked (2^{76}). The witness (4n) is a literal 64-integer tuple on the reconstructed saturated (L) basis. It has squared norm 32, so (n) has squared norm 2. The checker directly pairs this (n) and each of its six named automorphism images against this actual integral Λ basis; every pairing is integral. Thus all normals in the full bank belong to Λ*. No numerical lattice reduction is part of the verifier.

## Compact dual geometry

An automorphism indexed by ((b,k,c)) first shifts (t) to (t+b) with the explicit Artin–Schreier compensation checked on the 64 rational points, next multiplies x by (omega^k) for cubic root (omega=237), and finally takes (x ↦ x+c, y ↦ y+c²x+d), where (c∈F₄), (d^2+d=c^3). The y-adjustment in the last step uses the x coordinate already obtained after the cube rotation. Both signs in choosing a compensation lead to equivalent length options; use the definite literal tie rule in the companion. Since direct exact membership in Λ* is checked, no assumption about an abstract automorphism group or preservation of a particular jet is needed for the norms or the density claims.

Use the six images of (n) whose indices are ((0,0,0),(0,1,0),(0,0,1),(0,0,236),(1,0,0),(1,1,0)), in that order. The exact full normal Gram is
```
 2 -1  0  0  0  0
-1  2  1  1  0  0
 0  1  2  0  0  0
 0  1  0  2  0  0
 0  0  0  0  2 -1
 0  0  0  0 -1  2
```
This is (D₄ ⊕ A₂) up to signs of generators, with prefix determinants (2,3,4,4,8,12). The exact integer Gaussian/Euclidean row elimination on pairings of all 64 integral Λ generators with the six normals gives image index 1 in ℤ⁶. Thus the projection to the normal space is exactly the full (N^*), and all prefixes are primitive. The rank-\(64-k\) section has exact Gram determinant (2^{76}det N) and squared minimum at least 16.

## Density and separately pinned gates

| Dimension | Normal determinant | New centre density, at least | Relative to latest unrestricted lower bound |
|---:|---:|---:|---:|
| 58 | 12 | (2^{20}/\sqrt{12}) | +6.88128% |
| 59 | 8 | (2^{21}/\sqrt{8}) | +91.19505% |
| 60 | 4 | (2^{21}) | +127.95238% |
| 61 | 4 | (2^{22}) | +75.47782% |
| 62 | 3 | (2^{24}/\sqrt{3}) | +23.12471% |
| 63 | 2 | (2^{25}/\sqrt{2}) | +16.67751% |

The comparator is commit 48a038ae20b2e17afe29c036c9827ea4e5c24c30. 60–63D's unrestricted comparators are the four immediately preceding exact MW64 antipode bounds, present verbatim in the companion; the current lattice rows in those dimensions are separately smaller. 58/59D's same-scope lattice and unrestricted benchmarks are the exact Shioda MW56 cyclic-phase constructions of normal determinants 3/4 in `research/mw56_depth8_split_20261128/README.md`, primary construction blob 9d503ab938703d93be50df1e129959f38a2de392, exact squared centre densities ((5/2)^{58}/(3·29^8)), ((5/2)^{59}/(4·29^8)), respectively. All improvements are checked by exact rational squared cross-products in the companion. This bank has no claimed 57D improvement.

Replay `verify_dual_norm2.cjs` in Node (no external package, no files). The exact signed witness starts after the previous D4-antipode checks.

The [coupled-bank follow-up](DUAL_NORM2_COUPLED.md) increases the 58D/59D bounds again and certifies that a common literal shortest vector attains squared minimum 16 in every orthogonal section above.
