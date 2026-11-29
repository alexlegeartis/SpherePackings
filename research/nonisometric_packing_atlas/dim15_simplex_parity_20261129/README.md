# Eight inequivalent 15-dimensional parity-selector simplex packings

**Result.** A specified family of 15D periodic packings has exactly eight Euclidean-isometry classes, seven of which are not lattice packings. Every member reaches the best-known lattice and unrestricted center density 2^(−9/2), with no density record change. The novelty asserted is the exact classification of this parity-selector family, not the first equally dense nonlattice packing in this dimension. In particular Leech–Sloane 1971, §3.4, explicitly gives the simplex-code construction of the laminated lattice Λ15; §4.5, remark (a), already says equal-density nonlattice forms are known for Λ15 (among other dimensions). This note is not a classification of all 15D packings at the density.

## Geometry and exact density

Use coordinates indexed by the 15 nonzero linear forms a∈F₂⁴; the binary simplex word c(x) has coordinate a·x. Let D_b={z∈Z^15 : Σ_i z_i≡b mod 2}; D_0=D15. For any Boolean function f:F₂⁴→F₂, take the packed center set

S_f=√2 ⋃_{x∈F₂⁴}(D_{f(x)}+c(x)/2).

There are 16 distinct cosets of L=√2 D15, a known period of covolume 2^(17/2). Distinct words have Hamming distance 8, so any cross-coset difference has at least eight half-integral coordinates before multiplying by √2, hence squared norm at least 4. Within a coset the period minimum is exactly 4, attained by √2(e_i±e_j). The minimum separation is therefore exactly 2, and center density is 16/2^(17/2)=2^(−9/2), occupied fraction 0.0168575706567626… . Both live tables agree at that value (unrestricted blob 84066f560380a5045e507dfc36766d0d3b6c9796; lattice blob 3a0b37a85910e3485c0b0e326dd6f5e4e0fa7866). For a chosen starting center and another word, 128 of the 256 sign choices on its eight half coordinates have the required parity; the other coordinates of a contact difference must be zero. Hence every center has 4·binomial(15,2)+15·128=2340 contacts, independently of f. This is not a kissing-number record.

## Intrinsic period lattice

Define the linear-structure subspace U_f={u : f(x+u)+f(x) is constant as x varies}. It is a vector subspace, by composing derivatives. A translation that preserves S_f must take the binary phase labels by x→x+u for some u: a rational half-grid representative of any difference between centers has a simplex-code fractional part, and a period must map some chosen center to another. In the addition c(x)/2+c(u)/2, the ordinary integer carry occupies the intersection of the two supports; it has even parity. Indeed two distinct nonzero simplex words have weight 8 and overlap 4, while equal/nonzero has overlap 8 and overlap with zero is empty. A putative translation with fractional part c(u)/2 and integer parity b preserves S_f exactly when f(x+u)=f(x)+b identically. Thus the full intrinsic translation lattice has index 2^(dim U_f) over L and Gram determinant 2^(17−2 dim U_f). The number of centers modulo the full period is 2^(4−dim U_f); S_f is a lattice translate exactly when f is affine (dim U_f=4).

## Exact isometry reduction

The extended-affine (EA) action on Boolean functions is composition with an invertible affine change on F₂⁴ and addition of an affine function. Every such operation induces isometry on S_f. Linear domain transformations permute the 15 coordinate labels. Translation by the half-word c(u)/2 in unscaled coordinates implements the domain translation, since its carry parity is zero. Reflecting a physical coordinate indexed by a changes the integer parity of phase x by a·x; translating by an unscaled integer unit changes it by a constant. These implement precisely the output affine functions.

Conversely, if U_f=U_g={0}, any packing isometry has linear part preserving L=√2D15, its *intrinsic* period. The shortest nonzero vectors of L* are just the coordinate directions scaled by 1/√2: the dual of D15 is Z^15 ∪ (Z^15+half-all-ones), and the shortest vector of the second coset has squared norm 15/4>1 before scaling. Thus the linear part is a signed coordinate permutation. Its ordinary permutation must preserve the simplex code C up to its accompanying translation; the latter's fractional raw part is a simplex word by applying the isometry to a center of the x=0 phase, which has integer raw coordinates. Since C is linear, the permutation sends C to itself and hence acts linearly on the x-labels. Reflections and the integer translation add an affine parity function as above. Any isometry between two candidates when dim U=0 is therefore accounted for by EA, not just any sign flip/permutation. Candidates with different dim U have distinct intrinsic translation determinants. There is just one EA class in each positive dimension 1, 2 and 4, so these remarks establish complete geometric classification of this family without needing to identify the enlarged-period point groups in those cases.

## Literal catalogue and independent replay

A truth mask f is the integer Σ_{x=0}^{15}2^x f(x), with the four bits of x as F₂⁴ coordinates. The table gives representative decimal masks and the size of each orbit in the quotient by the 32 affine Boolean functions (not its unquotiented orbit size).

| Truth mask | Orbit size in quotient | dim U_f | Full period Gram determinant |
| ---: | ---: | ---: | ---: |
| 0 | 1 | 4 | 512 |
| 1 | 16 | 0 | 131072 |
| 3 | 120 | 1 | 32768 |
| 7 | 560 | 0 | 131072 |
| 15 | 35 | 2 | 8192 |
| 23 | 840 | 0 | 131072 |
| 279 | 448 | 0 | 131072 |
| 854 | 28 | 0 | 131072 |

The exhaustive replay canonicalizes all 65,536 truth masks modulo the 32 possible affine additions, then walks the resulting 2048 classes using four translations and the 12 elementary transvections of GL(4,2). Elementary transvections generate GL(4,2) by binary Gaussian elimination (coordinate swaps are products of three). As a separate check it enumerates all 20,160 ordered bases of F₂⁴ and all 16 translation vectors, computes each of the eight full affine-domain orbits modulo the affine additions, checks pairwise disjointness and exact coverage of 2048. Independently checks every representative's exact 120 phase pairs, 15 basis vectors, determinant, 2340 contacts and period invariant. Run `node verify_simplex_parity15.cjs` for the portable integer generator and verifier. Its 16 center representatives and 15 period vectors are printed in integer coordinates to be divided by √2. This is periodic data, so no outside samples or infinite-neighbor search is needed.

Provenance: the first commit adding this entry (2026-11-29) records the project’s exact eight-way classification and witness coordinates. Cite the [project record](../../../CITATION.cff) and the classical references separately.

Sources: [Leech–Sloane, Sphere Packings and Error-Correcting Codes, 1971, §§3.4 & 4.5](https://neilsloane.com/doc/Me14.pdf#page=10); [Nebe–Sloane Λ15 catalogue](https://www.math.rwth-aachen.de/~Gabriele.Nebe/LATTICES/LAMBDA15.html) for determinant 512, min 4 and kissing 2340. The old general methods and qualitative existence claims are acknowledged; this exact eight-way catalogue is restricted to the stated simplex parity-selector model.

**Extension.** The [real-torus Hadamard reduction](HADAMARD.md) proves at least four further nonlattice classes outside the simplex family at exactly this density.
