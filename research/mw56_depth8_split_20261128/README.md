# Three explicit MW56 cyclic-phase lattices in 57–59 dimensions

Work throughout with **squared** Euclidean distances. Starting from Shioda's 56-dimensional Mordell–Weil lattice of squared minimum 10, an exact rank-28 + rank-28 split proves a single order-29 phase has squared depth at least 8. Its unitary symmetry orbit gives three actual lattices of minimum 10.

| Dimension | Occupied density, rounded downward | Improvement over the named preceding unrestricted bound |
|---:|---:|---:|
| 57 | 1.97918629280145573e−11 | 22.474487% |
| 58 | 8.3736560941400751e−12 | 50% |
| 59 | 3.7259716151374984e−12 | 40.8065% |

No universal optimality or exhaustive global priority claim. All three outcomes are lattice lower bounds, not just periodic packings.

## Parent, labels, and reduced target

The ambient MW56 lattice L comes from y²=x³+1+t³⁰ over F_(29²)(t). Its squared minimum 10 and Gram determinant 29⁸ are inherited from [Schütt–Shioda, Theorem 13.35](https://web.archive.org/web/20200209144320id_/http://www2.iag.uni-hannover.de/%7Eschuett/BookMWL17.pdf), via the [source-to-Gram archive](../cm58_20261116/). The precise inputs certificate.npz and unitary_sections.json are pinned in verify_input.cjs to Git blobs 8b0e298df62a8476f22bd0e4fd4095085f4f4916 and fc40f0d04e37136bc0133820b1916da7a49f4d4d. The replay reconstructs the literal unitary operators from polynomial sections, checking heights, Gram preservation, and all needed integer identities.

Let A be the order-29 isometry recovered from the unitary transvection I+w v v* with v=(1,12), w²=2. In the encoding a+29b for a+bw, its matrix is [[30,348],[348,813]]. Row vectors are used for lattice coordinates. With Δ=A−I and N=Σ_(j=1 to 28)jA^j, the identities Σ_(j=0 to 28)A^j=0 and NΔ=29I give the ambient enlargement L1 with basis N/29 relative to L. Its Gram G1 is exact even integral, with determinant 29⁴. For each nonzero x in L1 its A-orbit has size 29 and sum zero; its distinct pair differences belong to L since xΔ belongs to L. The average squared pair distance is 2·29·||x||²/28≥10, so min²(L1)≥6 by even integrality.

Let Z be the two literal row forms in literal_halves.json; these are checked to annihilate Δ modulo 29 and to have identity last two columns. The two label coordinates x↦(x·Z[0], x·Z[1]) mod29 are onto. Their joint kernel is L in the L1 basis, by inclusion and equal index 29². Specifically the unknown min-six part is the index-29 lattice
```
C = {x∈L1 : x·Z[0]≡0 modulo 29}.
```
In references to the unimodular second extension L(A−I)^−2 this is the index-29³ target. Neither a minimum claim nor a root census about that larger extension is needed here. The chosen phase p is coordinate row e55 in L1, i.e. literal row N[55]/29 in the original L basis. Its label is (0,1). Proving no norm-six vector in C certifies every nonzero scalar multiple of p modulo L has squared depth ≥8.

## Complete split into two rank-28 problems

Discovery uses the antiunitary operator S with S²=−I and a commuting Borel normalizer B26 of order 28 with B26^14=−I. The involution B26^7 S has trace zero and gives two orthogonal factors. For a shorter certificate we use only the **literal** integral 28-by-56 matrices P and M, not any claim about the catalogue automorphism group. Exact multiplication checks P G1 Mᵀ=0 and both Gram determinants equal 2^28·29². Let U and V be the two generated lattices. Thus [L1:U⊕V]=2^28. The maps of coefficient parity of both halves into the 56 coordinates have rank 28 and have the same image, checked by binary elimination. Therefore the 2^28 matching parities account for every coset of U⊕V in L1:
```
L1 = {(u+v)/2 : u∈U, v∈V, u≡v mod 2}.
```
More directly the displayed set contains U⊕V, lies in L1, and has exactly the required index over U⊕V, with one coset per common parity. For a fixed u, the opposite coefficient parity is **unique**. The extra target condition is u·Z[0]+v·Z[0]≡0 mod29.

For a squared-norm-six vector the orthogonal arm norms add to 24, and each nonzero arm has positive even norm at least 6. In the pure branch, e.g. v=0, the zero parity of u forces u/2 to be in U by parity injectivity. The pure check is therefore ordinary squared norm 6 in U or V. In the remaining branches the ordered pair of arm norms, up to interchange, is (6,18), (8,16), (10,14), or (12,12). Enumerate the entire smaller shell up to simultaneous sign, and for each vector use its unique opposite coefficient parity to search the other arm. A simultaneous negation of both arms changes neither membership nor norm. Both orientations are needed except for the equal pair. Every leaf uses the exact integral Gram and label.

| Smaller norm | Smaller projective vectors per orientation | Exact norm-matching pairs per orientation | Target hits |
|---:|---:|---:|---:|
| Pure | 28 and 28 | 0 | 0 |
| 6 | 28 and 28 | 140 and 140 | 0 |
| 8 | 1652 and 1652 | 812 and 812 | 0 |
| 10 | 31094 and 31094 | 2324 and 2324 | 0 |
| 12 | 329882 | 3136 | 0 |

All nine checks completed. Recorded raw receipt count includes opposite sign choices when a different sign is legal. The main cut covers every vector of the needed squared norm, not an approximate norm estimate.

## Deterministic replay and exact outward bounds

```sh
node verify_input.cjs ../cm58_20261116/certificate.npz ../cm58_20261116/unitary_sections.json literal_halves.json input.txt
g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off replay.cpp -o replay
./replay <input.txt
node verify_density.cjs
```

Use Node 18+ and C++17 with IEEE-754 binary64. The Node checker constructs dyadic LDL enclosures via exact BigInt Bareiss, and verifies d∈[1/2,16], |μ|≤1, and 24·adj(G)_ii≤1024·det(G) for both half Grams. The last condition is exact Cauchy bounding: every coefficient on a true squared norm≤24 path has |z_i|≤32. The directed dyadics floor d and μ at scale 2^40. All centre updates and subtractions from z are exactly representable in binary64, because every centre sum uses at most 28 terms of size 32 on that dyadic grid, and its numerator and the subtraction fit below 2^50. The exact centred term magnitudes are <7 on true paths. Put e=896·2^−40. The total directional difference, before IEEE-754 rounded products and subtraction, is bounded by
```
28[16(14e+e²)+(7+e)²·2^−40] < 5.2e−6.
```
All terms are nonnegative, and this also bounds the excess of every partial sum against the entire true norm. Binary64 errors in the multiplication/subtraction steps along a true path are <10^−11: there are at most 28 terms, each and their true path sums are <25, with at most two products and a subtraction per term. Initial padding 2^−16 exceeds total error by >10^−5, so no true suffix can be pruned. The computed interval endpoints involve correctly rounded division and square root on magnitudes bounded by the checked d and true-path radius; their absolute roundoff is <10^−12, and the traversal widens endpoints by 10^−8. These bounds are only needed on true solutions, which are the paths that must be retained. Full integral norm accumulations are safe in 32 bits because the checker verifies |G_ij|≤1000 and 28²·32²·1000<2³¹. Hence the use of doubles only accelerates outward pruning; it does not decide a norm or membership. The complete receipts are supplied separately. A capped or interrupted replay is not a certificate.

### Independent integer-only pruning audit

`audit.py` uses exact SymPy rationals to bound each coordinate by the integer floor of √(24·(G⁻¹)ᵢᵢ). The bounds are at most 17, and its rounded integer triangular form differs from the exact Gram quadratic form by less than 1/1024 throughout that box. `audit.cpp` enumerates that outward enclosure with integer residuals at scale 2^96. Square-root guesses are corrected by exact integer comparisons; all leaf norms and labels are exact. This independent pruning implementation completed all nine branches and reproduced every shell and join count above. It also checks explicitly for short vectors of positive norm below six in both halves.

```sh
python audit.py  # Python 3 with SymPy; reads input.txt and generates audit_input.txt
g++ -std=c++17 -O3 audit.cpp -o audit
./audit < audit_input.txt
```

## Three tails and comparisons

Let J be the exact CM isometry recovered by multiplying the x-coordinate by primitive cube root 159 in the field encoding. It commutes with A, satisfies I+J+J²=0, and preserves L and L1. The label p of depth at least 8 transforms accordingly. The normalizer on the original parent recovered from the field matrix [[248,777],[93,248]] acts on L1 by B1=N B0 Δ/29. The exact replay checks that (I−J)p and p B1^17 J² have the same label mod L. Hence the opposite-sign root differences in D3 have depth at least 8 as well.

- In **57D** put the full L+kp at height k√2. The nonzero normal norm 2 uses depth ≥8; at height of squared length 8 the nonzero doubled class has depth ≥6; farther levels automatically pass. Tail determinant 2.
- In **58D** use the ordinary unscaled A2 tail, with simple-root labels p and pJ. All three root directions have depth ≥8, since p+pJ=−pJ². The exact check shows every remaining nonzero normal vector of squared length <10 has nonzero label and uses the L1 minimum ≥6. Tail determinant 3.
- In **59D** use D3={z∈Z³: Σz even}, with Cartesian coefficient labels p,pJ,pJ². Same-sign root combos reduce to a third label, and opposite-sign ones use the B1 word above. For any nonroot normal vector of squared length <10, the label is nonzero, checked exactly. Tail determinant 4.

Distances within one horizontal fiber attain the inherited minimum 10. All integer normal lattices just described have full horizontal fibers shifted by an additive label map, so the constructions are actual lattices. If R is the collection of horizontal representative rows obtained from their normal basis, in L coordinates, and V is that normal Gram, an explicit basis Gram is [[G0, G0 Rᵀ], [R G0, R G0 Rᵀ+V]]. The verified period covolume is 29⁴√det(V). The occupied density is unit-ball volume times (5/2)^(n/2) divided by that covolume; the precision floor is computed with rational alternating-series Machin bounds for π.

The 57 and 58 predecessors [proved here](../packing_binary57_58_20261117/README.md) use the same parent and radius with vertical Gram determinants 3 and 27/4; the squared density ratios are 3/2 and 9/4. The [59 predecessor](../ne64_dual_matching59_20261123/README.md) is the exact Ne64 nonlattice six-translate bound of squared center density 36(185/64)^59/(32768·3^28), giving exact new-to-old squared ratio (32768·3^28·32^59)/(144·29^8·37^59)>1. Current comparison rows are in the opening [version of the project table](https://github.com/alexlegeartis/SpherePackings/blob/66043aed2269b272ab83b21ce10a4a72789f14a7/LOWER_BOUNDS_1_96.md); intervening source-checked updates did not change these 57–59 bounds.
