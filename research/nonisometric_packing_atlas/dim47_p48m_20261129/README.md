# More than 32 million inequivalent 47-dimensional packings at the Chen–Hu–Li–Wang–Wu density

**Status.** Exact alternative periodic constructions tying the current unrestricted 47D lower-bound entry, not a density improvement, a lattice record or a claim of optimality. The antipode construction is due to Conway–Sloane and the tied 47D norm-eight parameter choice is due to Chen–Hu–Li–Wang–Wu (CHLWW). Our [27 November universal phase analysis](../../p48_dual_phase_ceilings_45_47_20261127/README.md) already established the attaining norm-eight geometry for every applicable extremal parent; that construction and the shell moment mechanism are not claimed as new here. This 29 November research entry adds a literal P48m realization, the complete pointed-parent isometry criterion for this family, and the orbit-count lower bound. No claim of external priority is made.

## Theorem

Let P be an extremal even unimodular lattice in real dimension 48, so its squared minimum is 6, and let w in P have squared norm 8. In W=w^perp let L=P∩W. Pick any v in P with (v,w)=1 and put p=v−w/8. Define the packing center set S(P,w)=L∪(p+L).

1. The set has exact squared minimum separation 47/8, full translation group L of covolume sqrt(8), and center density 47^(47/2)/2^118. It is not a lattice packing. Each sphere has exactly 12,816,384 contacts.
2. For two pairs (P,w),(P',w'), these packings are isometric if and only if some lattice isometry P→P' sends w to w' or −w'. In particular their isometry classes are precisely the Aut(P)-orbits on norm-eight lines for each parent, and the classes from non-isometric parents are disjoint.
3. In the Nebe–Sloane catalogue basis of P48m, the explicit normal w=e_2 and lift v=e_6 have (w,w)=8, (v,v)=6 and (w,v)=1. This gives a concrete realization not isometric to the published CHLWW realization in P48p. P48m alone gives at least 32,506,110 pairwise non-isometric realizations at this same density.

## Construction and exact metric

The normal w is primitive: if w=k u for |k|≥2 and u in P, then 0<||u||²≤2, contradicting the minimum of P. In an integral unimodular lattice, the pairings of a primitive vector with the lattice span Z: otherwise division by the gcd of pairings would give a lattice vector in P*=P. Thus the height homomorphism x↦(x,w) is onto Z, with kernel L. A lift v of 1 is independent of its choice modulo L. P=L+Z v, and each unit height change corresponds to normal Euclidean length 1/sqrt(8); hence 1=covol(P)=covol(L)/sqrt(8).

For distinct points in the same coset, their differences are nonzero in L, with squared length at least 6. Every difference between cosets is, up to negation, the projection of some x∈P with (x,w)=1: specifically x=v+ell for ell∈L. Its squared norm is ||x||²−1/8≥47/8. It is enough to produce one norm-six lift of 1. For the literal P48m example this is v=e_6; the next section proves existence for every P,w and moreover counts all such lifts. The map from the actual height-one slice to W is injective. A center in L sees only the +1 lifts for its other coset, not both signs. Translation by L and the affine involution z↦p−z make all centers equivalent. There are no same-coset contacts. Consequently the per-sphere contact number is the number of norm-six lifts of +1.

The phase class p has order 8 modulo L: k p∈L if and only if (k/8) w∈P, if and only if 8 divides k by primitivity. Any extra translation preserving the set must send 0 into p+L, so would have to exchange the two cosets and force 2p∈L. This is impossible. Thus L is the intrinsic full period lattice. With two sites per fundamental cell and ball radius sqrt(47/8)/2, the center density is 2/sqrt(8) × (47/32)^(47/2)=47^(47/2)/2^118, and the covered volume fraction is approximately 2.26696032293109 × 10^−8. The separate 47D lattice-only comparator in the live repository is 3^23/2^24 in center density. No lattice-only catalogue change follows.

## Universal height counts

Put X={x∈P: ||x||²=6}. Because x±w are nonzero lattice vectors, their norms 14±2(x,w) are at least 6. Hence the pairing is an integer between −4 and 4. The theta series in q=e^(2πiτ) is the weight-24 modular form E4^6−1440 E4^3 Δ+125280 Δ². To independently check this and both needed coefficients, use E4=1+240q+2160q²+6720q³+17520q⁴+O(q⁵) and Δ=q−24q²+252q³−1472q⁴+O(q⁵); the rank-48 modular weight and zero q and q² terms uniquely select the displayed expression. Its q³ and q⁴ coefficients are 52,416,000 and 39,007,332,000.

Venkov's spherical design theorem says X is a spherical 11-design. For j=0,1,2,3,4 the exact moments of the unnormalized real pairing (x,w) are
M_j=52,416,000 × 48^j × (1·3·...·(2j−1))/(48·50·...·(46+2j)),
with the empty product convention and 48=||x||²||w||². Numerically (but as exact integers) they are
(M_0,…,M_4)=(52,416,000; 52,416,000; 150,958,080; 696,729,600; 4,335,206,400).
Writing c_i=# {x∈X:(x,w)=i}, symmetry gives c_i=c_{−i}. The four equations M_j=2 Σ_{i=1}^4 c_i i^(2j), j=1,…,4, have a nonsingular Vandermonde matrix (after factoring out the nonzero i²). They give
(c_1,c_2,c_3,c_4)=(12,816,384; 2,905,728; 192,512; 2,256), and c_0=20,582,240.
This proves actual equality and the contact count. The 23,766,960 count in Dorofeev–Sun–Wang's separate repo refers to its CS82 47D lattice construction, not this denser two-coset construction. Our 12,816,384 is not a kissing-number record.

## Complete intrinsic reconstruction

If f(z)=A z+b is an isometry S(P,w)→S(P',w'), then A maps the full period lattice L onto L'. Also f maps the two phase classes bijectively, so A p≡ε p' mod L' for ε=+1 or −1. Write n=w/sqrt(8), n'=w'/sqrt(8). Extend A orthogonally from W to the ambient lattice spaces by sending n to ε n'. This extension sends v=p+n/sqrt(8) to ε v' modulo L', so it maps the generated lattice L+Z v onto L'+Z v' and carries w to ε w'. Conversely an ambient lattice isometry sending w to ε w' restricts to an orthogonal map taking (L,p+L) to (L', ε p'+L'); if ε=−1, translation by p' gives an isometry of the center sets. A packing isometry preserves the common radius. Even if similarity were allowed, equal positive minimum separation forces scale 1.

The known four parents P48p, P48q, P48n and P48m are pairwise non-isometric. In particular P48m is different from the sole parent in the stated CHLWW 47D result. Nebe's later presentation explicitly reports full |Aut(P48m)|=1200 (her discovery paper initially identifies the appropriate normalizer; use the later source and the catalogue for the full order). Every oriented norm-eight orbit has at most 1200 vectors, so the 39,007,332,000 vectors give at least 32,506,110 orbits; −I belongs to the group so oriented-vector orbits and norm-eight-line orbits correspond. This is only a lower bound, not a claim about the exact number of orbits or classification of packings outside this family.

## Exact orbit count (independent addendum)

The lower bound from the group order can be sharpened: **exactly 32,508,608** isometry classes arise from norm-eight normals of P48m in this specified family. See the [Burnside proof](BURNSIDE.md), [standalone replay](burnside_p48m_47d.cjs), and [exact conjugacy and fixed-lattice counts](burnside-replay.json). This does not change the density and does not classify packings outside this family.

## Discovery and verification record

- First recorded in the Kravatskiy research project on 29 November 2026 UTC: the intrinsic two-coset reconstruction of the pointed parent, the inequivalence certificate against the P48p reference, and the bound on the number of classes. The adjacent exact replay pins the realization. Cite this evidence by its immutable commit using the repository's [citation guidance](../../../CITATION.cff). This is provenance within this project, not a claim of the first observation anywhere.
- Precedents: the original antipode construction of [Conway–Sloane](https://arxiv.org/abs/math/0207182), the 47D P48p benchmark of [Chen et al.](https://arxiv.org/html/2505.02394v1#S3), the project's [universal phase analysis](../../p48_dual_phase_ceilings_45_47_20261127/README.md) and [arbitrary-fibre comparison](../../2026-11-26-47d-arbitrary-fibres/README.md).

## Literal replay and source record

- Replay: [verify.cjs](verify.cjs), `node verify.cjs`. It embeds the full 48-by-48 catalogue matrix, implements exact Bareiss determinant/pivot checks, literal contact, theta coefficients and spherical moments; it assumes the published min(P48m)=6 and automorphism order 1200. It does not pretend to re-prove the ambient shortest vector by a numerical search.
- Source matrix: Gabriele Nebe and Neil J. A. Sloane, [P48m lattice catalogue](https://www.math.rwth-aachen.de/~Gabriele.Nebe/LATTICES/P48m.html), GRAM block with 2304 integer entries directly below the 48-by-48 header. Canonical hashing normalizes to 48 row-major rows, each with single ASCII spaces, LF separators and one terminal LF. SHA-256: ba2c5b03052669f765c8004147397904f327405d1fb5365f73473d5721cd2d44. The determinant is 1 and every leading principal determinant is positive in a direct exact replay. The literal period basis is b_j=e_j−G_{2j}e_6 for 1≤j≤48, j≠6, with Gram determinant 8; the shift is e_6−e_2/8, and 8p=−b_2 shows its exact period order.
- [Chen–Hu–Li–Wang–Wu, arXiv:2505.02394v1, §3, Dimension 47](https://arxiv.org/html/2505.02394v1#S3), declares K=[8], β=1/8 and P48p. Their general §2 theorem already allows any suitable ambient lattice; the density mechanism/choice of β is not new. Their concrete 47D discussion does not say all norm-eight choices are equivalent, list other extremal parents, or give the orbit correspondence/count.
- [Nebe, A Fourth Extremal Even Unimodular Lattice of Dimension 48](https://arxiv.org/abs/1312.3780) for the P48m construction, extremalness and distinction; [Nebe, 2017, Symmetries of Discrete Structures, slide 31](https://www.math.rwth-aachen.de/~Gabriele.Nebe/talks/DMV2017.pdf#page=31) for the later explicit full group orders; [Nebe, Boris Venkov's Theory of Lattices and Spherical Designs](https://www.math.rwth-aachen.de/~Gabriele.Nebe/papers/venklat.pdf) for Venkov's extremal-shell design theorem.
- Live opening comparator blob hashes: unrestricted LOWER_BOUNDS_1_96.md 84066f560380a5045e507dfc36766d0d3b6c9796, lattice-only LATTICE_LOWER_BOUNDS_1_48.md 3a0b37a85910e3485c0b0e326dd6f5e4e0fa7866. The separate Dorofeev–Sun–Wang companion repository distinguishes CHLWW-parameter 45D P48m/P48q from 47D CS82 P48p and did not document the above tied 47D classification in the inspected sources. Further historical literature could still contain related observations.
