# Exact volume and antisymmetric transfer for a finite three-layer collar in 4D

30 November 2026. Relevant published starting point: [Bhattacharya et al. v12, §3 Lemma 8 and §10.5](https://www.preprints.org/manuscript/202606.0856/v12), whose flow cancellation yields an unrestricted density result if one finds an adequate bounded antisymmetric transfer. Their presently uncovered actual 24–27 configurations are not assumed rare. Our result is a **volume mechanism for one explicit local geometry**, no unconditional density update.

## 1. Exact finite collar theorem (arbitrary 4D packing outside the patch)

Work in R³×R, unit-ball separation 2, middle site fixed at 0. Fix an actual rank-three horizontal lattice Λ of minimum length ≥2, covering radius r≤√2, covolume A. Write a=√(4−r²). There are two specified local layer heights −h_−,h_+ with a≤h_±<2a, and horizontal templates Λ+s_−, Λ+s_+ there. Require only that all points of those three nominal planes with horizontal coordinates of norm ≤16/3 occur in the actual packing; no condition on other sites. Then the true 4D Voronoi volume at 0 is exactly
  V=A(h_−+h_+)/2 ≥ 8.
In particular no global periodicity, exterior lattice, equality of the shifts, or angular opposition is a hypothesis. Using the [3D Kepler theorem](https://arxiv.org/abs/1501.02155), A≥4√2 (unit-ball volume divided by π/(3√2)); also a≥√2.

### Roof formula and why it survives all exterior cutters

Let D=Vor_Λ(0) in the horizontal plane. For x∈D, d_0(x)=|x|≤r; let d_±(x) be its distance to the two horizontal templates Λ+s_±. All these distances are ≤r where appropriate. Equality of squared distances to the central site and the nearest site in an adjacent layer gives roofs
  b_+(x)=h_+/2+(d_+(x)²−|x|²)/(2h_+),
  b_−(x)=−h_−/2+(|x|²−d_−(x)²)/(2h_−).
Their difference is at least (h_-+h_+)/2·(1−r²/(h_+h_-))≥0, by h_+h_-≥a²≥r². The nominal central region P consists of x∈D and z between these roofs. Its maximum |z| is bounded by max B(h_±), B(h)=h/2+r²/(2h)≤a+r²/(4a)≤2. For the last two inequalities use monotonicity at h≥a≥r and (a−2)(3a−2)≤0. Hence P⊂B_√6.

The full 3D horizontal cell D is already fixed by sites of length ≤2r: on any ray leaving D, at its boundary there is a tied lattice site y with |y|≤2r, and its strict outward inequality excludes every farther point on the same ray. Also the adjacent-layer nearest sites at x∈D have horizontal norm ≤2r. Therefore the actual Voronoi cell is contained in the nominal P.

Conversely, an arbitrary unmarked cutter potentially beating 0 at some (x,z)∈P must have horizontal coordinate w with |w|≤r+√6. For this w, each of the three horizontal nominal nearest sites has squared distance at most r² and itself has horizontal norm ≤2r+√6<16/3. They therefore all occur in the specified finite patches. Physical separation forces the axial coordinate of the cutter to be at least a from each of the three layers. The two central gaps are <2a, so the cutter must be outside: e.g. on the upper side, its height β≥h_++a. At z≤b_+(x)≤B(h_+)≤h_+ (since h_+²≥r²),
  (β−z)²−(h_+−z)²≥a²≥r².
Even with horizontal distance zero the cutter cannot beat the upper layer's horizontal nearest site, and this site itself cannot beat the central site on P. Lower side is identical. Thus P is exactly the actual cell up to boundaries, even in an arbitrary exterior extension, saturated or not.

Finally D is a fundamental region for Λ. The integrals of d_−²,d_+²,d_0² over D are equal, because each is a translate of the same Λ-periodic nearest-distance function. Thus the roof integrals give the exact A(h_−+h_+)/2. No approximate volume or point counts are used here.

## 2. Explicit open neighborhood at the .620 volume target

If the nominal geometry above has h_±≤2a−1/500 and each nominal patch site is matched injectively to an actual packing center within ε≤1/2500, with central origin fixed, then
  V ≥ A(h_−+h_+)/[2(1+3ε)^4] ≥ 8/(1+3/2500)^4 > 7.961 > π²/1.24
(the last meaningful comparison is the displayed lower fraction versus π²/1.24; π²/1.24≈7.959358). In particular this is not a measure-zero exact crystalline criterion.

Let μ=1/(1+3ε), p∈P. For each nominal marked noncentral site y and its actual image y', nominal membership gives 2y'·p≤|y|²+2ε√6. Since |y'|≥2, |y|≤|y'|+ε, the right side is ≤|y'|²[1+(1+√6/2)ε+ε²/4]≤(1+3ε)|y'|². Its actual bisector thus keeps μp.

For any unmarked cutter possibly affecting μp, the same horizontal horizon proof applies since μ≤1. It must be at distance ≥2−ε from each nominal nearest layer site, so its axial distance from each layer is ≥a_ε=√((2−ε)²−r²)≥a−3ε/2. The latter follows after squaring from 3a−5ε/4≥4, using a≥√2 and ε≤1/2500. Since h_±<2a_ε, the cutter is outside, e.g. at β≥h_++a_ε. Comparing it at p (before shrink) to the nominal upper-layer closest site, the vertical squared gap is at least a_ε²≥r²−4ε. Thus 2cutter·p≤|cutter|²+4ε. Since |cutter|²≥4, μ again keeps its actual bisector. The preserved μP proves the bound. The companion exact fractions check 8/(1+3/2500)^4>7.961 and separately that it exceeds (355/113)²/1.24.

## 3. Genuine antisymmetric volume flow in complete layers

The same roof derivation applies if the full packing consists of stacked 3D periodic templates C_j (not necessarily translates of one lattice) with common horizontal period, covering radii ≤r≤√2 and unit-ball separation, and axial levels z_j. Each gap h_j≥a. Against an adjacent template the roof lies between h_j/2±r²/(2h_j), so adjacent roofs are correctly ordered. Nonadjacent layers cannot cut inside a roof interval by the same outside-site comparison. No assumption about a common orientation or opposed pairs is needed here.

On the positive-area overlap of the planar Voronoi territories of c∈C_j and c'∈C_{j+1}, transfer to c the integral of (|x−c|_h²−|x−c'|_h²)/(2h_j), where |·|_h is horizontal distance, and charge the negative to c'. This is exactly the nonplanar shift of their interface from the horizontal midplane. After transfers, the corrected 4D cell score at c becomes its horizontal 3D Voronoi volume times (h_{j−1}+h_j)/2. In a saturated stack h_j<4 (otherwise a vertical midplane admits another ball), thus positive-overlap transfers have geometric range at most √24 and magnitude at most vol(B_r³)r²/(2a); they satisfy the finite range and boundedness required by v12 Lemma 8. If the horizontal cells are not equal in volume, only their layer average is ≥4√2 by Kepler, not necessarily each individual score. Taking the mean over common horizontal periods and vertical layers still gives ≥8 by h_j≥√2; this is the scoped layer theorem, not a claim for arbitrary unlayered sites.

## 4. Exact count-only countercontrol: all sites in C counts with no donor of a different count

There are saturated, site-transitive, nonlattice 4D packings with every site having exactly 25 or 26 neighbors at distance <√6, and hence every such neighbor is itself of the same unresolved coarse count class. These illustrate why a degree-only donor premise cannot be assumed. Actual cell volumes in these examples exceed 8, so they do NOT refute any transfer hypothesis appropriately conditioned on a genuine volume deficit or low T (the truncated v12 crop is not low for these examples).

Take the 3D BCC lattice Z³∪(Z³+(.5,.5,.5)) with diagonal metric (401/100,1199/200,1199/200) in fractional coordinates, realized Euclidean by the corresponding diagonal scaling. Its minimum squared norm is 4. There are exactly 14 same-layer neighbors at distance <√6, 10 at distance ≤2.0161. Exact r²=2799/1600<2: by sign changes and integer translations take each coordinate in [0,.5]. Nearest integer and nearest half-center exchange under x→(.5−x). On the cut cube Σ w_i x_i≤4 maximize the convex Σ w_i x_i² at vertices. All are box corners or cuts of box edges; exact script checks max 2799/1600.

Set horizontal gaps via shifts
  s_A=(1/2,399/1199+1/1000,0), s_B=(0,1/3,1/3),
  h_j=√(4−dist(Λ,s_j)²).
The exact squared gap heights are A=560078861399/239800000000, B=2401/900. Across A, six actual squared distances <6 are (4,4,801199/200000 twice,1199801/200000 twice), with four within 2.0161. Across B the five are (4,1201/300 twice,3599/600 twice), with three within 2.0161. The finite arithmetic check is complete because short cross candidates must have horizontal distance² ≤r²+2<4 and w_min>4, hence coordinate shifts less than 1. All horizontal candidates are in the replay box. Nonadjacent layers have axial separation ≥2a>√6. These identities check the entire relevant shells and packing minimum; saturation follows since nearest vertical layer is at axial distance ≤max h_j/2≤1 and its horizontal covering radius²<2, so every point is at distance <2 from a packing center.

For 25, alternate gaps (A,B) and shifts (s_A,s_B). For 26, use (A,A) heights and alternating shifts (s_A,−s_A). Both are of the form T∪(t+T) for a rank-four period lattice T and one offset; x→t−x swaps their two translational orbits. They are not lattices: for the 25 pattern 2t has axial height neither 0 nor h_A modulo h_A+h_B since h_A≠h_B, and for the 26 pattern 2s_A∉Λ in the even layer. Thus the packs are site-transitive, with true common volumes ≈9.48874 and ≈9.17342 by the exact collar formula. Exact counts total (25,17 near) and (26,18 near). A finite-range isometry-equivariant antisymmetric net correction is zero at every site in these transitive periodic examples (all sums same, sum over period cancels), and no donor neighbor of a different coarse count exists.

The positive collar theorem uses local geometric structure rather than those coarse counts: a general C or G configuration need not have such a collar, nor has the fraction of centers with the collar been bounded. Hence the live unrestricted .629520189074 remains unchanged. The exact arithmetic pairs are replayable with `node verify.mjs` from this directory.