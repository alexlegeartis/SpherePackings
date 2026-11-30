# 4D: an unanchored 24-site shell gate from a signed quartic angular surplus

## Claim and scope

Let 0 and 24 distinct additional sites y_i belong to an arbitrary packing of unit balls in R^4. Write y_i=(2+δ_i)w_i with w_i unit and δ_i≥0. Write σ=Σ_i δ_i and t_ij=w_i·w_j. Define p(t)=t^4−t^2/4 and the **signed** unanchored statistic

B=Σ_{i<j, t_ij≥−9/10} p(t_ij).

For the stronger test set M=Σ_i w_i w_i^T and b=B−||M−6I||_F²/4. Using b=B instead is a sufficient simpler test. If

σ≤3/100,     b≤1/25,     σ/8+(23/200)b≤461/100000,

the directional root-sum-square matching cost to a rotated unit D4 shell is <.37. No opposite pairs, anchor, initial tetrad, orientation, or restriction on the other centers is assumed. Tomar v2, Theorem 1.2, yields full Voronoi volume ≥8+(2437/20000)σ, with equality at volume 8 exactly for the canonical shell. In fact the Section 7.7 argument yields the same lower bound inside the √2 ball because its volume lower bound counts only P∩B∩J, where P is the shell polytope, B is the open √2 ball and J is the hull in Lemma 7.2. This is not a claim that the standard shorter clip of radius √(3/2) has volume ≥8. Remark 7.12 gives effective matching d<.021709 and every other center at distance >2.72, so this subset can never occur in a cell with 25–27 centers within √6.

Primary source: [Tomar v2, Theorem 1.2, Lemma 7.2, Section 7.7 and Remark 7.12](https://hexagonmath.org/pdf/2611.00390v2), pp. 1, 7, 14–15. Axis-recognition input: the projective part (before replacing the directions by actual pairs) of [the exact projective axis-recognition proof](https://github.com/alexlegeartis/SpherePackings/commit/5981a7c76df5a0926e8334d096ddafa6e624937d), §§1–4. The [companion replay](check.mjs) includes its rational inequalities and cubic graph enumeration, plus the new rational gates and exact numerical intervals.

The added implication is finite and genuinely uses all 24 directions without identifying any individual D4 center. It remains conditional on the measured angular statistic; it is not a new global upper density and does not solve unseeded M=24–27 for arbitrary volume-minimizing cells.

## Proof

1. **Physical cosine and automatic matching.** For physical radii 2+x,2+y at distance at least 2, the cosine is at most 1/2+(x+y)/4; the difference after multiplying by 2(2+x)(2+y) is xy(6+x+y)/2≥0. Therefore t_ij≤.5075 for all pairs. Call t_ij<−.9 deep. If a direction w has two deep neighbors, projection onto w and Cauchy–Schwarz on w-perp give their mutual cosine ≥.9²−(1−.9²)=.62, impossible. So the deep graph is a matching.

   Use p=(1+2U_2+U_4)/16 with the positive zonal kernels U_2=4t²−1 and U_4=16t⁴−12t²+1 on S³. One has Σ_ij U_2(t_ij)=4||M−6I||_F² and Σ_ij U_4(t_ij)≥0. Removing the diagonal explicitly gives
   Σ_{i<j}p(t_ij)=9+||M−6I||_F²/4+(1/32)Σ_ij U_4(t_ij).
   Since p(t)≤3/4, it follows that b≥9−Σ_deep p(t)≥0, for either choice of b. If even one of the 12 pairs is missing, then b≥3/4. Thus a passing shell has a perfect deep-opposition matching, without a priori paired labels.

2. **Charge opposition to b, not a uniform worst pair.** For the 12 deep pairs put ε_i=1+t_i. Then Σ_i(.75−p(1−ε_i))≤b. On [.9,1], p'(r)≥2.466, so each ε_i≤.04/2.466<.017. On [.983,1], p'(r)>3.3, hence Σ_i ε_i≤b/3.3. Write w_i^±=v_i±a_i u_i with v_i perpendicular to the unit u_i, x_i=||v_i||²=ε_i/2, a_i=√(1−x_i), and X=Σx_i≤5b/33≤1/165.

3. **Transfer the joint radial/angular charge to projective axes.** Put σ_i=δ_{i,+}+δ_{i,−}. Orient a pair of axes so their dot is nonnegative, and average the two same-sign cosines of actual sites. This gives a_i a_j |u_i·u_j|+v_i·v_j≤.5+(σ_i+σ_j)/8. We have a_i a_j≥1−X and 1−a_i a_j≤(x_i+x_j)/(1+√(1−X))<.501(x_i+x_j) unless both x vanish, in which case equality is harmless. Also |v_i·v_j|≤(x_i+x_j)/2. Thus |u_i·u_j|−.5≤μ_i+μ_j, for μ_i=(σ_i/8+.751x_i)/(1−X). By (.751+.00461)·5/33<.115, the stated gate gives Σ_i μ_i<.00461 if b>0; for b=0 it is ≤.03/8<.00461.

   The earlier axis lemma uses exactly this budget (and nothing about the way the axes are found): a quartic harmonic moment excludes middle cosines and forces a cubic low-dot graph; the near-integer Gram matrix yields a K4 component; its eight orthants give quantitative recovery. It matches the 24 signed axes to rotated D4 with directional matching cost <√(2(.073²+.166²))<.257. Replacing ±u_i by the actual w_i^± costs √(4Σ_i(1−a_i))≤√(4·.501 X)<.111. Hence d<.368<.37<2/5, and Tomar applies. This is a joint relaxation of the previously assumed opposition condition: for example at σ=.01 the new gate allows b≤.02921, and the derived upper bound on total squared opposition chord is 4X≤(20/33)b, versus the earlier stipulated .0045. At σ=.02 and .03, admissible b is respectively at least .01834 and .00747.

## Exact legal non-antipodal example; signed vs positive-only

In rescaled coordinates, take the center 0 and three layers. In the first layer use the 12 ordinary D3 roots (two nonzero ±1 coordinates) at height e=1/205. In the second use the six signed coordinate axes at height 1+e. In the third use the six signed coordinate axes multiplied by c=√(1+2e−e²) at height −1+e. Multiply everything by √2 to return to minimum distance 2. Within-layer minimum squared distance in the rescaled units is ≥2. The first layer's horizontal separation from either axis layer is ≥1, and the axial gap is 1; the two axis layers have axial gap 2. Squared rescaled norms are 2+e², 2+2e+e² and 2. This is a small displacement of the already used 12/6/6 layer family, not a novel packing type.

Exact outward BigInt intervals give σ∈(.02944,.02945), B∈(.001163,.001165), and Σ_{nondeep}max(p,0)∈(.04463,.04464). So this real asymmetric shell passes the signed combined gate even with the uncorrected B; the positive-only test would fail. This shows why cancellations cannot simply be discarded. The companion replay also checks all 276 angular contributions and classifies the deep cutoff with intervals.

## Remaining volume inference

To exit the class, a crowded cell with 25–27 centers within √6 must violate at least one of the three inequalities for every 24-subset. The strongest plausible next task is to force the signed angular statistic to be small from genuinely low cropped volume and a measured radial budget, or to exploit its failure across actual nearby cells. This has not been proved. Direct pairwise cap-lens accounting at radius √(3/2) misses the positive p(t) contribution from nondeep negative angles (−.9,−.5), since the corresponding spherical caps have no overlap. The natural next test is a real rigidity or shared-neighbor relation involving those negative angular pairs, not a higher-degree fit or positive-only relaxation. The unrestricted comparator and .620 goal are unchanged.

Exact replay receipts: 40 rational checks, 9609 discovery labelings for connected 12-vertex cubic simple graphs (minimum parity score 12), five for size six (minimum 6); outward intervals for the 24-shell as above.
