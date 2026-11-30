# Adaptive exterior cones in dimension 4

30 November 2026. The ordinary density of any packing of congruent 4-balls is **strictly below 0.628063960**, improving the [previous 0.628067239](../d4-sign-graph-credit-20261130/) and [Kevin Li’s bound as shown by Cohn](https://cohn.mit.edu/sphere-packing/#31). The 5–7D rows do not change. We import [Li’s truncated Voronoi estimates](https://github.com/Felpix-Studios/sphere-packing/tree/9f99d46e7a8e2e9417181bc82629c93f575b9539/preprints/D4), do not rerun his original full drivers, and retain the independently checked [interior credit >0.00000259](../d4-sign-graph-credit-20261130/).

## Cover the sphere of directions using disjoint exterior cones

Use the [saturation and Delaunay hinge argument](../voronoi_exterior_4_7_20261130/) at centre separation 2. The bounded Voronoi cell contains the unit ball. Its vertices have norms at least q₀=√(8/5), and one has norm greater than q₁=1.27828. With crop radius R=√(3/2), each tip q≥q₀ yields volume V(q)=π(q−R)⁴/[3(q²−1)^(3/2)] outside the crop and directions within angular radius w(q)=atan((q−R)/(R√(q²−1))) of its axis. This uses the exterior cone idea of [Bhattacharjee et al., v12](https://doi.org/10.20944/preprints202606.0856.v12), §7.10.

If there is a vertex with norm at least H=1.308, shorten the tip to H. Another vertex has projection at least 1 along the opposite direction, because the cell contains the unit ball. Its q₀ cone is disjoint from the H cone (their axes are more than π/2 apart and their widths sum to less than π/2). The two volumes exceed 0.00008971.

Otherwise all norms are in [q₀,H]. Order vertices by nonincreasing norm. Retain the next vertex only if its direction is separated from all preceding retained ones by more than the sum of their angular radii w. This gives disjoint cones. For any direction u some original vertex v has u·v≥1. If v was discarded, its angle from its earlier retained blocker q is at most 2w(q), since w increases. The angle from u to v is at most arccos(1/q) since |v|≤q. If v was retained the same bound only improves. Consequently the retained axes cover S³ by angular caps of radius β(q)=arccos(1/q)+2w(q), with normalized areas p(q)=(β(q)−sin(2β(q))/2)/π. Thus Σp(q)≥1. The first retained tip exceeds q₁.

## Pay for the cover

The exact rational/Taylor replay checks on [q₀,H] that β<0.9, β′<3.2, V′>0.0003576 and p′/4000<0.00034134. These follow by differentiating w=atan b with b′=(Rq−1)/(R(q²−1)^(3/2)), and by V′=(π/3)(q−R)³(q²+3Rq−4)/(q²−1)^(5/2). Use p′=(2/π)sin²(β)β′ and sin(0.9)<0.8. In particular V−p/4000 increases. Directed bounds at the baseline norms are V(q₀)>0.00000586, V(q₁)>0.00001702, p(q₀)<0.079 and p(q₁)<0.091.

If there are at least 13 retained tips, the first plus twelve at baseline norms already give >0.00008734. Otherwise put k≤11 for the number after the first. Sum the V−p/4000 inequalities, using Σp≥1. The combined exterior volume is greater than 0.00001702+k·0.00000586+(1−0.091−k·0.079)/4000, which is at least 0.00009148 for k≤11. Thus uniformly there is **>0.0000873** beyond the crop.

This replaces the old exterior term, not adds to it. The interior 0.00000259 term remains disjoint. For the unit ball volume use π²/2<(355/113)²/2 and for the original Li quotient use 0.628071145232134. Average the resulting cell volumes over periodic saturated approximants, as in the antecedent. Exact outward arithmetic gives the advertised strict ceiling.

Run `node replay.cjs` with no dependencies or downloaded inputs for the analytic numerical inequalities. Expected rational-enclosure diagnostic: 0.6280639597771739, rounded safely outward to 0.628063960. The replay does not recertify the imported truncated cell or interior credit.
