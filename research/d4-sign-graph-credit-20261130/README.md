# A sign-graph credit strengthens the unrestricted 4D bound

30 November 2026. The ordinary sphere-packing density in dimension 4 is **strictly below 0.628067239**, improving the [preceding repository bound of 0.628067445](../voronoi_exterior_4_7_20261130/) and [Kevin Li's displayed bound](https://cohn.mit.edu/sphere-packing/#31). This is a strict but small gain. It uses Li's pinned truncated Voronoi cell proof and its verified cap-credit formula as inputs, without rerunning his full drivers. Other dimensions are unchanged.

## From directions to sign edges

Use centre separation 2. Li's binding branch has 26 neighbors; the farthest cap is charged separately, and 22 of the 25 compact neighbors lie at distance at most 2.0161. If their half-distances are a,b ∈ [1,20161/20000], the direction inner product is at most (a²+b²−1)/(2ab). The derivatives in either variable are positive on this square. Thus t≤1−1/(2(20161/20000)²)<127/250.

Li's edge convention is t≥0. Set q(t)=t(t+1)(t+3/5)². Its coefficients in U_k(t)/(k+1) on S³ are (0.515,1.46,1.7325,1.1,0.3125), all exact positive rationals, and q(1)=5.12. The addition formula gives sum of q over unordered pairs in any m-subset at least (m/2)(0.515m−5.12). Off the graph q≤0; over edges q≤q(127/250). Consequently every m-subset has at least e(m)=max(0,ceil((m/2)(0.515m−5.12)/q(127/250))) edges; at m=20,21,22 these are 56,64,73.

If E is the edge count and d₁≥…≥d₂₂ are the degrees, deleting the k leading vertices gives sum_{i≤k} d_i≤E−e(22−k)+binom(k,2). The graph has independence number ≤5. Otherwise six mutually strictly negative unit vectors in R⁴ are affinely dependent; splitting positive and negative coefficients writes the same vector as two positive combinations with strictly negative mutual product, a contradiction. Each degree-d neighborhood therefore has at least F(d) edges by Turán applied to the complement, where F(d) is the sum of binom(s,2) for five balanced parts of total size d. This gives 3T≥ΣF(d) for the triangle count.

## Pricing the existing certificate

Li's verified credit is a(20E−W+T−696)+b(E−38)+cW+dT, using its exact four weights. Keep W=Σ binom(d_i,2) with its actual signed expanded coefficient c−a; replace T only by the lower bound ΣF(d_i)/3 with nonnegative coefficient a+d. The replay minimizes the relaxed credit over all sorted degree sequences allowed by the prefix bounds and sum 2E, using integer dynamic programming. The minimum is approximately 0.00003628112379104 (E=75), more than Li's current 0.00003368364921328 by **0.00000259**. This prices a relaxation of the realized graphs, not a conjectural extremal graph.

Substitute the larger credit into prefix 22 as in Li's [step 06](https://github.com/Felpix-Studios/sphere-packing/blob/9f99d46e7a8e2e9417181bc82629c93f575b9539/preprints/D4/verify/cpp/graph/src/step06.cpp) and [slack replay](https://github.com/Felpix-Studios/sphere-packing/blob/9f99d46e7a8e2e9417181bc82629c93f575b9539/preprints/D4/verify/cpp/slack/src/finish.cpp). The replay checks the prefix remains the maximum and the modified M=26 compact branch is still above the other 16 branch bounds, which we leave unchanged. This gains strictly more than 0.00000259 in every truncated cell. Add the [previous analytic exterior volume](../voronoi_exterior_4_7_20261130/) of more than 0.0000463; the two gains lie inside and outside the crop respectively, with no double counting. Use the old safe Li quotient 0.628071145232134 and the upper enclosure π<355/113 for the normalization by the unit-ball volume. Exact rational outward evaluation gives the stated strict ceiling.

## Replay

Download the three exact JSON inputs from Li's pinned release and pass them in this order:

1. [Graph weights](https://github.com/Felpix-Studios/sphere-packing/blob/9f99d46e7a8e2e9417181bc82629c93f575b9539/preprints/D4/verify/graph/work/completed/2026-11-25-checkpoint8-verification/d4/fresh/result.json) (Git blob c5be011c7dd913e43d87f8b4bbb74a6cec0cd1ed).
2. [Branch assembly](https://github.com/Felpix-Studios/sphere-packing/blob/9f99d46e7a8e2e9417181bc82629c93f575b9539/preprints/D4/verify/graph/work/completed/2026-11-25-checkpoint8-verification/v32-assembly.json) (blob 34d63c378dab05959eabc70037bd49c54cb47298).
3. [Final endpoint](https://github.com/Felpix-Studios/sphere-packing/blob/9f99d46e7a8e2e9417181bc82629c93f575b9539/preprints/D4/data/v36-endpoint.json) (blob 458745d414b6e4e3d6dea69590ccc667df32a3eb).

Run `node replay.cjs result.json v32-assembly.json v36-endpoint.json`. Expected floors: 56, 64, 73; minimizing E=75; outward comparison near 0.6280672371363932. The replay imports the geometric/slack certificates, not their validity from decimals.
