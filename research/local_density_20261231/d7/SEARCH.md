# Search record for the seven-dimensional refinement

The numerical search selected coefficients. The replay starts from the saved rational witnesses and has no dependency on the optimizer or the search grids. The intermediate values below describe individual fits. They give no estimate of the optimum of the method.

## What changed

1. **Count dependence.** For a fixed collection of angular witnesses, the radial problem has fourteen column entries, three slopes and an intercept variable for the minimum of the three count functions. The square-completion term is concave. We fitted the radial inequalities on each shell, then added the worst ordered count triple as a constraint until the bound stabilized. A prefix-minimum pass finds this triple. The saved columns and slopes are rational. Each full interval is checked again by the radial verifier.
2. **Signed kernels.** We fitted one symmetric Chebyshev block at each transverse degree in each of the three nested families. A free Gegenbauer polynomial of degrees 1 through 12 on pairs accounts for repeated indices. In a search step at fixed nominal counts, the gain from the signed blocks, the polynomial and the scalar is linear. The radial matrix constraints use a joint sum of three rank-one terms. A lower bound on each affine coefficient at its two count endpoints gives a small semidefinite constraint on their joint action. The final verifier uses the full radial matrices.
3. **Angular separation.** The search used Clarabel, sampled ordered cosine triples and local maximization, including the boundary where the Gram determinant vanishes. We added points from boxes that failed the exact comparison. Some fits used further positive semidefinite corrections of lower degree. Rounding the blocks and the polynomial coefficients was followed by another exact matrix test. Safety margins in a triple inequality are already included in the saved scalars.
4. **Fixed count at the anchor.** After changing the degree-zero matrices, we recomputed the augmented form with the count fixed. On the first shell the localized features share the first three moments after omitting the anchor. Reoptimizing the radial tangent using these forms retains the extra degree-zero gain.

## Rejected and superseded fits

- A grid in the three cosines missed violations at nearly singular triples, including a nearly antipodal pair and a third direction close to orthogonal to that pair. The continuous check rejected those fits. The search was extended to the face given by `x = yz - sqrt((1-y²)(1-z²))` and to the failed boxes. Additional failures occurred along the boundaries of the piecewise first-shell price. The verifier covers both adjacent closed intervals.
- A first full partition allowed a gain of 1605 millionths. Higher transverse degrees and moving count 132 into the signed comparison increased the guaranteed gain to 1857. These intermediate endpoints were superseded. Their coefficient files are omitted from this replay package.
- Increasing the degree of the central kernels alone left the estimate constrained by counts near 126 in the innermost set. The final comparison separates counts 98–124, 125–132, 133–136 and 137–142 within the range 132–142 for the outer count. The first three cases use successively larger first-shell upper limits of 124, 132 and 136 in the angular payment. The new smallest case is E, closely followed by F. A stronger kernel confined to cases G–J would leave the stated bound unchanged.

## Interpretation

The reported counts minimize a relaxed cost over an integer box. They are useful for choosing where to improve an inequality. They do not exhibit a packing, a spherical code or a local extremizer. This package preserves the verification inputs, code and logs. It does not attempt to reproduce the floating-point optimization trajectory.
