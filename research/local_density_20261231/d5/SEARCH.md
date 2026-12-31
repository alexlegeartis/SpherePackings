# Discovery record

This page records how the final certificates were selected. Verification requires no numerical optimizer. It starts from the integer matrices and tangent vectors in [certificates](certificates).

## Locating the losses

Reconstructing the December 30 calculation gives a minimum of 6677.860418295… millionths at 43 near sites and middle bands 0 and 1. Keeping the exact angular gains changes this to 6678.266706612…. With this change and the radius-dependent upper cosine for each pair of marks, the original ledger has nine cases below the gain required for 0.5041 and 178 below the gain required for 0.50405. Of the 178, 129 use four marked sites. This count depends on the chosen sufficient inequalities.

The three lowest cases had two, zero and one middle sites. A variance improvement alone cannot help the zero- or one-mark cases. The final calculation uses four types of refinement.

## Direct tests of the pair amount

Inspecting the values of the Li pair residual at fixed distances showed large amounts between its narrow angular minima. A constant payment over a broad price interval misses much of this information. We instead optimized a tangent against the sum of its radial term and the full pair amount, restricting the third side at changes of the transfer rule.

The numerical search used a positive definite factorization of each radial block and the same scaling as [Urban's fit.py](https://github.com/JUrban/sp2/blob/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/sprint/a44/d5/fit.py). The tangent objective is linear minus a sum of squares. A grid in the two radii and the legal cosine produced trial inequalities. The most violated local minima were added to a convex quadratic program solved by Clarabel 0.11.1. Rounding the coefficients at scale 10¹⁵ gave candidates. Several low-margin fits failed on the continuous domain, especially for the last middle band near cosine 0.558. We discarded those fits and separated the opposite-side intervals that have different transfers. Exact validation in [verify_mark.py](verify_mark.py) determines which fits enter the proof.

## Reallocating payments

The original transfer to each near–middle corner in band 4 is 190. The near–near corner has enough surplus to increase this to 283 or 251 on two radial subintervals. That change alone left the one-mark branch around 2.14 too weak because the opposite side could pass just above 2.01. In the adjoining class of triangles a transfer of 95 from the corner with the short middle edge covers the loss. All prior payment requirements survive the change.

## Angular and volume tests

We adapted the signed three-point refinement in [Urban's search.py](https://github.com/JUrban/sp2/blob/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/sprint/a44/d5/search.py) to the two-edge term on page 5 of the note. For each trial we optimized perturbations of the corrected matrices on selected eigenspaces, scanned the ordered Gram domain and added high residuals. The trivariate polynomial has degree at most 14 in each coordinate. Trial coefficients and the scalar pair kernel were rounded at scale 10¹¹. The solver's feasibility labels and the sampled objective are excluded from the proof.

The number of common anchors was originally charged for every nonedge. Retaining triples with a missing edge changes the relevant cost to the number of possible fourth vertices of that triple. A cutoff of −0.06 and the degree-seven polynomial in the note worked well with the new charge. This cutoff is a verified choice. No optimality claim about the polynomial family is needed.

For the three-shell test, integrating the lower polynomial over the uniform simplex retained the distribution of the regular quadratic form. Merely evaluating that factor at its mean lost part of the four-cap contribution. The historical two-shell test used here requires only the older four-cap constant.

The four-mark rule was chosen to raise the worst case across the 330 band multisets. It improves 325 rows relative to the recomputed earlier estimates in `previous_gain`. The remaining five rows retain their earlier estimates because the new transfers preserve the required pair prices. Taking this maximum has no effect on the bottleneck.

## Final comparison

Tightening the three-shell tolerance from 1/250 to 71/20000 adds 6.3855 millionths for a star with 45 near neighbors. The same coefficient matrices pass both angular checks. Six further cases have all middle distances at least 2.25, so the two inner shells agree with the near set. Using both shells removes the former second-lowest case. The limiting class now has 45 near neighbors and a single middle neighbor in [2.14, 2.18).

## What remains open

The first rows of [coverage.csv](coverage.csv) show where this proof loses the most. A gain of about 8964.469 millionths would be needed for 0.504 at the current exterior fraction. No certificate for that target was obtained. Rows of this table are bounds on classes of neighborhoods. They give no proof that an extremal packing realizes any individual row.

The exploratory optimizers are not part of this verification package. The archived witnesses, proof and replay scripts suffice to recompute the stated bound. Numerical trials can vary with the search implementation and solver.
