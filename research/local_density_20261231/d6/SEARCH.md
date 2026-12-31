# How the certificates were found

The search produced candidate coefficients. The replay starts from the saved rational coefficients and verifies the required inequalities. It needs no optimization software and makes no optimality claim about the fitted coefficients.

## Six dimensions

The refined 30 December argument was limited by a star with 78 near neighbors and a single middle neighbor. In that case the radius of the middle neighbor constrains all its possible angles against the near set, and the number of near neighbors is already known. Keeping a coefficient for this count in the radial lower bound permits a loss per near neighbor if the improvement at the mark pays for it.

For each choice of a mark band and reference counts, maximize the square-completion constant plus the self term and the two count terms on page 3 of the note. There are nine columns of length 16, through harmonic degree eight. Cholesky coordinates make the penalty a squared Euclidean norm. We solved convex quadratic programs with Clarabel, starting from subsets of a product grid and adding constraints at large residuals. The grid was split at every angular or radial price change. The sign restrictions on the count slopes give the half-infinite ranges used in the proof. A separate dense grid and margins helped find witnesses that survive the continuous tests.

The 24 files named `mP_K_B.json` contain the number P of marks, reference near count K and distance band B in the filename. The numerator list `v` has 147 entries divided by 10^15. Its final three entries are the self, near and other-middle coefficients. The file field `m` counts other middle neighbors at the reference point. The fields `slope` and `extra` record search settings. The verifier derives the required signs and prices directly.

We fitted new angular matrices around the upstream witnesses in eigenspaces of the corrected positive matrices. The objective was the angular gain before the triple error, with a small quadratic regularizer. Iterations added near-maximizers of the pointwise violation found by scanning slices of the cosine cube and local optimization. The saved files contain full rational symmetric matrices and scalar coefficients, scaled by 10^11. The checker uses the entire corrected blocks and recomputes the allowed error on the continuous domain.

Several fits looked adequate on a sampled grid and failed recursive subdivision near angular price changes. For example, the attempted one-shell test at 77 failed even with a tolerance of 0.00928 per triple. The proof uses the earlier zero-shell test there, with the original prices. On the 78-neighbor one-shell witness the verifier could not certify 0.0012. It certified 0.0017. Failure of an enclosure at a depth limit need not imply a counterexample.

## Seven dimensions

First combine the nested and localized degree-zero matrices. Complete the square at a fixed count and choose nonnegative multipliers of the normalized Gegenbauer polynomials by nonnegative least squares on the resulting positive quadratic form. For the two extra pair tests, optimize an unrestricted linear form in the fifteen coordinates simultaneously with a nonnegative Gegenbauer expansion in positive degrees. The sampled constraints use the breakpoints of the localized functions, the first-shell pair residual and the ramp above one half. Lower the constant coefficient after rounding and test each interval with exact Bernstein coefficients. The retained caps are 127 and 128.

The radial search uses three free slopes and three variables for the separate minima. Impose a linear constraint per admissible count, together with radial constraints sampled on each shell. The concave part of the objective is the radial square-completion intercept. Rounding the result leaves a finite set of rational inequalities. The verifier redoes the exponential bound and all integer minima. In `seven.json`, `y` stores the harmonic multipliers, `s` the slopes, `c` the radial vector, and `lp` the cap, linear form and pair coefficients for each extra test.

A trial without the remaining pair prices gave a local estimate near 1394.44. The selected coefficients give more than 1400.314. Raising the pair polynomial degree from 26 to 40 in a further numerical fit produced no useful improvement. The limiting gain differs from the low-count gain by about 1.32 millionths of volume. Improving only the localized row would soon leave the low-count range as the limiting case. These observations refer to specific fits and do not estimate the best possible result of the method.
