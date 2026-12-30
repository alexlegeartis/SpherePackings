# Reading the four sphere packing histories

[General lower](README.md) &emsp; [Lattice lower](LATTICE-LOWER.md) &emsp; [Lattice upper](LATTICE-UPPER.md) &emsp; [General upper](UPPER.md)

The quantity compared is **occupied volume fraction** Δ. At fixed dimension n this is the center density δ times the volume Vₙ of the unit ball. A single sphere count has no invariant meaning for an infinite packing. Enlarging the period cell multiplies the count without improving the density.

These histories describe the best results found in the cited sources through **29 December 2026**. They do not establish worldwide priority. The most conspicuous gaps are between the classical upper bounds and the recent certificate releases above 36D. We distinguish published results, numerical comparisons and recent proof packages. Inclusion of a preprint or repository result does not imply independent review.

## Counting rules

* Each dimension has four independent running comparisons. An unrestricted upper bound applies to lattices too. When it lowers the lattice ceiling it appears there with the suffix **general**. Contributor totals count it only in its original class. A lattice construction counts in both lower histories only if it beats both predecessors.
* The first row is an elementary reference. Later rows must strictly raise the lower bound or strictly lower the upper bound. Repeated proofs, rediscoveries and ties get no extra credit. Different enclosures of the same proof are consolidated. In particular the 17 November correction of the 47D and 48D lattice registry replaces the earlier displayed figures.
* Lower gains divide the increase by the old value. Upper reductions are 100 × (old − new) / old. Comparisons use rational arithmetic before display rounding. The charts and rankings use percentages. The upper rankings begin with the first in-window value in each dimension to avoid ranking a long historical gap as a recent gain.
* For upper bounds, ≈ identifies tabulated historical values. Their precision and the precision of percentages based on them are limited by the source. Other numeric upper displays round **up**, including enclosures of known optima. The upper CSV files hold the actual comparison operands, which can be exact fractions, enclosures or reported decimals. For example, the [13D determinant argument](../verifications/lattice/perfect_determinant_13/) has a strict effect far below the displayed precision. Lower displays round **down**.
* Dates use published years, preprint dates or documented sightings. **Documented** dates the cited evidence. The result may be older. Project timestamps are Git committer times in Moscow. A day without a time gives no within-day priority claim. An external input comes before a package that explicitly compares against it. We keep successive tables with distinct evidence even if archived together. Totals cover 10 November through 29 December 2026. A later source may refine these dates.

## Lattice lower evidence

The [lower-bound notes](SOURCES.md) explain the starting grid, product rule, existence theorems, dated witnesses and comparison intervals. [Lattice selection](lattice.py) filters the [historical inputs](literature.csv) **before** computing products and testing for improvements. Each product uses lattices throughout. A date marked **inputs** dates its ingredients. It does not award a discovery to the person who first supplied one factor.

* [Leech & Sloane, Table II](https://neilsloane.com/doc/Me14.pdf#page=26) distinguishes lattices from nonlinear code packings. We keep the 36D, 40D and 60D lattice constructions. Their 1971 P₆₄c packing is nonlattice. [Leech’s earlier doubling](https://doi.org/10.4153/CJM-1967-017-0) in §1.62 is a lattice.
* [Barnes & Sloane, examples (c) and (d)](https://neilsloane.com/doc/Me96.pdf#page=4) recover Bos’s 33–36D values using Construction D in 1983. In 64D their extended cyclic codes yield δ = 2²², stronger than the BCH example in Table I.
* [30D](LATTICE-LOWER.md#30d) illustrates the class distinction. A new lattice matching Vardy’s unrestricted packing advances the lattice chain. [11D](README.md#by-dimension) and [26D](LATTICE-LOWER.md#26d) exclude the multitranslate records of Cohn and Kummer from the lattice series.
* [Lattice reports](lattice-reports.csv) link to individual Git objects, including intermediate proofs between catalog revisions. The replay compares the endpoints with both published lattice catalogs and checks historical table releases. See the [1–48D](../research/lattice_lower_bounds_1_48_20261122/) and [49–96D](../research/lattice_lower_49_96_20261122/) verifiers for the two current catalogs.

## Classical bounds

The upper histories begin at Δ ≤ 1. This is sharp in 1D. [Classical calculations](classical.py) generate the following comparisons.

* Blichfeldt’s gauge gives (n + 2) / 2^(1 + n/2). We use the [1919 report for 3D](https://annals.math.princeton.edu/supplemental/2005/162-3/p01/proof_kepler.pdf#page=22) and the [1929 publication](https://www.math.u-szeged.hu/~vigvik/preprints/blichfeldt.pdf#page=4) for higher dimensions. The same historical survey supplies the 3D steps by Blichfeldt, Rankin, Lindsey and Muder.
* [Rogers’s 1958 simplex bound](../research/covering_and_deep_cosets_20261115/SECTIONS_PROOF.md) is (n+1) 2^(−n/2) E[(1+S)^(−n/2)], where S is the sum of squared coordinates of a uniform point on the simplex of n nonnegative coordinates with sum one. Expand in (1−S)/2. Integer simplex moments and a geometric tail after term 212 give rational upper enclosures.
* The [Levenshtein bound in Cohn & Elkies v3](https://arxiv.org/pdf/math/0110009v3) improves on the simplex comparison at 96D. The checker verifies a negative value of the normalized Bessel series at a rational argument to bound the first positive zero from above.
* [Mordell’s inequality](https://doi.org/10.1112/jlms/19.73_Part_1.3) bounds lattice center density in dimension n by (2δₙ₋₁)^(n/(n−2)). We apply it at the 8D, 9D and 12D optima. For 13D the pinned [rational benchmark](../LATTICE_UPPER_BOUNDS_9_48.json) preserves the precision needed for the next comparison.
* [Cohn & Elkies v3, Table 3](https://arxiv.org/pdf/math/0110009v3#page=23) give center densities in 4–36D. We multiply by Vₙ. Later inputs include [de Laat, de Oliveira Filho & Vallentin v1](https://arxiv.org/abs/1206.2608v1), [Cohn, de Laat & Salmon v1, Table 1.1](https://arxiv.org/pdf/2206.15373v1#page=5), [Tutunov et al. v2, Table 1](https://arxiv.org/pdf/2512.04829v2#page=9) and [Zubrilina v1, Table 1](https://arxiv.org/pdf/2610.35830v1#page=6), including the continuation on page 7. The [Leaps in Bounds compilation](https://github.com/daniel-munro/leaps-in-bounds/blob/main/literature/bounds/sphere-packing.csv) helped locate the earlier low-dimensional comparisons.

## Exact values

For exact cases the endpoint is the matching lattice construction multiplied by the unit ball volume. The [Cohn snapshot](../research/cohn_listing_20261225/snapshot.json) includes the bibliographic entries for Lagrange, Gauss, Korkine and Zolotareff, Blichfeldt, Mordell and later authors.

* In 2D [Thue announced the result in 1892 and returned to it in 1910](https://annals.math.princeton.edu/supplemental/2005/162-3/p01/proof_kepler.pdf#page=21). We date the entry to the second treatment. Fejes Tóth’s later proof gives the same density. In 3D Kepler’s 1611 conjecture becomes an upper bound with the 1998 Hales–Ferguson announcement, [published in 2005](https://annals.math.princeton.edu/2005/162-3/p01).
* The 4D entry uses the 25 December snapshot, which cites both [Li](https://hexagonmath.org/2612.02146) and [Jaswal](https://hexagonmath.org/2612.02584). One value, one transition. The attribution groups the two preprints without implying collaboration.
* The lattice 24D result dates to [Cohn & Kumar v1 in 2004](https://arxiv.org/abs/math/0403263v1). Unrestricted 8D and 24D use the 2016 preprints of [Viazovska v1](https://arxiv.org/abs/1603.04246v1) and [Cohn et al. v1](https://arxiv.org/abs/1603.06518v1). The lattice 9–12D and 16D determinations use the references in the [lattice catalog](../LATTICE_RESULTS.md).

## Upper evidence

[Upper reports](upper-reports.csv) records a source per observation. The builder checks project timestamps and looks up the actual endpoint in the indicated revision. The check covers data and provenance. Replaying a mathematical certificate is a separate operation.

* The early Git series follows RESULTS.json, LATTICE_RESULTS.json, NUMERICAL_BENCHMARKS49_96.md and LATTICE_UPPER_BOUNDS_9_48.json. The rows from the numerical comparison page use only explicit certified endpoints. We also include dated packages missed by these registries. In 4D the [two 30 November refinements](../COMPARISONS.md) still trail the stronger same-day Li comparison. They receive no credit here.
* [Zubrilina’s preprint v1 of 26 October 2026](https://arxiv.org/abs/2610.35830v1) gives 32 lattice upper bounds above 48D in [Table 1, v1](https://arxiv.org/pdf/2610.35830v1#page=7). In 49–96D the main lattice table compares the best applicable project bound with the lattice record just before our first improvement. General certificates are credited only in the general series. The [separate 50D audit](../research/lattice50_independent_20261117/AUDIT.md) is research only and does not enter the registered history.
* The November lattice comparisons use the [pinned Zubrilina revision](https://github.com/AstroNinja389/sphere-packings/blob/7b63ee2094b7489aea3da83349c547c8da4cb388/proofs/comparison.json). December inputs include the [Kremer comparisons](../research/compact_profiles_20261212/), [25 December snapshot](../research/cohn_listing_20261225/) and subsequent proof packages.
* The [26 December comparison](https://github.com/JUrban/sp2/blob/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/deliverables/comparison/README.md) already uses the [weighted stars](../research/weighted_stars_20261225/) release committed at 00:07 Moscow time. The [two Urban columns](https://github.com/JUrban/sp2/blob/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/sprint/results.csv) are successive results. The earlier one is identified by 59c8f90. Both use 26 December as a witness date. The final sprint improves the public comparison in 31 dimensions through 48D and all 48 above. In particular it leaves 11 prior public bounds intact.
* The 29 December sequence includes the [16D first pass](../research/origin16_20261229/), [later unrestricted endpoints](../research/deep_poles_20261229/) and [ten joint class lattice certificates](../research/cyclic_lattice_20261229/joint_classes/). We omit weaker controls released with a final proof. The two classes may end at the same upper bound because a stronger lattice theorem has not been located.

## Numerical comparisons

[Afkhami-Jeddi et al. v2](https://arxiv.org/abs/2006.02560v2) published numerical spinless bootstrap estimates in 2020. In open dimensions above 8D we show these beside the general history. For the largest available N in the [archived gap data](../research/cohn_bootstrap_baseline_20261117/gap_history1_96.json), multiply Vₙ by (gap/2)^(n/2). These estimates are excluded from record counts and percentage denominators. See the [conversion notes](../NUMERICAL_BENCHMARKS49_96.md).

## Rebuilding

Use a full Git checkout with Python 3.10 or later. Run `python3 -B records/build.py --write` after updating the evidence files. Run `python3 -B records/build.py` and `python3 -B -m unittest discover -s records` to verify the generated Markdown, charts, CSV chains, local references and catalog comparisons offline.
