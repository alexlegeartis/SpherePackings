# Counting changes in sphere packing density

[Results](README.md) &emsp; [Dated references](REFERENCES.md) &emsp; [Full history](chronology.csv) &emsp; [Git and external inputs](reports.csv)

## Scope and dates

The question in each dimension is how much of Euclidean space can be filled with congruent, nonoverlapping balls. The histories run from a simple construction to the best **unrestricted** bound in the [catalog](../LOWER_BOUNDS_1_96.md). They include existence proofs. A record among lattices alone belongs in the [lattice tables](../README.md#lattice-only-lower-bounds).

The archive reconstructs progress from the sources we could identify. Early results may have circulated before publication. Beyond 48D many papers give a family or a theorem with no table for individual dimensions. In particular, priority in the older 33–38D tables and the intermediate steps above 48D remain incomplete. A strict increase means a change in this reconstruction. It does not settle worldwide priority.

| Label | Interpretation |
|:--|:--|
| Start | An elementary construction with no date attached |
| Year or date | Publication, preprint, dated report or general theorem |
| Documented | The cited evidence has this date. The result may be older. |
| Inputs | A retrospective deduction from the listed ingredients. The year dates the input, even when the calculation was made in 2026 |
| Bold contributor | A strict increase after the project started on 10 November 2026 |

The [reference list](REFERENCES.md) gives authors, locators, date qualifications and links. The [Nebe–Sloane catalogue](https://www.math.rwth-aachen.de/homes/Gabriele.Nebe/LATTICES/density.html) provides a cross-check on many center densities. The [historical survey by Conway and Sloane](https://neilsloane.com/doc/BEST/Me194.pdf#page=3) and [Leaps in Bounds](https://github.com/daniel-munro/leaps-in-bounds/blob/main/literature/bounds/sphere-packing.csv) help locate older references. In particular, the survey places the 9D construction in 1873. The [September 1970 paper](https://neilsloane.com/doc/Me7.pdf#page=3) already gives the 11D and 13D code packings often cited through the 1971 article.

For 56D, 72D, 80D and 88D, the formula based on E₈ and nested codes has a useful independent check in [Barnes and Sloane (1983), Table II](https://neilsloane.com/doc/Me96.pdf#page=11). For 83D use the [separate normal-lattice calculation](../research/bcs83_comparator_20261117/). The [MW family chapter](https://doi.org/10.1007/978-981-32-9301-4_13) and [source notes for high dimensions](../research/lattice_lower_49_96_20261122/SOURCE_NOTES.md) explain the parents and section estimates. The [59D calculation](../constructions/dim59/verify_literature_section.py) uses the stronger κ₁₃ section.

## Density and gains

Let Vₙ be the volume of the unit ball in dimension n. For centers with minimum separation s and t centers in a fundamental domain of volume C, the center density is δ = t(s/2)ⁿ/C. The occupied fraction is Δ = Vₙδ. For existence results we use the proved lower bound on δ.

The stored quantity is q = δ². This gives exact rational comparisons for many lattices and periodic packings. Where only an enclosure is certified, the input is a rational lower endpoint. The printed Δ is rounded **down** to 18 significant digits using the catalog's [rational bounds on π](../research/cross_dimension_lower_20261115/verify_to96.py) and an integer square root. Count changes before rounding. For example, the two 11D phase-slip advances differ only in the last few displayed digits.

Within a dimension the gain is 100 × (√(q₂/q₁) − 1) percent. Relative gains are rounded for display. A gain over the opening bound uses the two endpoints of the whole race. Adding step percentages would give the wrong answer. Densities in different dimensions are never summed.

For 60–63D and 91D the earlier guarantee is enclosed in an interval. A race result must exceed its **upper** endpoint. The two percentages shown use both ends of that interval. They compare guarantees and make no claim about the unknown exact density of a particular earlier packing. In 57–63D the logarithm prefixes in [Vardy, §4](https://doi.org/10.1090/S0002-9947-99-02169-8) have two decimal places. For a prefix b/100 the lower endpoint in the data is the greatest integer t with t⁵⁰ ≤ 2ᵇ. The [comparison audit](../research/novel_routes_20261113/audits/PROPAGATED_BENCHMARKS.md) gives the underlying numbers.

## Starting point

Take integer coordinates with balls of radius 1/2. Then q = 4⁻ⁿ and Δ = Vₙ/2ⁿ. This gives the exact answer in 1D. A triangular lattice of minimum 1 has cell area √3/2. In 3D the face-centered cubic cell with side √2 has four centers at minimum distance 1. These give q = 1/12 and 1/32. The 1611 date marks Kepler’s written account, well after people were already using such arrangements.

## Products

Normalize two packings to minimum distance 2, then take all ordered pairs of centers. Distinct pairs are separated in at least one factor, and the number of centers per unit volume multiplies. Hence q(a+b) ≥ q(a)q(b). The occupied fractions have different unit ball factors.

At each historical date the program inserts the strongest sourced value for each dimension and then tries every split in increasing dimension order. A product entry expands into its original factors at that date. For example, the 96D entry with 1611 inputs just uses 32 copies of the 3D packing. It makes no claim that anyone studied 96D in 1611. These deductions provide a continuous comparison where no dated construction was located. No contributor earns race credit for automatic products. After the opening we track documented results only.

## Existence bounds

We evaluate three classical **lattice** existence bounds as unrestricted lower bounds. [Vance’s survey, slide 17](https://sites.math.washington.edu/acmssem/2009/spherepacking.pdf#page=23) gives the formulas together. Write M = ζ(n) / 2ⁿ⁻¹.

| Year | Result | Occupied density at least |
|:--|:--|:--|
| 1905 | Minkowski, sphere case | M |
| 1947 | Rogers | nM / (e(1 − e⁻ⁿ)) |
| 1992 | Ball | (n − 1)M |

Hlawka’s later generalization reaches the same guarantee for balls. For a certified rational lower endpoint we sum the first 64 positive terms of ζ(n), bound e above by its Taylor sum through 30 plus 1/(30·30!), divide by the upper bound for Vₙ, square, and round down to a multiple of 10⁻⁵⁵. At these dimensions Ball’s estimate never exceeds the constructions already entered. Formulas carry their theorem dates. We do not attribute individual numerical evaluations to the authors.

## Opening comparisons and race evidence

The repository starts on [10 November](https://github.com/alexlegeartis/SpherePackings/commit/8236b99c88932c1669a47c1ca82de02738e03132). Opening comparisons are retrospective. They include corrections found in later audits so that catching up to an older result earns nothing.

* For 1–48D use [Cohn’s factors](../research/lower_bounds_1_96_20261122/cohn_inputs.json). In 36D this snapshot already included the project’s result. We restore KP₃₆ with δ = 2¹⁸/3¹⁰.
* For 49–96D use the earlier comparison column in the [high-dimensional audit](../research/lattice_lower_49_96_20261122/catalog.json) and the [stronger 89D and 90D comparisons](../research/external_comparison85_90_20261117/KL_PROOF.md). This uses the shared ingredients of the catalogs. Lattice-only record changes are excluded. The [November source review](../research/covering_and_deep_cosets_20261115/PRIORITY.md) explains what was known at each checkpoint.
* Before the first 1–96D table, the evidence includes the [57–71D benchmarks](../research/novel_routes_20261113/audits/), the [earlier range audit](../research/range48_96_20261115/) and individual construction packages. Each report links to its evidence **at the recorded revision**. The report date defaults to the committer timestamp in Moscow time. The three date overrides below use a dated source instead.
* Credits follow the construction or proof. Alexey Kravatskiy is the name used in [the project citation](../CITATION.cff). The importing Git account receives no credit for Cohn’s or Kummer’s work. A different proof of an already attained value earns no increase.

## Decisions on individual results

* **11D.** Two phase-slip bounds precede Cohn’s alternating slabs with δ = 577/16384. Entry `dimension_11.2` in the [MIT packing data](https://dspace.mit.edu/server/api/core/bitstreams/4f302e05-4b28-436b-bf36-06211efe90bf/content) dates Cohn’s modification to 27 November. The [project snapshot](../research/cohn_listing_20261128/snapshot.json) was taken at 22:21 UTC that day, already 28 November in Moscow. Day-only sources sort after timed reports on that day.
* **26D.** [Kummer’s preprint](https://doi.org/10.5281/zenodo.25582916) is dated 23 December. The [25 December verification](../research/kummer26_20261225/) supplies a stronger numerical enclosure of the same packing. One entry uses its certified floor.
* **30D, 33D, 38D and 82D.** The [30D lattice](../research/quaternary_29_30_20261122/) matches Vardy. In 33D and 38D a periodic packing reaches the density before a lattice matches it. The [82D binary plane](../research/packing83_85_deep_verified_20261117/) already reaches q = 2⁸²/3 on 17 November. Later ties are omitted.
* **53D.** The [classical Rogers comparison](../research/covering_and_deep_cosets_20261115/SECTIONS_PROOF.md) is stronger than the Blichfeldt estimate in the lattice catalog. We fold this recalculation into the opening bound. The [explicit section](../research/adaptive_layers_20261115/SECTION53_PROOF.md) earns the first increase.
* **55D.** The [2024 thesis](https://infoscience.epfl.ch/record/307330/files/EPFL_TH10417.pdf) prints a larger figure, but the stated lattice has a norm-6 period. The [correction](../research/tilted55_20261116/PROOF.md#external-source-correction) withdraws the earlier minimum-10 argument. We count strict increases above the repaired comparison. Four of those increases remained below the disputed printed number. The [Barnes–Wall section](../research/bw64_layers_20261212/SECTIONS.md) on 12 December finally exceeded it.
* **66D.** The [rhombus-cluster calculation](../research/mw64_rhombus66_20261205/) is dated 5 December. It survived in a local working copy and entered Git on 29 December. Its +0.9092% belongs between the 4 and 12 December results. This is a date of recorded work, with no claim of public release on the 5th.
* **88D and 89D.** [Sakamoto’s 88D construction (v2)](https://arxiv.org/abs/2609.15633v2) ties the earlier BCS density. The [25 December 89D lattice](../research/mw92_dual_20261212/) remains below the leading periodic packing. Neither changes the unrestricted record.

## Updating the history

Use a full Git checkout and Python 3.10 or later. No network access or plotting packages are needed.

1. For a historical result, edit [literature.csv](literature.csv). Each entry in `center_squares` is a dimension followed by an equals sign and a positive rational value. Record whether the date belongs to a publication, witness or input. Check any change in the opening comparisons against the underlying audit.
2. For a new race result, commit the construction and catalog update first. Add its full hash, attribution, dimension, squared center-density bound, method and evidence path at that revision to [reports.csv](reports.csv). Reserve date overrides for documented exceptions. Update the review cutoff in [history.py](history.py).
3. From the repository root run the following commands.

```sh
python3 records/build.py --write
python3 records/build.py
python3 -m unittest discover -s records
python3 research/lower_bounds_1_96_20261122/verify_table.py
```

The build checks that each revision and evidence path exists, each increase is strict, each released table is covered as of its date and all final rational values match the current catalog. The [full export](chronology.csv) includes both previous endpoints, the new q, the occupied fraction, relative gains, source and commit where applicable. These are provenance and arithmetic checks. Replaying a geometric proof requires the verifier in the linked construction package.
