# Research index

[Browse every research directory by method, dimension or status](CATALOG.md) · [Current bounds](../BOUNDS.md) · [Reproduction guide](../REPRODUCIBILITY.md)

This page highlights selected studies. Each dated comparison uses the evidence available at the time.

## Current bounds

The [31 December local volume study](local_density_20261231/) lowers the unrestricted upper bounds in [5D](local_density_20261231/d5/), [6D](local_density_20261231/d6/) and [7D](local_density_20261231/d7/). The [comparison table](local_density_20261231/results.csv) separates the local calculation from the effect of the exterior estimate in each dimension.

The [common-neighbor study on 30 December](common_neighbors_20261230/) lowers 48 unrestricted and 54 lattice upper bounds relative to the shared-edge snapshot. The largest decreases are **0.027563% in unrestricted 72D** and **0.407030% in lattice 95D**. A fixed-kernel comparison separates the first lifted moment from the count formula in 24 cases and the tetrahedral correction from the first moment in 23 cases. [Current 1–96D table](common_neighbors_20261230/appendix.pdf) · [CSV](common_neighbors_20261230/bounds-1-96.csv) · [Research note](common_neighbors_20261230/note.pdf) · [Controlled comparisons](common_neighbors_20261230/matched.csv) · [Replay](common_neighbors_20261230/#replay)

### Earlier passes on 30 December

The [shared-edge study on 30 December](edge_triangles_20261230/) lowers all 48 unrestricted bounds in 46–93D again. The largest total decrease is **0.21180% in 69D**. In 24 dimensions the shared-edge certificates beat every radial refit through degree 151 of the retained control matrices and their nonnegative mixtures at the fixed scale. The largest decrease against the best fitted control is **0.02450% in 76D**. Lattice entries are unchanged. [Shared-edge table](edge_triangles_20261230/bounds-1-96.csv) · [Proof](edge_triangles_20261230/PROOF.md) · [Dual comparison](edge_triangles_20261230/CONTROL.md) · [Replay](edge_triangles_20261230/#replay)

The [second pass on 30 December](weighted_lines_20261230/) lowers 48 unrestricted and 71 lattice bounds relative to the first pass. The largest decrease is **12.6381% in lattice 35D**. [Second-pass table](weighted_lines_20261230/bounds-1-96.csv) · [Proof](weighted_lines_20261230/PROOF.md) · [Verification](weighted_lines_20261230/#replay)

The [first pass on 30 December](natural_upper_20261230/) lowered 51 unrestricted bounds and 82 lattice bounds relative to the frozen registry and the earlier 50D lattice calculation. Counting each scope and dimension once, the two passes improve 54 unrestricted and 82 lattice entries. The registered histories are unchanged.

The [29 December unrestricted table](deep_poles_20261229/BOUNDS.md) covers 42 open dimensions through 48D. The [new certificates](deep_poles_20261229/) improve 29 entries, including **Δ₁₆ < 0.0224267588047227**. [Methods](deep_poles_20261229/METHODS.md) · [Verification](deep_poles_20261229/#replay) · [CSV](deep_poles_20261229/bounds.csv) · [JSON](deep_poles_20261229/results.json)

The [cyclic kernel proofs](cyclic_lattice_20261229/PROOF.md) lower ten lattice density upper bounds in 13–15D and 17–23D. [Exact tests](cyclic_lattice_20261229/verify.sh) · [Bounds](cyclic_lattice_20261229/results.csv) · [Additional hypotheses for equality in 23D](cyclic_lattice_20261229/DESIGN23.md).

The [1–96D lower-bound table](../LOWER_BOUNDS_1_96.md) gives the current occupied-density floors. The [history for each dimension](../records/README.md#by-dimension) links past improvements to their [literature sources](../records/REFERENCES.md) and [dated evidence](../records/reports.csv).

## Earlier unrestricted upper bounds

The [first 29 December 16D proof](origin16_20261229/) gives **Δ₁₆ < 0.0224272309574409**. It includes a [degree-155 dual comparison](origin16_20261229/PROOF.md#3-a-limit-on-refitting-urbans-original-data) and supplies the [baseline for the latest results](origin16_20261229/results.json).

The [wide-star certificates](wide_stars_20261228/) improve 25 unrestricted upper bounds. The [28 December table](wide_stars_20261228/BOUNDS.md) covers 42 open dimensions. [Nine dual comparisons](wide_stars_20261228/#radial-controls) quantify the gains beyond refitting earlier radial coefficients.

The [preceding 28 December certificates](variable_poles_20261228/) improve [42 unrestricted upper bounds through 48D](variable_poles_20261228/BOUNDS.md). They use a [signed dihedral estimate](variable_poles_20261228/EXTERIOR.md) and [variable pole vectors](variable_poles_20261228/PROOF.md) with an all-degree comparison in 26D.

The [weighted neighborhood proofs](weighted_stars_20261225/) lower the unrestricted upper bounds in [36 dimensions](weighted_stars_20261225/BOUNDS.md) and certify limits of the scalar count method in 37D and 44D.

The [preceding unrestricted table](contact_layers_20261225/BOUNDS.md) covers 42 open dimensions through 48D. See [the vertex argument](vertex_transfer_20261225/) in 5–7D and [the angular and radial certificates](contact_layers_20261225/) in 9–23D and 25–48D.

The [earlier 37D refinement](nested_counts_37_20261225/) uses nine near-contact counts and includes a dual bound on further radial gains.

The [84 two-shell release certificates](two_shells_20261225/) include 37 bounds below the values in the earlier Cohn snapshot.

See the [25 December comparison](cohn_listing_20261225/) for external bounds through 48D.

The [project upper-bound table](../README.md#general-upper-bounds) includes the
December 4–7D refinements. The [registry](../RESULTS.md) retains the earlier
4–7D certificates and the [compact profiles](compact_profiles_20261212/) in
9–23D and 25–48D.

## Research and verification

A successful experiment enters a leaderboard only after a complete certificate
replay and a documented comparison with the registered result. An improvement
over a named comparison is labeled with that comparison; a best-known or SOTA
claim additionally needs a dated literature review. Numerical objectives,
capped searches and unembedded abstract Gram matrices remain research.

Discovery histories stay here even when a result succeeds. Proof inputs already
linked from a leaderboard can also remain here: moving them would break their
replay and provenance paths. Historical certificates remain available after a
stronger result replaces their leaderboard entry.

## Packing searches of 29 December 2026

These experiments give restrictions and constructions at or below the current density records.

- [Low-dimensional search](low_dimensional_search_20261229/), [oblique periods in 10D and 11D](oblique_periods_and_witt_20261229/), [Witt slabs and glides](witt_slabs_and_glides_20261229/) and [transverse changes in 11D](witt_transverse_20261229/).
- In 39D, [the FCC lift](e7_fcc39_20261229/), [E7 and A11 blocks](e7_a11_39_20261229/), [partially occupied layers](partial_layers_39_20261229/) and [mixed neighbours](mixed_neighbors39_20261229/) test four routes to denser packings.
- The [isometry study in 39D, 41D and 42D](nonisometric_packing_atlas/dim39_42_20261229/) classifies equal-density examples within the specified models.

## Lower bounds of 25 December 2026

- [Exact replay of Kummer’s eight translates in 26D](kummer26_20261225/), with the minimum checked over all translates and a [proof of strict local optimality in every fixed finite supercell](kummer26_20261225/RIGIDITY.md).
- [Two MW92 triangles in 87D](mw92_triangles_20261225/), a six-translate packing improving the unrestricted bound by 0.745027283%.
- [MW92 disphenoid section in 89D](mw92_disphenoid_20261225/), a 0.721684648% lattice gain. The unrestricted bound is unchanged.

## Lower bounds of 12 December 2026

- [29D lattice from A3 layers on Bacher’s lattice](bacher26_layers_20261212/).
- [38D triangular lift over five E7 blocks](e7_triangular38_20261212/), improving both lower bounds by 8.87%.
- [MW64 parity sections in 53D and 55–59D and a periodic packing in 66D](mw64_parity_20261212/). The 53D, 55D and 66D results were superseded below.
- [53–55D sections of a Barnes–Wall sublattice](bw64_layers_20261212/SECTIONS.md), including gains over Leterrier’s 54D theorem and the printed 55D thesis target.
- [Triangular and face-centered cubic layers in 66D and 67D](bw64_layers_20261212/).
- [Displaced MW80 layers in 81D and 82D](mw80_tilt_20261212/).
- [MW92 lattices in 86–89D and separate periodic packings in 86D, 87D and 89D](mw92_dual_20261212/).

The [19D Coxeter–Todd layer bound](k12_e7_nonperiodic_20261212/) rules out improvements for the stated range of E7 scales even with arbitrary vacancies and nonperiodic choices of shifts. Both 19D records remain unchanged.

## Reconciled branches

| Workstream | Outcome and current location |
| --- | --- |
| [Density breakthroughs, 13 November](density_breakthroughs_20261113/README.md) | Already merged. Exact finite certificates, rejected candidates and local-optimality results; the 36D lower bound is certified in [constructions/dim36](../constructions/dim36/). |
| [Higher-dimensional constructions](novel_routes_20261113/README.md) | Already merged with the density branch. Certified lower bounds are linked from the lower-bound leaderboard; later improvements take precedence. |
| [Radial enrichment, 14 November](radial_enrichment_20261114/README.md) | Already merged. Historical certified improvements in 45D–47D, now superseded by the profile certificates selected in the registry. Discovery failures and proof exports remain available. |
| [Non-minimum-basis sections, 16 November](nonminimal_sections_20261116/README.md) | Unsuccessful randomized screen of 50,000 abstract rank-five forms. All three shortlisted forms fail exact minimum checks. No packing or leaderboard entry. |

The [branch reconciliation record](branch_integration_20261116/README.md)
pins all three branch heads and records fresh replay scope and leaderboard checks.

## Related merged investigations

| Workstream | Status |
| --- | --- |
| [Lower-bound search and follow-ups](lower_bound_search_20261114/README.txt) | Exact obstructions and unsuccessful low-dimensional searches, with explicit limits on what was excluded. |
| [Combined branch tools](combined_branches_20261115/README.md) | Certified upper-bound improvements plus lower-bound searches. The registry identifies the current certificates. |
| [Adaptive layers](adaptive_layers_20261115/README.md) | Certified constructions and finite research screens; see the lower-bound leaderboard for current values. |
| [Quaternionic P48n extensions](p48n_hurwitz_20261122/README.md) | Explicit lattices in 51–53D with determinant 4 and squared minimum 6. |
| [Explicit Γ72 extensions](gamma72_leech_layers_20261122/README.md) | Stronger 73–77D lower bounds and a 78D lattice, with complete integer half-coset enumeration. |
| [MW92 extensions](mw92_extensions_20261122/README.md) | Lattice existence bounds in 93–96D and a stronger nine-translate periodic packing in 96D. |
| [Four-E7 root-clique barrier](e7_four_block_root_barrier_20261205/README.md) | Exact exclusion of additive D7-and-higher bulk extensions across 915 four-field models. No new density lower bound. |
| [MW64 rhombus clusters](mw64_rhombus66_20261205/README.md) | Explicit 16-translate packing improves the unrestricted 66D density bound. |
| [MW104 section search](mw104_section_search_20261205/README.md) | Exact 104D parent reconstruction, symmetry split, and verified 92–96D section lattices below the current bounds. |
| [48D–96D audit](range48_96_20261115/README.md) | Exact constructions, source comparisons and dimensions where no improvement was obtained. |
| [CM-plane construction and frontier](cm58_20261116/FRONTIER.md) | Certified advances and rejected or unresolved targets. |
| [Correlated normals and Craig/code routes](simplex_normals_20261116/PROOF.md) | Certified 86D–89D improvements and a separately scoped unsuccessful code search. |
| [Nine remaining lower-bound dimensions](remaining_gaps_20261116/PROOF.md) | Exact Ne64 local-optimality certificate; exhaustive rejection of a bounded 64D form family; a 92D code symmetry obstruction. No new packing record. |
| [Tilted 55D lamination and source correction](tilted55_20261116/PROOF.md) | New certified minimum10 lattice; explicit norm6 counterexample withdraws the former55D claim. Improves the repaired lamination; no world-record claim. |
| [Cross-coset tilt in 55D; overlattice searches in 54D and 56D](cross_coset55_20261116/PROOF.md) | Further certified 55D gain of 0.064704%; a larger candidate and 348 overlattices have exact short-vector counterexamples. No new SOTA. |
| [MW56 projections against the full Leterrier55 target](mw56_projection55_20261116/PROOF.md) | Starts from published MW56. Exact distance witnesses and graph colorings exclude all coset subsets in 24 specified projection families from beating 116,783.149646…. No new lower bound. |
| [54D coset contacts and 55D local optimality](uneven_layers55_20261122/LOCAL_OPTIMUM.md) | Complete count of 2,499,741 closest points and a strict local maximum for the three-translate 55D packing. |
| [Characteristic-three 80D lattice](char3_80_20261122/README.md) | Exact determinant and minimum, with a short-vector obstruction for all index-two and index-three sublattices. |
| [40–42D, 44–45D and 47D actual-distance section sweep](p48p_k9_section_sweep_20261205/README.md) | Exact canonical-phase checks in three exceptional sections, 640 rank-four frames and 1,920 long rank-one frames of the P48p/K9 carrier, plus exact cyclic stacking in 45D. No density record. |

Use each package's own reproduction commands. `run_all.py` replays the registered
upper-bound proof chains; lower-bound and exploratory checks have separate runners.
