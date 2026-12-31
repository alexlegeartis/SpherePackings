# Two-edge triples and a packing bound in dimension five

**Research draft for independent review, 31 December 2026.** The computer-assisted calculation gives the unrestricted density bound **Δ₅ < 0.504048841974098**. It follows the cropped-cell approach in [Li](https://github.com/Felpix-Studios/sphere-packing/blob/7c17998e895690854512d486e44a824a00c4ee59/preprints/D5-D7/paper.pdf), [Urban](https://github.com/JUrban/sp2/tree/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/sprint/a44/d5), [Kravatskiy](https://github.com/alexlegeartis/SpherePackings/blob/53032767436ebe08463fe9c00934dd2efecf522e/research/natural_upper_20261230/PROOF.md#general-57d) and [the December 30 manuscript circulated by Maciej Nowicki](https://zenodo.org/records/25804237). It concerns arbitrary congruent-ball packings. The optimality of the D₅ lattice among unrestricted packings stays open.

[Proof note](note.pdf) · [LaTeX source](note.tex) · [All 1,155 cases](coverage.csv) · [Verification log](record/result.log) · [How the witnesses were found](SEARCH.md)

| Quantity | Value |
| --- | ---: |
| Previously reported upper bound in Nowicki's manuscript | 0.504110370575186 |
| Smallest new certified gain in millionths, displayed approximately | 7952.458929670019 |
| Conservative gain used in the theorem | 7952.4589 |
| Certified crop volume lower bound, rounded down | 10.442924305960359 |
| Strict density bound using the crop alone | 0.504053161709694 |
| Strict density bound including the previously proved exterior fraction | 0.504048841974098 |
| Decrease from the manuscript's stated bound | 0.000061528601088 |

The tightest branch has 45 neighbors in [2, 2.01] and one middle neighbor in [2.14, 2.18). In the case of 45 near neighbors and no other center closer than 2.50, all three Li shells coincide. When a center lies in (2.28, 2.50) it instead supplies a direction for the radial inequality, and only the first two shell matrices are used. The four-cap integration improvement is used in the three-shell branch. The two angular tests both retain the cost of a missing edge of a triple.

## Reading the case table

The column `previous_gain` recomputes the earlier witnesses using exact angular gains and the allowed cosines of marked pairs. The column `gain` gives the estimate selected for this proof. Larger values improve the volume bound. Of the 1,155 rows, 379 improve and 776 are unchanged. The four-mark rule retains the earlier estimate in five cases. In six cases with 44 or 45 near neighbors and all middle distances at least 2.25, the two inner shells coincide, so we use the full two-shell gain. The decimals in the CSV are for comparison. The proof uses the unrounded rational values.

## Replay

This directory contains new rational witnesses, the verification code, the source of the note and the recorded results. The cited input data and third-party checkers are external. The working environment used Linux, CPython 3.13.12, NumPy 2.5.4 and python-flint 0.9.0. Use a disposable copy of this directory with assertions enabled. The replay extracts external data under `nw/`. The replay can overlap the individual stages, using up to 33 compute workers including the exterior process.

1. Supply the original [research ZIP](https://maciejnowicki-hyperintelligence-eve.com/paper/25804237-haeurin-ii-nal-5-a-potential-world-record-upper-bound-of-0-504110370575186-for-unr/files/2/Haeuurin_II_D5_Research.zip) from the author-hosted copy of [Zenodo 25804237](https://zenodo.org/records/25804237), SHA-256 `d86f01fc4f7e3d5c0b403ea11887b615b1a24f493b1a343d3564f489cbb8c8dc`. Only the 16 JSON inputs and upstream hash list are read. No executable code from this ZIP is invoked.
2. Use [JUrban/sp2 at fcd7f65](https://github.com/JUrban/sp2/tree/fcd7f658e7b1b15bf1811608e59fe8775300dc1a) and [SpherePackings at a02c3e5](https://github.com/alexlegeartis/SpherePackings/tree/a02c3e5b5449c50e5ff5dd5c103c4a52074eea28). Use trusted checkouts. The verifier checks 48 pinned files by content.
3. Urban's code looks for [Li's data](https://github.com/Felpix-Studios/sphere-packing/blob/7c17998e895690854512d486e44a824a00c4ee59/preprints/D5-D7/data/D5/D5_BONF_R8_5_2BLK.json) in the sp2 directory at `external/Felpix-Studios_sphere-packing/preprints/D5-D7/data/D5/D5_BONF_R8_5_2BLK.json`. If needed, that exact file is also the member `Haeuurin_II_D5/certificates/li.json` of the research ZIP. Its SHA-256 is `c1f95d7f3f507f2fe4ab7b57f01432007da5d012d9d41c797230fc80df35b1f2`.

```bash
sha256sum --check SHA256SUMS
export PYTHON=/path/to/python
bash replay.sh /path/Haeuurin_II_D5_Research.zip /path/sp2 /path/SpherePackings
```

The wrapper uses the supplied paths offline. It recomputes all numerical certificates feeding the final ledger and overwrites the local logs and coverage table. Compare the output before rounding in `record/result.log`. Execution times and parallel log order can differ.

## What is checked

* `fees.py`, `ownang.py` and `ownrad.py` recheck Nowicki's charges, 12 angular tests and 209 tangents using the a44 implementation. The free 46-direction test is also verified with tolerance 1/14. `recompose.py` builds the common inverse-matrix quadratic form, the variance terms and the old case estimates.
* `transfers.py` proves that the two changes in local transfers preserve all previously required prices. `verify_mark.py` checks the 81 new tangents. The proof combines the pair term and the tangent before bounding on a continuous box. It also checks the constraints on the side opposite the marked corner.
* `four_volume.py` integrates the rational minorant against exact uniform simplex moments and bounds perturbations. `wedge.py`, `extra_layer.py` and `verify_wedge.py` check the two new 45-direction inequalities. Their certificates are `certificates/two.json` and `certificates/three.json`.
* `ledger.py` checks the assignment of the tangents in `certificates/assignments.json`, interval coverage, all integer tails and the density conversion. Besides the 776 retained estimates, 46 rows use direct tests, 325 use four marks, six use both inner shells, one splits at 2.50 and one uses a tighter tolerance.
* The exterior fraction is the December 30 value 857/10⁸, rechecked by the Kravatskiy replay. Its own output in `record/exterior.log` still reports the December 30 density using the old crop. The final ledger applies that fraction to the new crop.

The mathematical proof relies on the Li sign estimates, Urban's projected angle, regular triple and multiplicity estimates, and the exterior argument. The package checks the new finite inequalities relative to these results. It does not formally verify the background theorems, establish priority or certify any of the manuscript's additional volume-allocation claims.

The numerical search, verification code and draft were developed in Codex in a research session directed by Alexey Kravatskiy. Independent human review is pending.

## Alternate angular calculation

After the main replay the optional second check can be run in the same directory.

```bash
export A=/path/sp2/sprint/a44
"$PYTHON" -B crosscheck.py
```

This uses Urban's a32 multivariate kernel and Chebyshev majorants instead of the a44 power expansion and interpolation. The implementation uses a different dyadic scale, subdivision order and Gram exclusion test. Both angular gains agree as exact rationals. See [the second log](record/crosscheck.log). Both implementations rely on the same mathematical reduction.
