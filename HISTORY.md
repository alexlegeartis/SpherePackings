# Sphere-packing research history

[Lattice lower](records/LATTICE-LOWER.md) · [Lattice upper](records/LATTICE-UPPER.md) · [Unrestricted upper](records/UPPER.md)

[Unrestricted lower bounds by dimension, 1–96D](records/README.md#by-dimension) · [Historical sources](records/REFERENCES.md) · [Contributor totals](records/README.md#contributors)

[Current tables](README.md) · [December](#december-2026) · [November](#november-2026) · [Limits of construction methods](#limits-of-construction-methods) · [Earlier certificates](#earlier-certificates)

Each entry describes the results and comparisons available at the time. See the [current bounds in 1–96D](BOUNDS.md) and the [25 December snapshot for both packing classes](research/cohn_listing_20261225/).

## December 2026

### 31 December · unrestricted upper bounds in 5D, 6D and 7D

The [local volume study](research/local_density_20261231/) lowers three unrestricted upper bounds. The table compares each endpoint with its immediate predecessor in the [record history](records/UPPER.md). Lower bounds and lattice optima stay fixed.

| Dimension | Previous upper bound | New upper bound | Decrease in density |
|---:|---:|---:|---:|
| 5 | [0.504110370575186](https://zenodo.org/records/25804237) | [0.504048841974098](research/local_density_20261231/d5/note.pdf) | 0.000061528601088 |
| 6 | 0.400172802308226001 | [0.400126728373247](research/local_density_20261231/d6/note.pdf) | 0.000046073934979001 |
| 7 | 0.316141764022889815 | [0.316129774346961](research/local_density_20261231/d7/note.pdf) | 0.000011989675928815 |

In 5D the new calculation retains the joint counts and variance recovery of the manuscript circulated by Maciej Nowicki. It also accounts for triples spanning exactly two edges. In 6D a sharper common-neighbor bound reduces the cost of a missing edge. In 7D joint matrix inequalities on three nested neighbor sets raise the guaranteed volume gain from 1400.314 to 1926.382 millionths relative to the intermediate 7D calculation. Only the strongest endpoint per dimension enters the study’s record chain.

### 30 December · upper bounds for general and lattice packings

Four studies lowered the general upper bound in **54 dimensions** (5–7 and 46–96) and the lattice upper bound in **82 dimensions** (13–15, 17–23 and 25–96). All lower bounds and known optima stayed fixed. The [numerical appendix](research/common_neighbors_20261230/appendix.pdf) and [CSV with witnesses](research/common_neighbors_20261230/bounds-1-96.csv) give the final comparison.

| Study in order of comparison | General decreases | Lattice decreases |
|:--|--:|--:|
| 1. [Exterior volume, profiles, lines and joint classes](research/natural_upper_20261230/) | 51 | 82 |
| 2. [Matrix coefficients and joint classes](research/weighted_lines_20261230/) | 48 | 71 |
| 3. [Triangles sharing an edge](research/edge_triangles_20261230/) | 48 | 0 |
| 4. [Common neighbors](research/common_neighbors_20261230/) | 48 | 54 |
| **Strict steps across the four studies** | **195** | **207** |

Each row compares a study with its predecessor. Several studies improved the same dimension. The largest cumulative decreases were **0.5330% in general 62D** and **29.2018% in lattice 33D**. The first study used the stronger [November audit](research/lattice50_independent_20261117/AUDIT.md) as its starting point in lattice 50D. The [history](records/LATTICE-UPPER.md#50d) retains the registered starting value.

The [four-point inequality](research/common_neighbors_20261230/note.pdf) enters 22 general and 28 lattice winners in the final study. The other winners use the ordinary cyclic sign. The [paired comparisons](research/common_neighbors_20261230/pairs.csv) separate the effects of the new constraint and reoptimization.

### 29 December · weighted stars and a wider 16D taper

The [new certificates](research/deep_poles_20261229/) lower 29 unrestricted bounds relative to the preceding release. The 35D reduction is 3.43154% and the 34D reduction is 2.79519%. Both of Urban’s verification programs checked the new 16D local data. The joint origin and radial replacement gives **<0.0224267588047227**. [Full table](research/deep_poles_20261229/BOUNDS.md) · [Eight dual comparisons](research/deep_poles_20261229/METHODS.md)

### 29 December · first unrestricted 16D certificate

The [16D certificate](research/origin16_20261229/) gives **<0.0224272309574409**. It improves on J. Urban’s **0.0224283516313014** in [Cohn’s table](https://cohn.mit.edu/sphere-packing/#data) and the [28 December project bound](research/wide_stars_20261228/BOUNDS.md) of **0.02299401389997333**. A finite dual certificate bounds the effect of changing the radial polynomial and the center vector alone in Urban’s comparison through degree 155.

### 29 December · lattice bounds in 13–23D

The [cyclic kernel certificates](research/cyclic_lattice_20261229/) lower ten lattice upper bounds in 13–15D and 17–23D. The [comparison with lower bounds](research/cyclic_lattice_20261229/MATCH.md) separates the unconditional results from the [conditional equality in 23D](research/cyclic_lattice_20261229/DESIGN23.md). [Urban’s exact 16D result](research/cyclic_lattice_20261229/URBAN.md) concerns lattice packings.

### 28 December · variable poles and wide stars

The [first set of 42 certificates](research/variable_poles_20261228/BOUNDS.md) improved all open unrestricted upper bounds through 48D in the 28 December comparison. Cohn’s table then credited 31 of those bounds to Urban and 11 to this project. The [wide-star refinement](research/wide_stars_20261228/BOUNDS.md) improved 25 of the 42 project bounds, with the largest reduction of **7.316821% in 33D**. [Nine dual comparisons](research/wide_stars_20261228/PROOF.md) quantify the scope of refitting the earlier coefficients.

### 25 December · 42 unrestricted upper bounds

The [complete comparison](research/contact_layers_20261225/BOUNDS.md) separates decreases against the dated Cohn listing from gains over previous project results. The [Voronoi proof](research/vertex_transfer_20261225/) uses all flags at a common Delaunay simplex. The [39 higher-dimensional certificates](research/contact_layers_20261225/) include independent outer angular blocks, widened spherical code bounds and degree-135 radial fits.

### 25 December · near-contact counts in 37D

[Nine spherical certificates](research/nested_counts_37_20261225/) improve the 37D two-shell bound below by 0.318241%. A finite dual certificate limits further gains from the same radial program to less than 0.002%.

### 25 December · unrestricted upper bounds

The [84 certificates](research/two_shells_20261225/) include two-shell kernels for 34 dimensions and one-shell profiles for another 50. They lower 37 entries from the snapshot below and nine previous project bounds in 49–58D. The [59–96D comparisons](research/two_shells_20261225/BOUNDS.md) use numerical targets.

### 25 December · external comparisons

Cohn’s tables now include the 29D lattice lift and both 38D results. The [updated comparison](research/cohn_listing_20261225/) records the new 4D optimum, Kummer’s 26D packing, the change in 44D lattice credit and all 43 unrestricted upper bounds.

### 14 December · Voronoi upper bounds

The comparisons below use Hashimoto’s version 1.0.1. The subsequent [25 December figures](research/cohn_listing_20261225/#unrestricted-upper-bounds) are smaller in all four dimensions.

**14 December, unrestricted 4D and 5D:** [Full and coupled Voronoi flags](research/d4-d5-coupled-flag-exterior-20261214/) give **<0.627821923471** and **<0.504437298991825**, below the reported Hashimoto values in both dimensions (Zenodo v1.0.1, [DOI](https://doi.org/10.5281/zenodo.25161938)). Exact arithmetic replays the new exterior estimates, with Li's pinned pointwise crops as inputs. Together with the 6D and 7D notes below this improves all four reported unrestricted 4–7D endpoints.

**14 December, unrestricted 6D:** [Full Voronoi flag exterior](research/d6-full-flag-exterior-20261214/) proves **<0.400340437136745**, improving the [reported Hashimoto bound 0.4003404371814636](https://leapsinbounds.org/constants/sphere-packing-6/) (Zenodo v1.0.1, [DOI](https://doi.org/10.5281/zenodo.25161938)). This uses the pinned Li pointwise crop and independently checks the new exterior fraction in exact rational arithmetic.

**14 December, stronger unrestricted 6D:** [Coupled Voronoi hinges and full flag volume](research/d6-coupled-hinge-exterior-20261214/) give **<0.400340361025**. This supersedes the earlier full-flag endpoint by forcing a positive volume share of longer flags rather than refining the same integral.

**14 December, unrestricted 7D:** [Sliced Voronoi flag exterior](research/d7-sliced-flag-exterior-20261214/) proves **<0.318601781967**, improving the [reported Hashimoto bound 0.3186119621983869](https://leapsinbounds.org/constants/sphere-packing-7/) (Zenodo v1.0.1, [DOI](https://doi.org/10.5281/zenodo.25161938)). The new rational certificate uses the orthogonal last flag increment and the pinned Li crop input.

### 12 December · unrestricted upper bounds

**12 December 2026.** [Compact cyclic profiles](research/compact_profiles_20261212/) improve all **37** unrestricted density bounds in [C. Kremer’s 2026 table](https://github.com/calistra-labs/calistra-math-proofs/blob/ce0972911c3149c4efeb72734eaef8a7f498ef2e/sphere-packing-upper-bounds/replay_endpoints.tsv). The largest relative decrease is **1.603048% in 29D**, giving $\Delta_{29}<0.000325497810416987$. Sixteen decreases exceed 1%. Two further improvements in **9D** and **16D** use the previous repository values for comparison. The 9D proof uses a published average neighbor count and the 16D proof replays the spherical count locally. [Proof](research/compact_profiles_20261212/PROOF.md) · [Density and center density](research/compact_profiles_20261212/results.csv) · [Replay](research/compact_profiles_20261212/verify.py)

### 12 December · lattice and unrestricted constructions

#### A3 and E7 lifts

The [29D A3 lift](research/bacher26_layers_20261212/) raises the verified lattice center density from `1/sqrt(2)` to `sqrt(2/3)`. The 29D unrestricted packing remains denser.

The [38D triangular lift](research/e7_triangular38_20261212/) raises **both lower bounds by 8.87%**, from center density `8*sqrt(2)` to `64/(3*sqrt(3))`. The lattice has 476,900 shortest vectors.

#### Barnes–Wall and MW64

[Barnes–Wall sections](research/bw64_layers_20261212/SECTIONS.md) improve both bounds in **53–55D**. The center densities are **32,768**, **65,536** and **131,072**. This beats Leterrier’s verified 54D result by **8.67%** and the disputed 55D figure by **12.23%**.

[MW64 parity sections](research/mw64_parity_20261212/) improve both bounds in **56–59D**, by up to **75% in 58D**.

[Barnes–Wall layers](research/bw64_layers_20261212/) raise the **66D unrestricted** bound by **15.47%** over the [square grid](research/mw64_parity_20261212/), and the **67D unrestricted** bound by **6.3954%** over the previous 12-translate packing.

#### MW80 and MW92

[Displaced MW80 layers](research/mw80_tilt_20261212/) improve both bounds in **81D and 82D**. [New MW92 sections and projections](research/mw92_dual_20261212/) improve lattices in **86–89D** and unrestricted packings in **86D, 87D and 89D**.

### 4–5 December · MW64 sections and layers

**5 December, 66D unrestricted:** [MW64 rhombus clusters](research/mw64_rhombus66_20261205/README.md) raise the preceding periodic bound by **0.909166%** at the same exact squared minimum 16. The construction uses sixteen translates per period and leaves the lattice-only bound unchanged.

**5 December, 65D and 66D lattices:** an [exact height-14 pairing certificate](research/mw64_height14_tilt_20261205/README.md) permits a larger MW64 layer tilt. It raises the preceding lattice density bounds by **4.70% in 65D** and **9.62% in 66D**, with exact squared minimum 16 in both dimensions. The unrestricted bounds were unchanged by those lattice constructions.

**4 December, upward extensions:** [Jet-parity layers in 65D and 66D](research/mw64_jet_parity_20261204/LAYERS_65_66.md) give unrestricted improvements of **132.40% in 65D** and **14.75% in 66D**. A separate lattice improves the 65D lattice bound by **64.33%**; the 66D lattice matches the previously checked section and does not change that row. The three improving constructions have exact squared minimum 16.

**4 December, coupled dual bank:** [A smaller normal Gram](research/mw64_jet_parity_20261204/DUAL_NORM2_COUPLED.md) improves both 58D lower bounds by a further **14.29%** and both 59D lower bounds by a further **6.90%**. The same literal shortest vector certifies squared minimum 16 in both the orthogonal and coupled section families.

**4 December, norm-2 dual bank:** [Six new lattice sections of MW64](research/mw64_jet_parity_20261204/DUAL_NORM2.md) improve both the lattice and unrestricted lower bounds throughout **58–63D**, superseding the earlier antipode estimates where they overlap. Against the previous unrestricted rows the largest gains are **+127.95% in 60D, +91.20% in 59D, and +75.48% in 61D**. The squared minimum is at least 16 for every section; the exact arithmetic verifies the normal Gram and projection surjectivity.

**4 December, follow-up:** [Nonlattice periodic packings from the MW64 section lattice](research/mw64_jet_parity_20261204/ANTIPODE.md) further improve the unrestricted bounds in **60D, 61D, 62D, and 63D** by **18.92%, 16.99%, 42.13%, and 13.38%**, respectively, against the preceding checked rows. Bare sections improve the lattice-only bounds in **60D and 61D** by **10.20% and 4.98%**. The previously certified 64D lattice record is unchanged.

**4 December:** the [MW64 local-jet and parity construction](research/mw64_jet_parity_20261204/) raises both the lattice and unrestricted lower bounds in **62–64D**. In 64D, exact center density `2^26` improves the previous Ne64 benchmark by **55.90%**. The derived 62D and 63D lattice sections improve the prior unrestricted lower bounds by **6.67%** and **13.00%**, respectively. A third section improves the **61D lattice-only** lower bound by **13.20%** relative to the prior reported floor; the 61D unrestricted row is unchanged. All arithmetic has standalone exact replays.

### 2 December · ridge weights

**2 December, unrestricted 4–7D:** [Ridge-weighted Voronoi flags](research/d4-ridge-weighted-flags-20261202/) give **<0.627824700** in 4D for arbitrary packings, improving [Li’s later unrestricted <0.627861660809877](https://github.com/Felpix-Studios/sphere-packing/blob/c575eb63575aa1634cbf98afc3a47627136a9fce/preprints/D4/README.md) by a new whole-cell exterior volume argument. In [5D](research/d5-sharp-square-hinge-20261202/), the strict bound is **<0.5044372990011**; the same package proves a high-dimensional obstruction to this threshold-only transfer. In [6D and 7D](research/voronoi_flags_6_7_20261202/), the corresponding strict bounds are **<0.400340460063** and **<0.318634446**. These proofs import Li’s pinned pointwise cropped-cell estimates and provide independent exact arithmetic for the refinements.

## November 2026

### 30 November · Voronoi bounds and lattice certificates

**30 November, historical unrestricted 4–7D:** [Recovering exterior Voronoi volume](research/voronoi_exterior_4_7_20261130/) strengthened Kevin Li’s earlier bounds to **[<0.628063471](research/d4-full-width-exterior-20261130/)** (including the 4D sign-graph credit and exterior wedge refinement), **<0.504437299023126**, **<0.400340550228628**, and **<0.318741391165762**, respectively. The [same stronger hinge lemma in 5–7D](research/delaunay-hinge-5-7-20261130/) sharpens the three higher-dimensional rows. These are strict but small improvements, derived using Li’s pinned truncated-cell certificates as inputs rather than rerunning their drivers. The older methods remain separately reproducible in the original registry.

The 30 November register gives certified upper bounds in **9–48D** and compares them with Zubrilina’s **13–48D** repository and our prior registry. The high-dimensional bounds in this release jointly optimize the Fourier test and the interactions of short vectors in each lattice plane. The [48D signed weighted-plane follow-up](verifications/lattice/signed_plane_schur_48_20261130/) improves the preceding 48D lattice certificate by 0.009214%. In 13D a determinant-denominator bound gives a strict improvement of about 8.03 × 10⁻⁶³⁶% over the exact Mordell value. In 25D, 31D and 32D the Fourier test also bounds how many short vectors can occupy selected squared-length intervals. [Short-vector count certificates](verifications/lattice/poisson_anchor_windows_20261122/) · [Joint certificate and replay](verifications/lattice/joint_fourier_plane_20261122/) · [13D proof](verifications/lattice/perfect_determinant_13/) · [Full comparison](LATTICE_RESULTS.md#lattice-upper-bounds-in-dimensions-948-before-the-joint-class-update) · [Machine-readable bounds](LATTICE_UPPER_BOUNDS_9_48.json)

The exact comparison gives **35 smaller upper bounds** and **one tie**, the exact 24D optimum, across the 36 benchmark dimensions. The largest reduction is **0.383695% in 38D**. [Pinned benchmark](https://github.com/AstroNinja389/sphere-packings/blob/7b63ee2094b7489aea3da83349c547c8da4cb388/proofs/COMPARISON.md) · [Historical project registry](LATTICE_RESULTS.md#historical-project-registry)

### 28–29 November · projections and lattice layers

**29 November, 87D:** a [six-translate MW92 projection](research/mw92_87d_six_bank_20261129/README.md) gives occupied density at least **2.807304451015927e-19**, **7.022338%** above the previous verified unrestricted bound. The packing is periodic and nonlattice; the lattice-only table is unchanged.

**29 November (Moscow):** three [depth-8 MW56 lattice extensions](research/mw56_depth8_split_20261128/README.md) improve the previous unrestricted lower bounds by **22.47% (57D)**, **50% (58D)**, and **40.81% (59D)**. The new packings are lattices and also improve the lattice-only bounds.

28 November: [four explicit 93–96D lattices](research/mw92_cyclic_93_96_20261128/README.md) from one MW92 order-47 phase improve the preceding unrestricted **and** lattice-only guarantees. The gains over the preceding unrestricted values are **+11.79%, +25.37%, +48.96%, and +80.47%** in 93D through 96D, respectively. The new 96D lattice also exceeds the preceding 96D lattice-only guarantee by **93.4546%**. [Exact certificate and Gram data](research/mw92_cyclic_93_96_20261128/).

28 November: the [15-translate Γ72 simplex–triangle construction in 66D](constructions/dim66_k4_a2/) gives occupied density at least `2.59301812299247e-13`, **6.659994%** above the original verified 9-translate packing and **4.876426%** above the [intermediate 16-translate construction](constructions/dim66/). This is periodic and nonlattice; the lattice-only lower bound is unchanged.

28 November: the [12-translate Γ72 product-normal construction in 67D](constructions/dim67/) gives occupied density at least `2.25740310941595e-13`, **1.886142%** above the previous verified 6-translate packing. This is periodic and nonlattice; the lattice-only lower bound is unchanged.

### 27–28 November · Witt slabs in 11D

**28 November check, 11D:** [Henry Cohn’s alternating Witt slab packing](https://cohn.mit.edu/sphere-packing/#9) supersedes our phase-slip result with center density `577/16384` (occupied density `0.0663530235844709…`). The [MIT coordinate archive, entry `dimension_11.2`](https://dspace.mit.edu/server/api/core/bitstreams/f62f3534-129f-4388-acf9-db34bf63bfbf/content) gives 577 centers. Cohn credits our construction as the starting point; the higher density is his. The lattice-only bound is unchanged.

**27 November, 11D (historical project result, now superseded):** the [Witt-derived phase-slip packing](research/witt11_phase_slip_20261127/PHASE_SLIP_11D.md) gave the then-current unrestricted occupied-density lower bound **0.066238027009816747**, above the [Leech–Sloane P11a packing (1971)](https://neilsloane.com/doc/Me14.pdf), whose density is approximately **0.066238027009801180**. The relative gain is strictly greater than **2.350 × 10⁻¹³**, certified by exact arithmetic. The packing is periodic and nonlattice; the lattice-only bound is unchanged.

### 25–26 November · MW92 and low-dimensional constructions

**26 November:** [paired-cover shears in 94D and 95D](research/mw92_paired_cover_9495_20261126/) give improved lattice and unrestricted occupied-density floors of **8.078244769088839e-21** and **2.128470378304569e-21**, respectively. The gains over the previous certified bounds are **0.52535%** and **0.59128%**.

**26 November:** an [Eisenstein shear repair in 95D](research/mw92_eisenstein_repair95_20261126/) gives a lattice packing with occupied density at least **2.115959060080788e-21**, improving the previous certified lattice and unrestricted lower bounds by **0.5657%**.

**26 November:** a [14D ternary triangular stack of Hamming cosets and Witt-code sheets](constructions/dim14/) raises the unrestricted lower bound by **4.17%** over the historical Λ14 packing. Exact center density: `25/(384 sqrt(3))`. The packing is periodic and nonlattice; the lattice lower bound is unchanged.

**25 November:** a [35D lattice from nonradical E7 half-phases](research/e7_d6_nonradical_lift35_20261125/) raises the lattice and unrestricted density lower bounds to **1.54512247769657e-6** (center density `8/sqrt(3)`), **15.47%** above the preceding repository lattice and **63.30%** above the historical B35.

**25 November:** an [index-two D6/E7 lattice](research/e7_d6_lattice34_20261125/) raises **34D** center density to `4`: +32.29% over the A6 periodic packing below, +73.21% over the preceding lattice and +80.02% over historical Elkies Q34. Its **33D primitive lattice section** matches the unrestricted A5/E7 value and raises the historical lattice lower bound by +3.93%.

**25 November:** [Two A6 banks over four E7 factors](research/e7_a6_twobank34_20261125/) raise the **34D unrestricted lower bound by 30.93%** over the preceding verified repository construction (36.08% over historical Elkies Q34). The center density is `8/sqrt(7)`. This is nonlattice; the lattice-only bound is unchanged.

**25 November:** [Two A5 banks over four E7 factors](research/e7_a5_twobank33_20261125/) raise the **33D unrestricted lower bound by 3.93%** over Elkies's Q33. The period has a two-point motif and the packing is not a lattice; the lattice-only bound is unchanged.

**25 November:** [A parity-corrected lift of a shortened Cheng–Sloane code](research/cheng_sloane_lattice31_20261125/) attains 31D lattice center density `sqrt(2)`, **16.92%** above the catalogued Q31 lattice. It matches the existing unrestricted lower bound.

### 23–24 November · periodic packings, E7 and MW92

**24 November:** a [twelve-color periodic MW92 packing](research/mw92_96_periodic12_20261124/) improves the **96D** occupied density lower bound to **≥6.367774598225213e-22**, up **1.8708%** from the preceding repository bound. The lattice-only lower bound is unchanged.

**23 November:** [Two-parity D3 stacking](research/e7_periodic38_20261123/) reuses the E7 glue to raise the **38D unrestricted lower bound by 19.33%**. It is a nonlattice periodic packing. A separate [coupled E7 lattice lift](research/e7_lattice38_20261123/) now attains the same density and improves the preceding **lattice-only** bound by **19.33%**. Its [primitive 37D section](research/e7_37_section_20261123/) improves the preceding lattice and unrestricted 37D bound by a further **15.47%**.

**23 November:** [One five-block E7 construction](research/e7_hermitian35_20261123/) raises the lattice and unrestricted density lower bounds in **34–37D** by **3.93%, 41.42%, 51.47%, and 41.42%**, respectively. The 36D comparison is the preceding repository result listed by Cohn. The proof also gives an exact optimum within the fixed 35D additive binary-phase family.

**23 November:** [Degree-13 covering certificates](research/mw92_cfr_taylor13_20261123/) sharpen the 93–96D unrestricted density bounds, including the lattice bounds in 93–95D. Gains over the preceding certificates are all below 0.005%; the 96D lattice bound is unchanged.

**23 November:** [A six-translate Ne64 packing](research/ne64_dual_matching59_20261123/) improves the unrestricted 59D density lower bound by **0.3246%**. It is not a lattice.

**23 November:** [A four-layer shear](research/vardy30_shear31_20261123/) raises the unrestricted 31D packing lower bound by **16.92%**. The lattice-only bound is unchanged.

### 22 November · lattice extensions and sections

**22 November:** a [quaternary-code lattice and its section](research/quaternary_29_30_20261122/) matched the then-listed unrestricted lower bounds in **29D** and **30D**, improving the immediately preceding lattice bounds by **1.55%** and **28.09%**, respectively.

**22 November:** shifted Bacher lattices improve the catalogued **29D and 30D lattice-only density lower bounds by 20.60% and 18.58%**, respectively. The unrestricted B29* and T30 bounds are unchanged. [Exact construction and replay](research/bacher_slip_29_30_20261122/).

**22 November:** the summary table now reflects the already verified **82D density lower bound of 9.17033181889404e-18**, 7.0436% above the stale mixed-depth entry. The [principal-section proof](research/l80_a2_section_20261122/) is a simpler alternative to the [earlier all-deep binary-plane proof](research/packing83_85_deep_verified_20261117/README.md), not a new density record.

**22 November:** explicit lattices based on Nebe’s Γ72 improve the previous lower bounds in **73–77D** by **9.5445%, 20%, 31.4534%, 44% and 33.3180%**, respectively. The same construction gives a new 78D lattice lower bound of **1.39319236921112e-16**. [Construction and exact replay](research/gamma72_leech_layers_20261122/).

**22 November:** explicit minimum-6 lattices improve the preceding **51–53D** lower bounds by **17.2603%**, **37.5%** and **11.0281%**, respectively. A nine-translate periodic packing improves **96D** by **2.2869%**. New lattice existence bounds cover **93–96D**. [51–53D proof](research/p48n_hurwitz_20261122/) · [93–96D proofs](research/mw92_extensions_20261122/) · [Complete 1–96D lower-bound table](LOWER_BOUNDS_1_96.md).

**22 November:** [Half-root Γ72–D4 lattices](research/gamma72_root_tilt_20261122/) improve the preceding 77D and 78D bounds by **8.01%** and **21.72%**, respectively (net **15.47%** and **33.33%** over the bounds before the tilt search). The historical 79D lattice has since been superseded by the [bare MW80 section](research/lattice_lower_49_96_20261122/SOURCE_NOTES.md#79d-bare-mw80-section). The denser 79D periodic packing remains the unrestricted bound.

**22 November:** six explicit lattices improve the preceding 73–78D lattice bounds by **11.80% to 56.25%**. The 78D lattice also improves the preceding unrestricted bound by **34.59%**. [Exact construction and comparisons](research/gamma72_depth6_20261122/).

### 17–18 November · first packing certificates and upper bounds

**18 November:** seven independently verified unrestricted upper-bound improvements in **17–23D**, reducing the previous repository upper bounds by **0.319–1.498%**. [Exact before/after values and verification scope](CHANGES_20261118.md).

**17 November binary-CM update:** certified 57D **≥1.61599884109140e-11** and 58D **≥5.58243739609337e-12**. [Exact parent, complete independent coset exclusion and extension proof](research/packing_binary57_58_20261117/). Comparisons retain the pre-existing published-source consequences, not our own preceding constructions.

**17 November update: six independently audited periodic packing improvements in 85D–90D.** The [project table](README.md#general-lower-bounds) compares with attributable external constructions and certified consequences of published theorems, not our own preceding results. [Exact construction and replay](research/packing_release8590_20261117/) · [External attribution, exact gain checks and separate internal progress](research/external_comparison85_90_20261117/). Previous constructions remain available.

### Weekly release summaries

<details>
<summary><strong>Week of 16 November 2026</strong> · stronger upper bounds and new packing constructions</summary>

**17 November:** unrestricted 49–54D certificates were followed by stronger compact-kernel refinements, while three-feature kernels and dimensional transfers tightened lattice-only bounds. Packing work added advances in 57–58D, 81–90D and 94–95D; explicit constructions and existence results remain distinguished in their tables. [Chronological release notes and exact comparisons](CHANGES_20261117.md).

Values verified that week follow below.

| Scope | Current release | Proof and comparison |
| --- | --- | --- |
| Unrestricted upper, 58D | **<1.073633e-8** | [Complete audit](verifications/general58_pc29_geomfix_20261117/); [numerical comparison](NUMERICAL_BENCHMARKS49_96.md#57d-and-58d-certified-bounds-with-numerical-literature-comparisons), no SOTA claim |
| Unrestricted upper, 57D | **<1.5718326e-8** | [Complete audit](verifications/general57_pc29_geomfix_20261117/); [numerical comparison](NUMERICAL_BENCHMARKS49_96.md#57d-and-58d-certified-bounds-with-numerical-literature-comparisons), no SOTA claim |
| Unrestricted upper, 54D | **<4.8695034e-8** | [Complete audit](verifications/general54_pc29_geomfix_20261117/); [numerical benchmark comparison](NUMERICAL_BENCHMARKS49_96.md) |
| Unrestricted upper, 53D | **<6.8841195e-8** | [Complete audit](verifications/general53_pc29_geomfix_20261117/); 7.0662% below the previous repository certificate |
| Unrestricted upper, 51D | **<1.37012082e-7** | [Joint scalar/kernel and complete audit](verifications/general51_jointp6_20261117/); 0.5584% below the preceding certificate |
| Unrestricted upper, 52D | **<9.6610185e-8** | [Three-feature kernel and complete audit](verifications/general52_rank3mid_20261117/); 0.8519% below the preceding certificate |
| Unrestricted upper, 50D | **<1.99548924e-7** | [Complete audit](verifications/general50_pc29_20261117/) |
| Lattice-only upper, 36D | **<2.727705e-5** | [Dimension restriction and free-origin optimization](verifications/lattice/compact_restriction36_20261117/); 0.457675% below the preceding certificate |
| Lattice-only upper, 40–42D | 40D: **<5.9777359372e-6**<br>41D: **<4.3927514316e-6**<br>42D: **<3.473037643e-6** | [Dimension-specific compact kernels](verifications/lattice/compact_power6_40_42_20261117/); complete independent audits |
| Lattice-only upper, 37–39D | 37D: **<1.8268708324e-5**<br>38D: **<1.23521549304e-5**<br>39D: **<8.4799401622e-6** | [Dimension-specific compact kernels](verifications/lattice/compact_power6_37_39_20261117/); complete independent audits |
| Lattice-only upper, 43–44D | 43D: **<2.5363822051e-6**<br>44D: **<1.7676809433e-6** | [Dimension-specific three-feature kernels](verifications/lattice/compact_power6_adapted_20261117/); complete independent audits |
| Lattice-only upper, 45–48D | 45D: **<1.1728551765e-6**<br>46D: **<7.721596228e-7**<br>47D: **<5.130033534e-7**<br>48D: **<3.4559190288e-7** | [Three-feature kernels and exact dimensional transfers](verifications/lattice/compact_power6_45_48_20261117/) |
| Packing lower, 94D/95D | **≥7.84434540405174e-21; ≥2.06770138493108e-21** | [Anisotropic torus-offset flags](research/mw92_flags9495_verified_20261117/); periodic existence, not explicit offsets or lattice claims |

[49–96D numerical benchmark comparisons](NUMERICAL_BENCHMARKS49_96.md) are explicitly **not certified prior upper bounds**. [Release history](RELEASE_NOTES_20261117.md) preserves earlier announcements, superseded values and proof links; [17 November changes](CHANGES_20261117.md) records exact updates.

</details>

<details>
<summary><strong>Week of 9 November 2026</strong> · initial constructions and successive upper-bound refinements</summary>

- **12 November:** added the explicit 36D packing improvement over KP36 and upper-bound certificates in 9D, 10D and 16D. [Original releases and proofs](RELEASE_NOTES_20261117.md).
- **14 November:** strengthened upper bounds in 16 dimensions, using signed logarithmic profiles and radial enrichment. [Exact before/after values](CHANGES_20261114.md).
- **15 November:** extended the attributed 4D certificate, added further upper-bound refinements, and verified an explicit 59D packing with a stronger literature-derived comparison. [Chronology, attribution and replay](CHANGES_20261115.md).

Proof dependencies remain in each package. In particular, the 9D certificate retains external average-neighbor bound 373; the 36D minimum proof uses outward-rounded binary64 enumeration under documented compiler/arithmetic assumptions, with an independent rerun of the same audited implementation. The 4D result extends the attributed pinned Felpix-Studios certificate. Packing constructions are lower bounds, not optimality claims.

</details>

[Full release history and archived research notes](RELEASE_NOTES_20261117.md). Historical values may be superseded; the current result tables and linked certificates govern.

## Limits of construction methods

These obstructions concern specific families. They leave open improvements by other constructions.

### Leech periods and shears

**23 November:** [Exact odd-Leech product-period optimum](research/odd_leech_product48_20261123/) matches P48 for arbitrary half-period motifs with two orthogonal, independently scaled odd-Leech factors.

**23 November:** [One-Leech-period projection bounds](research/leech_single_period_20261123/) give exact scoped optima in 48D and in 25–36D for lattices (symbolic in 34–36D), including arbitrary periodic motifs in 25–27D and 32D. The result allows arbitrary transverse periods and applies in the stated high-minimum regimes.

**23 November:** [Exact 48D scalar-shear bound](research/leech_scalar_shear48_20261123/) extends the Leech product-period optimum to arbitrary real scalar coupling between the two factors. It covers every half-period motif and arbitrary real shifts at normalized squared minimum at least 6. It does not settle general 48D packing.

**23 November:** [Leech product-period optima](research/leech_product_periods_48_72_20261123/) match the 48D and 72D bounds in scoped families of periodic packings. The 48D result includes arbitrary real shifts when the squared minimum is at least 6 in the stated normalization. These are not global upper bounds.

### Phase depth and rigidity

**23 November:** [An exact 96D four-Leech family ceiling](research/gamma96_fourleech_motif96_20261123/) rules out beating the then-current periodic bound when the three-block Γ72 carrier and integral horizontal phases are retained and the fourth Leech block has arbitrary scalar scale. The proof covers arbitrary nonlinear motifs and multiple fibres at a vertical residue. It does not exclude larger phase alphabets or arbitrary four-block geometry.

**23 November:** [A quantitative 39D obstruction](research/e7_half_radical39_20261123/) rules out improving the then-current bound by assigning the five-E7 half-radical phases to every site of any 4D vertical lattice at the inherited minimum. It allows nonlinear phase assignment and small perturbations of phases and vertical sites. In 48D, [ternary phases cannot attain one-period equality](research/leech_order3_equality48_20261123/) and [mixed half-period motifs with a second factor of minimum at most 3](research/leech_mixed_half_period48_20261123/) stay below 72% of P48. These are family restrictions, not global upper bounds.

**23 November:** [Quantitative metric rigidity](research/p48_gamma72_metric_and_equality_20261123/) proves that no arbitrary metric of condition number at most 2 improves a fixed extremal 48D even unimodular lattice. The corresponding 72D threshold is 19/10. The same package classifies equality in the 48D additive Leech half-period family by a binary quadratic-form isometry. These are scoped statements, not global density bounds.

**23 November:** [Ternary phase-depth bounds](research/order_three_tori_48_72_20261123/) cap the squared depth of every order-three torus phase by 4 in any extremal 48D even unimodular lattice and 6 in any extremal 72D one. The proof also gives sharper residue-dependent bounds.

### Interpreting derived comparisons

The [literature review dated 16 November 2026](research/covering_and_deep_cosets_20261115/PRIORITY.md) records the external guarantees and derived comparisons. Attribution and exact comparison arithmetic for 85D–90D were rechecked on 17 November. **Derived** does not mean that the source printed that dimension-specific record. For 89D–90D, the comparison is a newly evaluated consequence of pre-existing spherical linear-programming and section theorems, not a numerical record printed by those authors. It improves on the earlier Rogers-derived comparison. These are the strongest external-derived comparisons certified in this follow-up, not an exhaustive worldwide-priority claim. Numerical bootstrap spectra suggest stronger expected Cohn–Elkies (CE) comparisons for the 89D–90D section route, but the same-radius lift to a CE function is conjectural in general and the required function inequalities are not certified here; see the linked comparison note.

## Earlier certificates

The [research index](research/README.md) separates registered certificates,
historical results and unsuccessful searches. The [16 November branch
reconciliation](research/branch_integration_20261116/README.md) records where
the three research branches were incorporated and which results were superseded.

- [Dimension-generic annular three-point search](research/annular_three_point/): global-positivity SDP discovery, exact export and full-domain checks. The degree-31 18D witness is now registered after independent audit. Degree-23 17D/18D and degree-31 17D certificates are weaker than published bounds; 22D/23D candidates are rejected. All earlier experiments remain preserved.
- [Origin-coordinate slack research](research/origin_slack/): exact Schur-complement postprocessing and independent 5D audit. This preserves the initial research snapshot; the subsequent fully replayed refinements are registered in [verifications/origin_slack](verifications/origin_slack/).

Research dependencies are separate from the verification-only root requirements. See each package for reproducibility commands, tested versions, scope and checksums.

### Lenses and neighbor counts in 5–7D

The [guarded 5D refinement](verifications/dim5/refinement_guarded/) gives <0.510129239; its unguarded checkpoint is invalid. The [22D tetrahedral aggregate research](research/tetrahedral_aggregate/) proves stronger auxiliary edge/triangle inequalities but makes no density-record claim.

The [5D long-edge lens extension](verifications/dim5/refinement_lens/) gives <0.509996147, closing 4.83% of the pinned additive gap. It uses newly audited long-edge PSD accounting, not the old pointwise far-sign condition. Earlier proof packages remain preserved.

The [stronger 5D spherical-lens follow-on](verifications/dim5/refinement_spherical_lens/) gives <0.509953498, closing 4.92% of the pinned additive gap. Its exact transverse spherical-cap proofs and new tail budgets are replayed; the centroid-only version remains available. Portable search/export companions are included for [centroid](research/dim5_lens_discovery/) and [spherical](research/dim5_spherical_lens_discovery/) lenses.

The [6D count-enhanced certificate](verifications/dim6/) gives <0.410189987, using externally published near-neighbor bounds. The [45D](verifications/dim45/) and [46D](verifications/dim46/) exact radial/angular certificates give <1.311423575e-6 and <9.14882847e-7. All new proof chains and preserved historical packages are included in the aggregate replay.

The [portable 6D discovery/export package](research/dim6_discovery/) reproduces the successful bounded warm-start search and exports its frozen candidate for full exact verification.

The [improved 6D certificate](verifications/dim6/refinement_mixture99/) strengthens the earlier result to <0.409135399, closing 3.09% of the pinned additive gap. Its physical and Fourier signs hold without Gaussian repair; the same published neighbor-count dependencies remain. The earlier 6D proof is preserved.

The [6D refinement discovery package](research/dim6_refinement_discovery/) reconstructs the frozen 99/100 source exactly from preserved checkpoints and exports it for full verification.

The [7D count-enhanced certificate](verifications/dim7/) gives <0.320584772, closing 2.05% of the pinned additive gap to E7. Its external near-neighbor count inputs are cited explicitly.

Portable exact-source reconstruction and export companions are available for [guarded 5D](research/dim5_guarded_discovery/), [7D](research/dim7_discovery/) and the [small 6D follow-on](research/dim6_patch5_discovery/). Numerical checkpoints remain distinct from certified witnesses.

### Cyclic witnesses in 17–21D

The newly audited [18D certificate](verifications/dim18/) proves density <0.013408931, improving the pinned published upper by 0.566611%. It uses the continuum theorem without external neighbor-count bounds. Comparison freshness and worldwide-priority caveats remain in force.

The [17D solid-harmonic cyclic certificate](verifications/dim17/) proves density <0.018335552. Its proof uses an explicit cyclic generalization and periodic PSD summation, not the individual-sign hypothesis of the printed Theorem 1.1. The [search code and rejected experiments](research/solid_cyclic/) are retained separately.

The [18D cyclic refinement](verifications/dim18/refinement_cyclic/) strengthens the earlier bound to <0.013284728. Both cyclic packages retain explicit summation proofs and independent exact-domain audits; earlier witnesses remain available.

The [19D cyclic refinement](verifications/dim19/refinement_cyclic/) proves density <0.009557491 and the [20D cyclic refinement](verifications/dim20/refinement_cyclic/) proves <0.006977702. Both use the explicitly proved cyclic generalization and independently reconstructed exact-domain checks. All older witnesses and Schur certificates remain replayable.

The intermediate 17D bound <0.018204096 uses a [mixed-Gaussian repaired cyclic witness and separate saturation](verifications/dim17/refinement_repaired/). The [common cyclic origin saturation](verifications/cyclic_origin_slack/) sharpens 18D, 19D and 20D to <0.013224473, <0.009521000 and <0.006936042. All prior witnesses remain preserved and replayed. See [methods and experiments](METHODS_AND_EXPERIMENTS.md) for the systematic distinction between valid proof transformations and unverified search directions.

The [21D Gaussian cyclic refinement](verifications/dim21/refinement_gaussian/) proves density<0.004985977000, retaining all earlier21D proofs. Its [release evidence](research/gaussian21_release/) distinguishes fresh proof checks from unchanged historical audits.

The [21D discovery companion](research/dim21_gaussian_discovery/) includes the original seven-solve search history, exact inputs and deterministic export replay; numerical checkpoints are not proof certificates.

### Higher-dimensional refinements

The [22D](verifications/dim22/), [23D](verifications/dim23/), [26D](verifications/dim26/) and [27D](verifications/dim27/) Gaussian cyclic certificates have fresh primary and independent proof replays. [Release checks](research/gaussian_22_27_release/) distinguish those from reused historical audits. Portable discovery and exact export are included for [22/23](research/gaussian22_23_discovery/), [26](research/dim26_gaussian_discovery/) and [27](research/dim27_gaussian_discovery/).

The remaining [29D](verifications/dim29/), [30D](verifications/dim30/), [31D](verifications/dim31/), [33D](verifications/dim33/), [35D](verifications/dim35/) and [37D](verifications/dim37/) entries complete the Gaussian cyclic certificates in dimensions 25–40. Their [release checks](research/gaussian_remaining_release/) distinguish fresh primary/export replays, complete independent audits and reused unchanged historical proofs.

The [44D Gaussian cyclic certificate](verifications/dim44/) gives <1.842868599e-6, about 3.10% below the pinned upper. The [small 6D follow-on](verifications/dim6/refinement_patch5/) gives <0.409128533, with no Gaussian repair and unchanged external count dependencies.

The [47D restriction and origin-Gram certificate](verifications/dim47/) gives <6.16879891e-7 by transferring the fully replayed 48D witness. The pinned upper decreases 4.96%, and the additive gap to the cited 2025 antipode construction decreases 5.14%. The proof and independent verifier explicitly preserve the cyclic theorem and Fourier restriction hypotheses.

The [46D](verifications/dim46/refinement_angular/) and [47D](verifications/dim47/refinement_angular/) angular refinements lower the origin cost with rebuilt target-dimensional angular kernels and unchanged radial witnesses. Earlier proofs are preserved; [release checks](research/angular_border_release/) document fresh new and historical46/47 replays and reuse of other unchanged audits.

The subsequent [46D](verifications/dim46/refinement_joint/) and [47D](verifications/dim47/refinement_joint/) joint refits reoptimize the radial Fourier pair for the rebuilt angular kernel, improving both bounds further. [Release evidence](research/angular_radial_refit_release/) includes fresh primary/independent replays, exact export checks and explicit historical-check scope.

### Replay notes

For the November E7 construction, run `python research/e7_hermitian35_20261123/verify.py` and `python research/e7_hermitian35_20261123/basis.py`. The separate historical 36D lower-bound replay is `python constructions/dim36/verify_all.py`; it requires SymPy and a C++17 compiler and performs the complete minimum enumeration. It is not silently included in the historical upper-bound suite.

The [51–53D lattice certificate](research/p48n_hurwitz_20261122/#replay) includes a full replay of its coset exclusions. The [93–96D proofs](research/mw92_extensions_20261122/#replay) and the [1–96D table](LOWER_BOUNDS_1_96.md) can be checked with the Python standard library.

The referenced continuum theorem and standard positive-definite Gegenbauer addition theorem are mathematical inputs, not independently formalized theorems in this repository.

[Origin-coordinate](verifications/origin_slack/) and [cyclic-origin refinements](verifications/cyclic_origin_slack/) remain available as earlier proof stages. Use the registries and current release links for the latest certificates.
