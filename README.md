# Sphere-packing density bounds and constructions

[Henry Cohn’s sphere-packing tables](https://cohn.mit.edu/sphere-packing/) were **checked live on 30 November 2026**. They cite this repository for:
- **Unrestricted upper bounds:** dimensions **9–23 and 25–48**. Cohn's displayed **4–7D** entries cite [Kevin Li](https://cohn.mit.edu/sphere-packing/#31); the derived refinements below are separately documented.
- **Lattice-only upper bounds:** dimensions **14–23, 25–43 and 45–48**; the current 44D lattice upper bound instead cites [Zubrilina](https://cohn.mit.edu/sphere-packing/#38).
- **Unrestricted lower bounds:** dimensions **14, 29, 31 and 33–38**; **lattice lower bounds:** dimensions **29–31 and 33–38**. The **11D unrestricted record** is [Cohn’s modification](https://cohn.mit.edu/sphere-packing/#9) of our earlier construction, not our density result.

[Earlier source and attribution snapshot](research/cohn_listing_20261128/). Both live tables cover dimensions 1–48; this does not establish the status of 49D+ results or independently verify all cited constructions.

Reproducible certificates for unrestricted sphere packings, lattice-only upper bounds and packing constructions are separated below. Comparisons remain source-attributed; derived guarantees, numerical benchmarks and certified bounds are not interchangeable, and no exhaustive worldwide-priority claim is made.

[General lower bounds](#general-lower-bounds) · [General upper bounds](#general-upper-bounds) · [Lattice-only lower bounds](#lattice-only-lower-bounds) · [Lattice-only upper bounds](#lattice-only-upper-bounds)

<a id="packing-constructions-lower-bounds"></a>

## General lower bounds

[All occupied-density lower bounds in dimensions 1–96](LOWER_BOUNDS_1_96.md).

**12 December, lower bounds.** The [29D A3 lift](research/bacher26_layers_20261212/) raises the verified lattice center density from `1/sqrt(2)` to `sqrt(2/3)`. The 29D unrestricted packing remains denser.

The [38D triangular lift](research/e7_triangular38_20261212/) raises **both lower bounds by 8.87%**, from center density `8*sqrt(2)` to `64/(3*sqrt(3))`. The lattice has 476,900 shortest vectors.

[Barnes–Wall sections](research/bw64_layers_20261212/SECTIONS.md) improve both bounds in **53–55D**. The center densities are **32,768**, **65,536** and **131,072**. This beats Leterrier’s verified 54D result by **8.67%** and the disputed 55D figure by **12.23%**.

[MW64 parity sections](research/mw64_parity_20261212/) improve both bounds in **56–59D**, by up to **75% in 58D**.

[Barnes–Wall layers](research/bw64_layers_20261212/) raise the **66D unrestricted** bound by **15.47%** over the [square grid](research/mw64_parity_20261212/), and the **67D unrestricted** bound by **6.3954%** over the previous 12-translate packing.

[Displaced MW80 layers](research/mw80_tilt_20261212/) improve both bounds in **81D and 82D**. [New MW92 sections and projections](research/mw92_dual_20261212/) improve lattices in **86–89D** and unrestricted packings in **86D, 87D and 89D**.

**4 December, upward extensions:** [Jet-parity layers in 65D and 66D](research/mw64_jet_parity_20261204/LAYERS_65_66.md) give unrestricted improvements of **132.40% in 65D** and **14.75% in 66D**. A separate lattice improves the 65D lattice bound by **64.33%**; the 66D lattice matches the previously checked section and does not change that row. The three improving constructions have exact squared minimum 16.

**5 December, 65D and 66D lattices:** an [exact height-14 pairing certificate](research/mw64_height14_tilt_20261205/README.md) permits a larger MW64 layer tilt. It raises the preceding lattice density bounds by **4.70% in 65D** and **9.62% in 66D**, with exact squared minimum 16 in both dimensions. The unrestricted bounds are unchanged.

**4 December, coupled dual bank:** [A smaller normal Gram](research/mw64_jet_parity_20261204/DUAL_NORM2_COUPLED.md) improves both 58D lower bounds by a further **14.29%** and both 59D lower bounds by a further **6.90%**. The same literal shortest vector certifies squared minimum 16 in both the orthogonal and coupled section families.

**4 December, norm-2 dual bank:** [Six new lattice sections of MW64](research/mw64_jet_parity_20261204/DUAL_NORM2.md) improve both the lattice and unrestricted lower bounds throughout **58–63D**, superseding the earlier antipode estimates where they overlap. Against the previous unrestricted rows the largest gains are **+127.95% in 60D, +91.20% in 59D, and +75.48% in 61D**. The squared minimum is at least 16 for every section; the exact arithmetic verifies the normal Gram and projection surjectivity.

**4 December, follow-up:** [Nonlattice periodic packings from the MW64 section lattice](research/mw64_jet_parity_20261204/ANTIPODE.md) further improve the unrestricted bounds in **60D, 61D, 62D, and 63D** by **18.92%, 16.99%, 42.13%, and 13.38%**, respectively, against the preceding checked rows. Bare sections improve the lattice-only bounds in **60D and 61D** by **10.20% and 4.98%**. The previously certified 64D lattice record is unchanged.

**4 December:** the [MW64 local-jet and parity construction](research/mw64_jet_parity_20261204/) raises both the lattice and unrestricted lower bounds in **62–64D**. In 64D, exact center density `2^26` improves the previous Ne64 benchmark by **55.90%**. The derived 62D and 63D lattice sections improve the prior unrestricted lower bounds by **6.67%** and **13.00%**, respectively. A third section improves the **61D lattice-only** lower bound by **13.20%** relative to the prior reported floor; the 61D unrestricted row is unchanged. All arithmetic has standalone exact replays.

28 November: [four explicit 93–96D lattices](research/mw92_cyclic_93_96_20261128/README.md) from one MW92 order-47 phase improve the preceding unrestricted **and** lattice-only guarantees. The gains over the preceding unrestricted values are **+11.79%, +25.37%, +48.96%, and +80.47%** in 93D through 96D, respectively. The new 96D lattice also exceeds the preceding 96D lattice-only guarantee by **93.4546%**. [Exact certificate and Gram data](research/mw92_cyclic_93_96_20261128/).

28 November: the [15-translate Γ72 simplex–triangle construction in 66D](constructions/dim66_k4_a2/) gives occupied density at least `2.59301812299247e-13`, **6.659994%** above the original verified 9-translate packing and **4.876426%** above the [intermediate 16-translate construction](constructions/dim66/). This is periodic and nonlattice; the lattice-only lower bound is unchanged.

28 November: the [12-translate Γ72 product-normal construction in 67D](constructions/dim67/) gives occupied density at least `2.25740310941595e-13`, **1.886142%** above the previous verified 6-translate packing. This is periodic and nonlattice; the lattice-only lower bound is unchanged.

**28 November check, 11D:** [Henry Cohn’s alternating Witt slab packing](https://cohn.mit.edu/sphere-packing/#9) supersedes our phase-slip result with center density `577/16384` (occupied density `0.0663530235844709…`). The [MIT coordinate archive, entry `dimension_11.2`](https://dspace.mit.edu/server/api/core/bitstreams/f62f3534-129f-4388-acf9-db34bf63bfbf/content) gives 577 centers. Cohn credits our construction as the starting point; the higher density is his. The lattice-only bound is unchanged.

**27 November, 11D (historical project result, now superseded):** the [Witt-derived phase-slip packing](research/witt11_phase_slip_20261127/PHASE_SLIP_11D.md) gave the then-current unrestricted occupied-density lower bound **0.066238027009816747**, above the [Leech–Sloane P11a packing (1971)](https://neilsloane.com/doc/Me14.pdf), whose density is approximately **0.066238027009801180**. The relative gain is strictly greater than **2.350 × 10⁻¹³**, certified by exact arithmetic. The packing is periodic and nonlattice; the lattice-only bound is unchanged.

**26 November:** [paired-cover shears in 94D and 95D](research/mw92_paired_cover_9495_20261126/) give improved lattice and unrestricted occupied-density floors of **8.078244769088839e-21** and **2.128470378304569e-21**, respectively. The gains over the previous certified bounds are **0.52535%** and **0.59128%**.

**26 November:** an [Eisenstein shear repair in 95D](research/mw92_eisenstein_repair95_20261126/) gives a lattice packing with occupied density at least **2.115959060080788e-21**, improving the previous certified lattice and unrestricted lower bounds by **0.5657%**.

**26 November:** a [14D ternary triangular stack of Hamming cosets and Witt-code sheets](constructions/dim14/) raises the unrestricted lower bound by **4.17%** over the historical Λ14 packing. Exact center density: `25/(384 sqrt(3))`. The packing is periodic and nonlattice; the lattice lower bound is unchanged.

**25 November:** a [35D lattice from nonradical E7 half-phases](research/e7_d6_nonradical_lift35_20261125/) raises the lattice and unrestricted density lower bounds to **1.54512247769657e-6** (center density `8/sqrt(3)`), **15.47%** above the preceding repository lattice and **63.30%** above the historical B35.

**25 November:** an [index-two D6/E7 lattice](research/e7_d6_lattice34_20261125/) raises **34D** center density to `4`: +32.29% over the A6 periodic packing below, +73.21% over the preceding lattice and +80.02% over historical Elkies Q34. Its **33D primitive lattice section** matches the unrestricted A5/E7 value and raises the historical lattice lower bound by +3.93%.

**25 November:** [Two A6 banks over four E7 factors](research/e7_a6_twobank34_20261125/) raise the **34D unrestricted lower bound by 30.93%** over the preceding verified repository construction (36.08% over historical Elkies Q34). The center density is `8/sqrt(7)`. This is nonlattice; the lattice-only bound is unchanged.

**25 November:** [Two A5 banks over four E7 factors](research/e7_a5_twobank33_20261125/) raise the **33D unrestricted lower bound by 3.93%** over Elkies's Q33. The period has a two-point motif and the packing is not a lattice; the lattice-only bound is unchanged.

**23 November:** [An exact 96D four-Leech family ceiling](research/gamma96_fourleech_motif96_20261123/) rules out beating the current periodic bound when the three-block Γ72 carrier and integral horizontal phases are retained and the fourth Leech block has arbitrary scalar scale. The proof covers arbitrary nonlinear motifs and multiple fibres at a vertical residue. It does not exclude larger phase alphabets or arbitrary four-block geometry.

**23 November:** [A quantitative 39D obstruction](research/e7_half_radical39_20261123/) rules out improving the current bound by assigning the five-E7 half-radical phases to every site of any 4D vertical lattice at the inherited minimum. It allows nonlinear phase assignment and small perturbations of phases and vertical sites. In 48D, [ternary phases cannot attain one-period equality](research/leech_order3_equality48_20261123/) and [mixed half-period motifs with a second factor of minimum at most 3](research/leech_mixed_half_period48_20261123/) stay below 72% of P48. These are family restrictions, not global upper bounds.

**23 November:** [Quantitative metric rigidity](research/p48_gamma72_metric_and_equality_20261123/) proves that no arbitrary metric of condition number at most 2 improves a fixed extremal 48D even unimodular lattice. The corresponding 72D threshold is 19/10. The same package classifies equality in the 48D additive Leech half-period family by a binary quadratic-form isometry. These are scoped statements, not global density bounds.

**23 November:** [Two-parity D3 stacking](research/e7_periodic38_20261123/) reuses the E7 glue to raise the **38D unrestricted lower bound by 19.33%**. It is a nonlattice periodic packing. A separate [coupled E7 lattice lift](research/e7_lattice38_20261123/) now attains the same density and improves the preceding **lattice-only** bound by **19.33%**. Its [primitive 37D section](research/e7_37_section_20261123/) improves the preceding lattice and unrestricted 37D bound by a further **15.47%**.

**23 November:** [One five-block E7 construction](research/e7_hermitian35_20261123/) raises the lattice and unrestricted density lower bounds in **34–37D** by **3.93%, 41.42%, 51.47%, and 41.42%**, respectively. The 36D comparison is the preceding repository result listed by Cohn. The proof also gives an exact optimum within the fixed 35D additive binary-phase family.

**23 November:** [Degree-13 covering certificates](research/mw92_cfr_taylor13_20261123/) sharpen the 93–96D unrestricted density bounds, including the lattice bounds in 93–95D. Gains over the preceding certificates are all below 0.005%; the 96D lattice bound is unchanged.

**23 November:** [Exact odd-Leech product-period optimum](research/odd_leech_product48_20261123/) matches P48 for arbitrary half-period motifs with two orthogonal, independently scaled odd-Leech factors.

**23 November:** [Ternary phase-depth bounds](research/order_three_tori_48_72_20261123/) cap the squared depth of every order-three torus phase by 4 in any extremal 48D even unimodular lattice and 6 in any extremal 72D one. The proof also gives sharper residue-dependent bounds.

**23 November:** [One-Leech-period projection bounds](research/leech_single_period_20261123/) give exact scoped optima in 48D and in 25–36D for lattices (symbolic in 34–36D), including arbitrary periodic motifs in 25–27D and 32D. The result allows arbitrary transverse periods and applies in the stated high-minimum regimes.

**23 November:** [Exact 48D scalar-shear bound](research/leech_scalar_shear48_20261123/) extends the Leech product-period optimum to arbitrary real scalar coupling between the two factors. It covers every half-period motif and arbitrary real shifts at normalized squared minimum at least 6. It does not settle general 48D packing.

**23 November:** [Leech product-period optima](research/leech_product_periods_48_72_20261123/) match the 48D and 72D bounds in scoped families of periodic packings. The 48D result includes arbitrary real shifts when the squared minimum is at least 6 in the stated normalization. These are not global upper bounds.

**23 November:** [A six-translate Ne64 packing](research/ne64_dual_matching59_20261123/) improves the unrestricted 59D density lower bound by **0.3246%**. It is not a lattice.

**25 November:** [A parity-corrected lift of a shortened Cheng–Sloane code](research/cheng_sloane_lattice31_20261125/) attains 31D lattice center density `sqrt(2)`, **16.92%** above the catalogued Q31 lattice. It matches the existing unrestricted lower bound.

**23 November:** [A four-layer shear](research/vardy30_shear31_20261123/) raises the unrestricted 31D packing lower bound by **16.92%**. The lattice-only bound is unchanged.

**22 November:** [Half-root Γ72–D4 lattices](research/gamma72_root_tilt_20261122/) improve the preceding 77D and 78D bounds by **8.01%** and **21.72%**, respectively (net **15.47%** and **33.33%** over the bounds before the tilt search). The historical 79D lattice has since been superseded by the [bare MW80 section](research/lattice_lower_49_96_20261122/SOURCE_NOTES.md#79d-bare-mw80-section). The denser 79D periodic packing remains the unrestricted bound.

**22 November:** six explicit lattices improve the preceding 73–78D lattice bounds by **11.80% to 56.25%**. The 78D lattice also improves the preceding unrestricted bound by **34.59%**. [Exact construction and comparisons](research/gamma72_depth6_20261122/).

**17 November binary-CM update:** certified 57D **≥1.61599884109140e-11** and 58D **≥5.58243739609337e-12**. [Exact parent, complete independent coset exclusion and extension proof](research/packing_binary57_58_20261117/). Comparisons retain the pre-existing published-source consequences, not our own preceding constructions.

**17 November update: six independently audited periodic packing improvements in 85D–90D.** The table compares with attributable external constructions and certified consequences of published theorems, not our own preceding results. [Exact construction and replay](research/packing_release8590_20261117/) · [External attribution, exact gain checks and separate internal progress](research/external_comparison85_90_20261117/). Previous constructions remain available.

**Comparison method / source** names the published work behind each recorded
comparison. Values marked **derived** are calculated from published inputs,
rather than quoted as numerical records in those sources. All densities in
this table are occupied-volume fractions.

The [literature review dated 16 November 2026](research/covering_and_deep_cosets_20261115/PRIORITY.md) records the external guarantees and derived comparisons. Attribution and exact comparison arithmetic for 85D–90D were rechecked on 17 November. **Derived** does not mean that the source printed that dimension-specific record. For 89D–90D, the comparison is a newly evaluated consequence of pre-existing spherical linear-programming and section theorems, not a numerical record printed by those authors. It improves on the earlier Rogers-derived comparison. These are the strongest external-derived comparisons certified in this follow-up, not an exhaustive worldwide-priority claim. Numerical bootstrap spectra suggest stronger expected Cohn–Elkies (CE) comparisons for the 89D–90D section route, but the same-radius lift to a CE function is conjectural in general and the required function inequalities are not certified here; see the linked comparison note.

<a id="packing-11d"></a>

| n | Comparison density / method | Our density / method | Increase |
| ---: | --- | --- | ---: |
| 11 | ≈6.6238027009801180e-2<br>[P11a — Leech–Sloane (1971), §2.6](https://neilsloane.com/doc/Me14.pdf) | **≥6.6238027009816747e-2**<br>[Periodic nonlattice Witt-derived phase-slip packing](research/witt11_phase_slip_20261127/PHASE_SLIP_11D.md)<br>**Superseded:** [Cohn, 2026](https://cohn.mit.edu/sphere-packing/#9), **0.0663530235844709…** | **>2.350 × 10⁻¹¹%** |
| 14 | ≈2.16240960824471e-2<br>[Λ14 — Leech (1964), §2.4 & Table II](https://doi.org/10.4153/CJM-1964-065-1) · [Nebe–Sloane catalogue](https://www.math.rwth-aachen.de/~Gabriele.Nebe/LATTICES/LAMBDA14.html) | **≥2.25251000858823e-2**<br>[Periodic nonlattice Hamming–Witt triangular stack; exact center density `25/(384 sqrt(3))`](constructions/dim14/) | **4.166667%** |
| 29 | ≈3.41446469074224e-5<br>[B29* — Vardy (1999)](https://doi.org/10.1090/S0002-9947-99-02169-8) | **≥4.82878227389174e-5**<br>[Alternating Vardy-type layers, exact center density `1`](research/vardy28_stack29_20261122/) | **41.421356%** |
| 31 | ≈1.18377651859338e-5<br>[Q31 — Quebbemann (1984), section of Q32](https://doi.org/10.1112/S0025579300010731) | **≥1.38411060495194e-5**<br>[Order-four shear of Vardy-type stocks, exact center density `sqrt(2)`](research/vardy30_shear31_20261123/) | **16.923303%** |
| 33 | ≈4.14068828964967e-6<br>[Q33 — Elkies, in Conway–Sloane (1999), p. xx](https://neilsloane.com/doc/splag.html) | **≥4.30349290013661e-6**<br>[Primitive D6/E7 lattice section; center density `4/sqrt(3)`](research/e7_d6_lattice34_20261125/) | **3.931825%** |
| 34 | ≈1.76697388915406e-6<br>[Q34 — Elkies, in Conway–Sloane (1999), p. xx](https://neilsloane.com/doc/splag.html) | **≥3.18082160059020e-6**<br>[Index-two D6/E7 lattice; center density `4`](research/e7_d6_lattice34_20261125/) | **80.015201%** |
| 35 | ≈9.46190415115372e-7<br>[B35 — Nebe–Sloane catalogue](https://www.math.rwth-aachen.de/homes/Gabriele.Nebe/LATTICES/density.html) | **≥1.54512247769657e-6**<br>[Nonradical D6/E7 lattice lift; center density `8/sqrt(3)`](research/e7_d6_nonradical_lift35_20261125/) | **63.30%** |
| 36 | ≈6.16146609469180e-7<br>[KP36 — Kschischang–Pasupathy (1992)](https://doi.org/10.1109/18.119683) | **≥1.11031619697710e-6**<br>[Hermitian E7 glue: order-four lift; center density `8`](research/e7_hermitian35_20261123/) | **80.20%** |
| 37 | ≈3.21356200759300e-7<br>[D37 — Conway–Sloane (1999), p. xxxvii](https://www.math.rwth-aachen.de/homes/Gabriele.Nebe/LATTICES/density.html) | **≥5.24772478359786e-7**<br>[Primitive 37D section of the coupled E7 lift; center density `16/sqrt(3)`](research/e7_37_section_20261123/) | **63.30%** |
| 38 | ≈2.17566730891289e-7<br>[Dorofeev–Sun–Wang (2026), Table 1](https://arxiv.org/html/2607.20359v4#S1.T1) | **≥2.8265134205979e-7**<br>[Triangular E7 lift, center density `64/(3*sqrt(3))`](research/e7_triangular38_20261212/) | **29.91%** |
| 49 | ≈4.128837170599e-9 (**derived**)<br>P48q × A1 — [Bos–Conway–Sloane (1982), §5](https://neilsloane.com/doc/Me103.pdf); [exact comparison](research/covering_and_deep_cosets_20261115/literature_comparisons.json) | ≈7.151355755657e-9<br>[Explicit deeper P48q half-coset; full minimum certificate](research/covering_and_deep_cosets_20261115/DEEPER_PROOF.md) | **73.205081%** |
| 50 | ≈8.408155459659e-10 (**derived**)<br>P48q × A2 — [Bos–Conway–Sloane (1982), §5](https://neilsloane.com/doc/Me103.pdf); [exact comparison](research/covering_and_deep_cosets_20261115/literature_comparisons.json) | ≈2.522446637898e-9<br>[Deep plane + fitted metric; explicit minimum-6 lattice](research/adaptive_layers_20261115/P48_PROOF.md) | **200.000000%** |
| 51 | ≈1.798425511734e-10 (**derived**)<br>P48q × A3 — [Bos–Conway–Sloane (1982), §5](https://neilsloane.com/doc/Me103.pdf); [exact comparison](research/covering_and_deep_cosets_20261115/literature_comparisons.json) | **≥9.34489307985541e-10**<br>[Explicit P48n quaternionic lattice](research/p48n_hurwitz_20261122/) | **419.615242%** |
| 52 | ≈1.094979637686e-10 (**derived**)<br>Two Blichfeldt sections of Leterrier54 — [Leterrier (2022), Corollary 1.4](https://doi.org/10.1007/s40993-022-00321-0); [derivation](research/range48_96_20261115/verify_range.py) | **≥3.95931817049999e-10**<br>[Explicit P48n quaternionic lattice](research/p48n_hurwitz_20261122/) | **261.588292%** |
| 53 | ≈1.256125809644e-10 (**derived**)<br>One Blichfeldt section of Leterrier54 — [Leterrier (2022), Corollary 1.4](https://doi.org/10.1007/s40993-022-00321-0); [comparison derivation](research/range48_96_20261115/verify_range.py) | **≥2.3476381600086499831016e-10**<br>[Barnes–Wall section](research/bw64_layers_20261212/SECTIONS.md) | **86.89514%** |
| 54 | ≈1.46699394710872e-10<br>[Leterrier (2022), Corollary 1.4](https://doi.org/10.1007/s40993-022-00321-0) | **≥1.5942032949204673137582e-10**<br>[Barnes–Wall section](research/bw64_layers_20261212/SECTIONS.md) | **8.67142963%** |
| 55 | ≈7.403792068182e-11 (**derived**)<br>[Repaired Leterrier lamination](research/tilted55_20261116/PROOF.md#external-source-correction) | **≥1.0727742249847613551259e-10**<br>[Barnes–Wall section](research/bw64_layers_20261212/SECTIONS.md) | **44.89%** |
| 56 | ≈5.35530073542807e-11<br>[Shioda MW56](https://link.springer.com/book/10.1007/978-981-32-9301-4) | **≥7.154767656643975223297e-11**<br>[MW64 parity section](research/mw64_parity_20261212/README.md) | **33.6016%** |
| 57 | ≈8.85119018168e-12 (**derived**)<br>MW56 × A1 — [Schütt–Shioda, Theorem 13.35, p=29](https://web.archive.org/web/20200209144320id_/http://www2.iag.uni-hannover.de/%7Eschuett/BookMWL17.pdf) | **≥3.344708982933937377261e-11**<br>[MW64 parity section](research/mw64_parity_20261212/README.md) | **277.8823%** |
| 58 | ≈4.474935526505e-12 (**derived**)<br>Γ72 perpendicular to a rank-14 Leech block — [Nebe (2012), §4.2](https://arxiv.org/abs/1008.2862); [exact derived section](research/novel_routes_20261113/audits/verify_gamma72_leech_sections.py) | **≥1.789974210601984405032e-11**<br>[MW64 parity section](research/mw64_parity_20261212/README.md) | **300.0000%** |
| 59 | ≈2.585163653787e-12 (**derived**)<br>Γ72 perpendicular to √2κ13 — [Nebe (2012), §4.2](https://arxiv.org/pdf/1008.2862) + [classical κ13 catalogue data](https://www.math.rwth-aachen.de/~Gabriele.Nebe/LATTICES/KAPPA13.html); [derivation](constructions/dim59/#literature-derived-comparison) | **≥1.007467828703878817869e-11**<br>[MW64 parity section](research/mw64_parity_20261212/README.md) | **289.7114%** |
| 60 | ≈[1.668964977674e-12, 1.680573547119e-12)<br>Elkies section guarantee — [Vardy (1999), §4, p.278](https://doi.org/10.1090/S0002-9947-99-02169-8); published log₂ δ prefix 19.04… | **≈6.49330817037e-12**<br>[MW64 norm-2 dual section](research/mw64_jet_parity_20261204/DUAL_NORM2.md) | **>286.37%** |
| 61 | ≈[1.508819950024e-12, 1.519314622713e-12)<br>Elkies section guarantee — [Vardy (1999), §4, p.278](https://doi.org/10.1090/S0002-9947-99-02169-8); published log₂ δ prefix 20.54… | **≈4.15088987460e-12**<br>[MW64 norm-2 dual section](research/mw64_jet_parity_20261204/DUAL_NORM2.md) | **>173.20%** |
| 62 | ≈[1.440184355054e-12, 1.450201629426e-12)<br>Elkies section guarantee — [Vardy (1999), §4, p.278](https://doi.org/10.1090/S0002-9947-99-02169-8); published log₂ δ prefix 22.13… | **≈3.03936986611e-12**<br>[MW64 norm-2 dual section](research/mw64_jet_parity_20261204/DUAL_NORM2.md) | **>109.58%** |
| 63 | ≈1.5665999994e-12<br>[Elkies E63, reported by Vardy (1999), §4](https://doi.org/10.1090/S0002-9947-99-02169-8) (reported floor) | **≈2.34183083200e-12**<br>[MW64 norm-2 dual section](research/mw64_jet_parity_20261204/DUAL_NORM2.md) | **≈49.48%** |
| 64 | ≈1.3260632967e-12<br>[Nebe Ne64](https://www.math.rwth-aachen.de/~Gabriele.Nebe/LATTICES/CQ64b.html) | **≈2.06730267406e-12**<br>[MW64 jet-parity lattice](research/mw64_jet_parity_20261204/) | **≈55.90%** |
| 65 | ≈3.201378537714e-13 (**derived**)<br>Γ72/Leech-block section, normal rank 7 — [Nebe (2012), §4.2](https://arxiv.org/abs/1008.2862); [section derivation](research/novel_routes_20261113/audits/verify_gamma72_leech_sections.py) | **≈9.05486589265e-13**<br>[MW64 three-phase layers](research/mw64_jet_parity_20261204/LAYERS_65_66.md#65d) | **≈182.84%** |
| 66 | ≈2.272528652057e-13 (**derived**)<br>Γ72/Leech-block section, normal rank 6 — [Nebe (2012), §4.2](https://arxiv.org/abs/1008.2862); [section derivation](research/novel_routes_20261113/audits/verify_gamma72_leech_sections.py) | **≥4.54505730411327075767e-13**<br>[Barnes–Wall triangular grid, 9 translates](research/bw64_layers_20261212/README.md) | **100%** |
| 67 | ≈1.698310457767e-13 (**derived**)<br>Γ72/Leech-block section, normal rank 5 — [Nebe (2012), §4.2](https://arxiv.org/abs/1008.2862); [section derivation](research/novel_routes_20261113/audits/verify_gamma72_leech_sections.py) | **≥2.40177368249381766281e-13**<br>[Barnes–Wall FCC grid, 27 translates](research/bw64_layers_20261212/README.md) | **41.4213%** |
| 68 | ≈1.454792126225e-13 (**derived**)<br>Γ72/Leech-block section, normal rank 4 — [Nebe (2012), §4.2](https://arxiv.org/abs/1008.2862); [section derivation](research/novel_routes_20261113/audits/verify_gamma72_leech_sections.py) | ≈2.200710220661e-13<br>[Explicit Γ72 antipode; exact normal, period and shifts](research/novel_routes_20261113/higher_parent/) | **51.273174%** |
| 69 | ≈1.23719412351e-13 (**derived**)<br>Γ72/Leech-block section, normal rank 3 — [Nebe (2012), §4.2](https://arxiv.org/abs/1008.2862); [section derivation](research/novel_routes_20261113/audits/verify_gamma72_leech_sections.py) | ≈1.908606667819e-13<br>[Explicit Γ72 antipode; exact normal, period and shifts](research/novel_routes_20261113/higher_parent/) | **54.268973%** |
| 70 | ≈1.206263329664e-13 (**derived**)<br>Γ72/Leech-block section, normal rank 2 — [Nebe (2012), §4.2](https://arxiv.org/abs/1008.2862); [section derivation](research/novel_routes_20261113/audits/verify_gamma72_leech_sections.py) | ≈1.73198888183e-13<br>[Explicit Γ72 antipode; exact normal, period and shifts](research/novel_routes_20261113/higher_parent/) | **43.582984%** |
| 71 | ≈1.238694909866e-13 (**derived**)<br>Γ72/Leech-block section, normal rank 1 — [Nebe (2012), §4.2](https://arxiv.org/abs/1008.2862); [section derivation](research/novel_routes_20261113/audits/verify_gamma72_leech_sections.py) | ≈1.417772488475e-13<br>[Explicit Γ72 antipode; exact normal, period and shifts](research/novel_routes_20261113/higher_parent/) | **14.456956%** |
| 73 | ≈2.132314974725e-14 (**derived**)<br>Γ72 × A1 — [Nebe (2012)](https://arxiv.org/abs/1008.2862) | **≥4.26462994945094e-14**<br>[Exact Γ72 half-coset lattice](research/gamma72_depth6_20261122/) | **100%** |
| 74 | ≈3.575177737935e-15 (**derived**)<br>Γ72 × A2 — [Nebe (2012)](https://arxiv.org/abs/1008.2862) | **≥1.43007109517410e-14**<br>[Exact Γ72 half-coset lattice](research/gamma72_depth6_20261122/) | **300%** |
| 75 | ≈6.315750546658e-16 (**derived**)<br>Γ72 × A3 — [Nebe (2012)](https://arxiv.org/abs/1008.2862) | **≥5.05260043732660e-15**<br>[Exact Γ72 half-coset lattice](research/gamma72_depth6_20261122/) | **700%** |
| 76 | ≈1.279866139755e-16 (**derived**)<br>Γ72 × D4 — [Nebe (2012)](https://arxiv.org/abs/1008.2862) | **≥2.04778582360778e-15**<br>[Exact Γ72 half-coset lattice](research/gamma72_depth6_20261122/) | **1500%** |
| 77 | ≈9.521458141249e-17 (**derived**)<br>Bare L80 section, normal rank 3 — [Bachoc–Nebe (1998)](https://www.math.rwth-aachen.de/~Gabriele.Nebe/papers/extremm22.pdf); [normal matrix audit](research/cross_dimension_lower_20261115/l80_results.json) | **≥6.73268761846130e-16**<br>[Half-root Γ72–D4 lattice](research/gamma72_root_tilt_20261122/) | **607.106781%** |
| 78 | ≈9.523775961404e-17 (**pinned external-derived example**)<br>L80 perpendicular to2A2 — [Bachoc–Nebe(1998)](https://www.math.rwth-aachen.de/~Gabriele.Nebe/papers/extremm22.pdf) · [Exact derivation and scope](research/packing78_verified_20261117/) | **≥2.53967358970778e-16**<br>[Half-root Γ72–D4 lattice](research/gamma72_root_tilt_20261122/) | **166.666666%** |
| 79 | ≈9.274742674901e-17 (**derived**)<br>L80 perpendicular to a minimum vector — [Bachoc–Nebe (1998)](https://www.math.rwth-aachen.de/~Gabriele.Nebe/papers/extremm22.pdf) | ≈1.119208813283e-16<br>[Explicit MW80 antipode; exact period, shifts and minimum attainment](research/creative_sections_20261116/PROOF.md) | **20.672762%** |
| 81 | ≈1.595311593607e-17 (**derived**)<br>MW80 × A1 — [Schütt–Shioda (2017 author draft), Theorem 13.35, p=41](https://web.archive.org/web/20200209144320id_/http://www2.iag.uni-hannover.de/%7Eschuett/BookMWL17.pdf); [exact comparison](research/covering_and_deep_cosets_20261115/literature_comparisons.json) | **≥3.11676686777472220e-17**<br>[Displaced MW80 layers](research/mw80_tilt_20261212/README.md) | **95.3704%** |
| 82 | ≈2.541814578499e-18 (**derived**)<br>MW80 × A2 — [Schütt–Shioda, Theorem 13.35, p=41](https://web.archive.org/web/20200209144320id_/http://www2.iag.uni-hannover.de/%7Eschuett/BookMWL17.pdf) | **≥9.70200425175655943e-18**<br>[Displaced MW80 layers](research/mw80_tilt_20261212/README.md) | **281.6959%** |
| 83 | ≈5.446261557232e-19 (**derived**)<br>BCS88 perpendicular to √2 D5 — [Bos–Conway–Sloane (1982), Theorems 1–2, Eq. (15)](https://neilsloane.com/doc/Me103.pdf); [exact section audit](research/bcs83_comparator_20261117/) | **≥3.08087078338732e-18**<br>[Bachoc–Nebe lattice + independently audited overlapping deep-coset parity extension](research/packing83_85_deep_verified_20261117/README_DEEP.md) | **>465.685424%** |
| 84 | ≈2.970203932666e-19 (**derived**)<br>Section of BCS88 perpendicular to √2 D4 — [Bos–Conway–Sloane (1982), Theorems 1–2, Eq. (15)](https://neilsloane.com/doc/Me103.pdf); [derivation and exact matrix audit](research/priority_resolution_20261115/CLASSICAL_SECTIONS.md) | **≥1.18808157306620e-18**<br>[Bachoc–Nebe lattice + independently audited overlapping deep-coset parity extension](research/packing83_85_deep_verified_20261117/README_DEEP.md) | **300%** |
| 85 | ≈1.610346851551e-19 (**derived**)<br>Section of BCS88 perpendicular to √2 A3 — [Bos–Conway–Sloane (1982), Theorems 1–2, Eq. (15)](https://neilsloane.com/doc/Me103.pdf); [derivation and exact matrix audit](research/priority_resolution_20261115/CLASSICAL_SECTIONS.md) | **≥4.55474871517601e-19**<br>[Bachoc–Nebe lattice + independently audited overlapping deep-coset parity extension](research/packing83_85_deep_verified_20261117/README_DEEP.md) | **>182.842712%** |
| 86 | ≈1.002298419482e-19 (**derived**)<br>BCS88 perpendicular to √2A2 — [Bos–Conway–Sloane (1982), Theorems 1–2](https://neilsloane.com/doc/Me103.pdf); [derived section](research/priority_resolution_20261115/CLASSICAL_SECTIONS.md) | **≥3.29986635671396336e-19**<br>[MW92 projection, 7 translates](research/mw92_dual_20261212/README.md) | **229.2299%** |
| 87 | ≈6.578926483929e-20 (**derived**)<br>BCS88 perpendicular to √2A1 — [Bos–Conway–Sloane (1982), Theorems 1–2](https://neilsloane.com/doc/Me103.pdf); [derived section](research/priority_resolution_20261115/CLASSICAL_SECTIONS.md) | **≥2.83042893091907911e-19**<br>[MW92 projection, 6 translates](research/mw92_dual_20261212/README.md) | **330.2265%** |
| 88 | ≈4.95809518917e-20<br>Minimum-8 unimodular lattices — [Sakamoto (2026)](https://arxiv.org/abs/2609.15633v2); same density as [BCS1982](https://neilsloane.com/doc/Me103.pdf) | **≥2.42250297455694e-19**<br>[Correlated Mordell–Weil dual-normal sections with optimized simplex translate clusters](research/packing_release8590_20261117/PROOF.md) | **>388.59%** |
| 89 | ≈5.435520207304e-20 (**derived**)<br>MW92 sections via Levenshtein spherical LP and [Cohn–Zhao (2014), Proposition2.1](https://arxiv.org/html/1212.5966) — parent: [Schütt–Shioda, Theorem13.35](https://web.archive.org/web/20200209144320id_/http://www2.iag.uni-hannover.de/%7Eschuett/BookMWL17.pdf); [exact derivation and independent check](research/external_comparison85_90_20261117/KL_PROOF.md) | **≥1.98839756239036865e-19**<br>[MW92 projection, 4 translates](research/mw92_dual_20261212/README.md) | **>265.80%** |
| 90 | ≈7.200357004613e-20 (**derived**)<br>MW92 sections via Levenshtein spherical LP and [Cohn–Zhao (2014), Proposition2.1](https://arxiv.org/html/1212.5966) — parent: [Schütt–Shioda, Theorem13.35](https://web.archive.org/web/20200209144320id_/http://www2.iag.uni-hannover.de/%7Eschuett/BookMWL17.pdf); [exact derivation and independent check](research/external_comparison85_90_20261117/KL_PROOF.md) | **≥1.61584267273781e-19**<br>[Correlated Mordell–Weil dual-normal sections with optimized simplex translate clusters](research/packing_release8590_20261117/PROOF.md) | **>124.41%** |
| 91 | ≈[9.598621803784e-20, 9.59946031323e-20] (**derived**)<br>MW92 / full Rogers-simplex section — [Schütt–Shioda, Theorem 13.35](<https://web.archive.org/web/20200209144320id_/http://www2.iag.uni-hannover.de/%7Eschuett/BookMWL17.pdf>) + [Rogers (1958)](https://doi.org/10.1112/plms/s3-8.4.609); [derived interval](research/mw92_sections_20261115/PROOF.md#external-comparisons-including-the-full-rogers-consequence) | **≥1.28046110298280e-19**<br>[Primitive MW92 bare lattice section](research/lattice_lower_49_96_20261122/SOURCE_NOTES.md#8691d-mw92-bare-kernels) | **>33.38%** |
| 93 | ≈1.702354782363e-20 (**derived**)<br>MW92 × A1 — [Schütt–Shioda, Theorem 13.35, p=47](https://web.archive.org/web/20200209144320id_/http://www2.iag.uni-hannover.de/%7Eschuett/BookMWL17.pdf) | **≥3.404709564726712e-20**<br>[Explicit MW92 cyclic-phase lattice](research/mw92_cyclic_93_96_20261128/README.md) | **+100%** |
| 94 | ≈2.534314091589e-21 (**derived**)<br>MW92 × A2 — [Schütt–Shioda, Theorem 13.35, p=47](https://web.archive.org/web/20200209144320id_/http://www2.iag.uni-hannover.de/%7Eschuett/BookMWL17.pdf) | **≥1.0137256366355731e-20**<br>[Explicit MW92 cyclic-phase lattice](research/mw92_cyclic_93_96_20261128/README.md) | **+300%** |
| 95 | ≈3.980717377502e-22 (**derived**)<br>MW92 × A3 — [Schütt–Shioda, Theorem 13.35, p=47](https://web.archive.org/web/20200209144320id_/http://www2.iag.uni-hannover.de/%7Eschuett/BookMWL17.pdf) | **≥3.1845739020018753e-21**<br>[Explicit MW92 cyclic-phase lattice](research/mw92_cyclic_93_96_20261128/README.md) | **+700%** |
| 96 | ≈2.795023294827e-22<br>P48q-based lattice — [Bos–Conway–Sloane (1982), Eq. (15), Table 1, p.177](https://neilsloane.com/doc/Me103.pdf); exact center density `3^48/2^24` | **≥1.14918432202345648e-21**<br>[Explicit MW92 cyclic-phase lattice](research/mw92_cyclic_93_96_20261128/README.md) | **+311.1537%** |

**Scope:** Some rows are existence bounds, not explicit packings. Named comparisons include derived guarantees; they do not establish exhaustive priority. [Sources and exact gains](research/covering_and_deep_cosets_20261115/PRIORITY.md) · [Full audit and research notes](RELEASE_NOTES_20261117.md#packing-comparison-and-research-notes).

**55D** also exceeds the [disputed printed figure](research/tilted55_20261116/PROOF.md#external-source-correction) by **12.23%**. The tables use the repaired lamination as the historical comparison. [Exact calculation](research/bw64_layers_20261212/SECTIONS.md)

<a id="registered-results"></a>

## General upper bounds

**14 December, stronger unrestricted 6D:** [Coupled Voronoi hinges and full flag volume](research/d6-coupled-hinge-exterior-20261214/) give **<0.400340361025**. This supersedes the earlier full-flag endpoint by forcing a positive volume share of longer flags rather than refining the same integral.

**14 December, unrestricted 4D and 5D:** [Full and coupled Voronoi flags](research/d4-d5-coupled-flag-exterior-20261214/) give **<0.627821923471** and **<0.504437298991825**, below the reported Hashimoto values in both dimensions (Zenodo v1.0.1, [DOI](https://doi.org/10.5281/zenodo.25161938)). Exact arithmetic replays the new exterior estimates, with Li's pinned pointwise crops as inputs. Together with the 6D and 7D notes below this improves all four reported unrestricted 4–7D endpoints.

**14 December, unrestricted 7D:** [Sliced Voronoi flag exterior](research/d7-sliced-flag-exterior-20261214/) proves **<0.318601781967**, improving the [reported Hashimoto bound 0.3186119621983869](https://leapsinbounds.org/constants/sphere-packing-7/) (Zenodo v1.0.1, [DOI](https://doi.org/10.5281/zenodo.25161938)). The new rational certificate uses the orthogonal last flag increment and the pinned Li crop input.

**14 December, unrestricted 6D:** [Full Voronoi flag exterior](research/d6-full-flag-exterior-20261214/) proves **<0.400340437136745**, improving the [reported Hashimoto bound 0.4003404371814636](https://leapsinbounds.org/constants/sphere-packing-6/) (Zenodo v1.0.1, [DOI](https://doi.org/10.5281/zenodo.25161938)). This uses the pinned Li pointwise crop and independently checks the new exterior fraction in exact rational arithmetic.

**12 December 2026.** [Compact cyclic profiles](research/compact_profiles_20261212/) improve all **37** unrestricted density bounds in [C. Kremer’s 2026 table](https://github.com/calistra-labs/calistra-math-proofs/blob/ce0972911c3149c4efeb72734eaef8a7f498ef2e/sphere-packing-upper-bounds/replay_endpoints.tsv). The largest relative decrease is **1.603048% in 29D**, giving $\Delta_{29}<0.000325497810416987$. Sixteen decreases exceed 1%. Two further improvements in **9D** and **16D** use the previous repository values for comparison. The 9D proof uses a published average neighbor count and the 16D proof replays the spherical count locally. [Proof](research/compact_profiles_20261212/PROOF.md) · [Density and center density](research/compact_profiles_20261212/results.csv) · [Replay](research/compact_profiles_20261212/verify.py)

**2 December, unrestricted 4–7D:** [Ridge-weighted Voronoi flags](research/d4-ridge-weighted-flags-20261202/) give **<0.627824700** in 4D for arbitrary packings, improving [Li’s later unrestricted <0.627861660809877](https://github.com/Felpix-Studios/sphere-packing/blob/c575eb63575aa1634cbf98afc3a47627136a9fce/preprints/D4/README.md) by a new whole-cell exterior volume argument. In [5D](research/d5-sharp-square-hinge-20261202/), the strict bound is **<0.5044372990011**; the same package proves a high-dimensional obstruction to this threshold-only transfer. In [6D and 7D](research/voronoi_flags_6_7_20261202/), the corresponding strict bounds are **<0.400340460063** and **<0.318634446**. These proofs import Li’s pinned pointwise cropped-cell estimates and provide independent exact arithmetic for the refinements.

**30 November, historical unrestricted 4–7D:** [Recovering exterior Voronoi volume](research/voronoi_exterior_4_7_20261130/) strengthened Kevin Li’s earlier bounds to **[<0.628063471](research/d4-full-width-exterior-20261130/)** (including the 4D sign-graph credit and exterior wedge refinement), **<0.504437299023126**, **<0.400340550228628**, and **<0.318741391165762**, respectively. The [same stronger hinge lemma in 5–7D](research/delaunay-hinge-5-7-20261130/) sharpens the three higher-dimensional rows. These are strict but small improvements, derived using Li’s pinned truncated-cell certificates as inputs rather than rerunning their drivers. The older methods remain separately reproducible in the original registry.

**Recorded upper U** and **lower L** are the registered reference values used for the percentages in that row. For current lower bounds, use the [lower-bound catalog](LOWER_BOUNDS_1_96.md). **Comparison method / source** names the method behind U and links to its paper or pinned certificate; **Our method / proof** describes the new bound N. A recorded comparison is not a claim about the latest worldwide record. [Full source titles, versions and comparison scope](COMPARISONS.md#table-comparison-methods-and-sources).

| Dimension / lower L | Recorded upper U / source | Our upper N / method | Upper decrease | Gap decrease |
|---|---|---|---:|---:|
| 4<br>**L:** [≈0.61685](https://cohn.mit.edu/sphere-packing/) | 0.627861660809877<br>[Kevin Li, pinned full bound](https://github.com/Felpix-Studios/sphere-packing/blob/c575eb63575aa1634cbf98afc3a47627136a9fce/preprints/D4/README.md) | <0.627821923471<br>[Full Voronoi flag exterior](research/d4-d5-coupled-flag-exterior-20261214/) | 0.006329% | 0.360866% |
| 5<br>**L:** [≈0.46526](https://cohn.mit.edu/sphere-packing/) | 0.5044372990232062<br>[Kevin Li, live Cohn table](https://cohn.mit.edu/sphere-packing/#31) | <0.504437298991825<br>[Coupled Voronoi hinge transfer](research/d4-d5-coupled-flag-exterior-20261214/) | <0.000001% | <0.000004% |
| 6<br>**L:** [≈0.37295](https://cohn.mit.edu/sphere-packing/) | 0.400340550250618<br>[Kevin Li, pinned pointwise crop](https://github.com/Felpix-Studios/sphere-packing/blob/c575eb63575aa1634cbf98afc3a47627136a9fce/preprints/D5-D7/README.md) | <0.400340361025<br>[Coupled Voronoi hinge exterior](research/d6-coupled-hinge-exterior-20261214/) | 0.000047% | 0.000691% |
| 7<br>**L:** [≈0.29530](https://cohn.mit.edu/sphere-packing/) | 0.318741391960<br>[Kevin Li, pinned pointwise crop](https://github.com/Felpix-Studios/sphere-packing/blob/c575eb63575aa1634cbf98afc3a47627136a9fce/preprints/D5-D7/README.md) | <0.318601781967<br>[Sliced Voronoi flag exterior](research/d7-sliced-flag-exterior-20261214/) | 0.043800% | 0.595570% |
| 9<br>**L:** [≈0.14577](https://cohn.mit.edu/sphere-packing/) | 0.190926892<br>[Cyclic kernel with count — SpherePackings 1cc7ad4](https://github.com/alexlegeartis/SpherePackings/blob/1cc7ad4f543d0efdd31a91181884f4fd85186869/RESULTS.json) | <0.190916108069910<br>[Compact cyclic profile + average shell count](research/compact_profiles_20261212/) · [Sources & formulas](COMPARISONS.md) | 0.0056% | 0.0239% |
| 10<br>**L:** [≈0.099616](https://cohn.mit.edu/sphere-packing/) | 0.14324016750753729<br>[Three-point SDP — C. Kremer (2026)](https://github.com/calistra-labs/calistra-math-proofs/blob/ce0972911c3149c4efeb72734eaef8a7f498ef2e/sphere-packing-upper-bounds/replay_endpoints.tsv) | <0.143021592988076<br>[Compact cyclic profile + degree-121 Laguerre expansion](research/compact_profiles_20261212/) · [Sources & formulas](COMPARISONS.md) | 0.1526% | 0.5010% |
| 11<br>**L:** [≈0.066238](https://cohn.mit.edu/sphere-packing/) | 0.10655615310453395<br>[Three-point SDP — C. Kremer (2026)](https://github.com/calistra-labs/calistra-math-proofs/blob/ce0972911c3149c4efeb72734eaef8a7f498ef2e/sphere-packing-upper-bounds/replay_endpoints.tsv) | <0.105613776195562<br>[Compact cyclic profile + degree-121 Laguerre expansion](research/compact_profiles_20261212/) · [Sources & formulas](COMPARISONS.md) | 0.8844% | 2.3374% |
| 12<br>**L:** [≈0.049454](https://cohn.mit.edu/sphere-packing/) | 0.079338981799903743<br>[Three-point SDP — C. Kremer (2026)](https://github.com/calistra-labs/calistra-math-proofs/blob/ce0972911c3149c4efeb72734eaef8a7f498ef2e/sphere-packing-upper-bounds/replay_endpoints.tsv) | <0.0784925629073958<br>[Compact cyclic profile + degree-121 Laguerre expansion](research/compact_profiles_20261212/) · [Sources & formulas](COMPARISONS.md) | 1.0668% | 2.8323% |
| 13<br>**L:** [≈0.032014](https://cohn.mit.edu/sphere-packing/) | 0.059832321740113964<br>[Three-point SDP — C. Kremer (2026)](https://github.com/calistra-labs/calistra-math-proofs/blob/ce0972911c3149c4efeb72734eaef8a7f498ef2e/sphere-packing-upper-bounds/replay_endpoints.tsv) | <0.0593742705544596<br>[Compact cyclic profile + degree-121 Laguerre expansion](research/compact_profiles_20261212/) · [Sources & formulas](COMPARISONS.md) | 0.7656% | 1.6466% |
| 14<br>**L:** [≈0.021624](https://cohn.mit.edu/sphere-packing/) | 0.044920990700147184<br>[Three-point SDP — C. Kremer (2026)](https://github.com/calistra-labs/calistra-math-proofs/blob/ce0972911c3149c4efeb72734eaef8a7f498ef2e/sphere-packing-upper-bounds/replay_endpoints.tsv) | <0.0447140474158536<br>[Compact cyclic profile + degree-121 Laguerre expansion](research/compact_profiles_20261212/) · [Sources & formulas](COMPARISONS.md) | 0.4607% | 0.8883% |
| 15<br>**L:** [≈0.016858](https://cohn.mit.edu/sphere-packing/) | 0.03366570281594973<br>[Three-point SDP — C. Kremer (2026)](https://github.com/calistra-labs/calistra-math-proofs/blob/ce0972911c3149c4efeb72734eaef8a7f498ef2e/sphere-packing-upper-bounds/replay_endpoints.tsv) | <0.0335653558245324<br>[Compact cyclic profile + degree-121 Laguerre expansion](research/compact_profiles_20261212/) · [Sources & formulas](COMPARISONS.md) | 0.2981% | 0.5970% |
| 16<br>**L:** [≈0.014708](https://www.math.rwth-aachen.de/~Gabriele.Nebe/LATTICES/BW16.html) | 0.024900975<br>[Cyclic kernel with count — SpherePackings 1cc7ad4](https://github.com/alexlegeartis/SpherePackings/blob/1cc7ad4f543d0efdd31a91181884f4fd85186869/RESULTS.json) | <0.0248878471037211<br>[Compact cyclic profile + spherical shell count](research/compact_profiles_20261212/) · [Sources & formulas](COMPARISONS.md) | 0.0527% | 0.1288% |
| 17<br>**L:** [≈0.0088113](https://doi.org/10.4153/CJM-1964-065-1) | 0.017983487021387343<br>[Three-point SDP — C. Kremer (2026)](https://github.com/calistra-labs/calistra-math-proofs/blob/ce0972911c3149c4efeb72734eaef8a7f498ef2e/sphere-packing-upper-bounds/replay_endpoints.tsv) | <0.0179049393745855<br>[Compact cyclic profile + degree-121 Laguerre expansion](research/compact_profiles_20261212/) · [Sources & formulas](COMPARISONS.md) | 0.4368% | 0.8564% |
| 18<br>**L:** [≈0.0061679](https://doi.org/10.1023/A:1008733715001) | 0.012916004536069451<br>[Three-point SDP — C. Kremer (2026)](https://github.com/calistra-labs/calistra-math-proofs/blob/ce0972911c3149c4efeb72734eaef8a7f498ef2e/sphere-packing-upper-bounds/replay_endpoints.tsv) | <0.0128257670241295<br>[Compact cyclic profile + degree-121 Laguerre expansion](research/compact_profiles_20261212/) · [Sources & formulas](COMPARISONS.md) | 0.6986% | 1.3372% |
| 19<br>**L:** [≈0.0041474](https://arxiv.org/abs/2505.02394v1) | 0.009204001372399186<br>[Three-point SDP — C. Kremer (2026)](https://github.com/calistra-labs/calistra-math-proofs/blob/ce0972911c3149c4efeb72734eaef8a7f498ef2e/sphere-packing-upper-bounds/replay_endpoints.tsv) | <0.00911355296137446<br>[Compact cyclic profile + degree-121 Laguerre expansion](research/compact_profiles_20261212/) · [Sources & formulas](COMPARISONS.md) | 0.9827% | 1.7887% |
| 20<br>**L:** [≈0.0040242](https://arxiv.org/abs/2505.02394v1) | 0.006608033199864762<br>[Three-point SDP — C. Kremer (2026)](https://github.com/calistra-labs/calistra-math-proofs/blob/ce0972911c3149c4efeb72734eaef8a7f498ef2e/sphere-packing-upper-bounds/replay_endpoints.tsv) | <0.00654215497544804<br>[Compact cyclic profile + degree-121 Laguerre expansion](research/compact_profiles_20261212/) · [Sources & formulas](COMPARISONS.md) | 0.9969% | 2.5496% |
| 21<br>**L:** [≈0.0029298](https://arxiv.org/abs/2505.02394v1) | 0.0048269547436143234<br>[Three-point SDP — C. Kremer (2026)](https://github.com/calistra-labs/calistra-math-proofs/blob/ce0972911c3149c4efeb72734eaef8a7f498ef2e/sphere-packing-upper-bounds/replay_endpoints.tsv) | <0.00478444951862646<br>[Compact cyclic profile + degree-121 Laguerre expansion](research/compact_profiles_20261212/) · [Sources & formulas](COMPARISONS.md) | 0.8806% | 2.2405% |
| 22<br>**L:** [≈0.0024510](https://cohn.mit.edu/sphere-packing/) | 0.0035749080323955644<br>[Three-point SDP — C. Kremer (2026)](https://github.com/calistra-labs/calistra-math-proofs/blob/ce0972911c3149c4efeb72734eaef8a7f498ef2e/sphere-packing-upper-bounds/replay_endpoints.tsv) | <0.00355511100789803<br>[Compact cyclic profile + degree-121 Laguerre expansion](research/compact_profiles_20261212/) · [Sources & formulas](COMPARISONS.md) | 0.5538% | 1.7615% |
| 23<br>**L:** [≈0.0019072](https://cohn.mit.edu/sphere-packing/) | 0.002590955680626855<br>[Three-point SDP — C. Kremer (2026)](https://github.com/calistra-labs/calistra-math-proofs/blob/ce0972911c3149c4efeb72734eaef8a7f498ef2e/sphere-packing-upper-bounds/replay_endpoints.tsv) | <0.00257848464455465<br>[Compact cyclic profile + degree-121 Laguerre expansion](research/compact_profiles_20261212/) · [Sources & formulas](COMPARISONS.md) | 0.4813% | 1.8239% |
| 25<br>**L:** [≈0.00067721](https://cohn.mit.edu/sphere-packing/) | 0.0013556056015463784<br>[Three-point SDP — C. Kremer (2026)](https://github.com/calistra-labs/calistra-math-proofs/blob/ce0972911c3149c4efeb72734eaef8a7f498ef2e/sphere-packing-upper-bounds/replay_endpoints.tsv) | <0.00134958777139999<br>[Compact cyclic profile + degree-121 Laguerre expansion](research/compact_profiles_20261212/) · [Sources & formulas](COMPARISONS.md) | 0.4439% | 0.8871% |
| 26<br>**L:** [≈0.00026922](https://cohn.mit.edu/sphere-packing/) | 0.00095501130600064818<br>[Three-point SDP — C. Kremer (2026)](https://github.com/calistra-labs/calistra-math-proofs/blob/ce0972911c3149c4efeb72734eaef8a7f498ef2e/sphere-packing-upper-bounds/replay_endpoints.tsv) | <0.000949367890527997<br>[Compact cyclic profile + degree-121 Laguerre expansion](research/compact_profiles_20261212/) · [Sources & formulas](COMPARISONS.md) | 0.5909% | 0.8229% |
| 27<br>**L:** [≈0.00015759](https://cohn.mit.edu/sphere-packing/) | 0.00066922392322419288<br>[Three-point SDP — C. Kremer (2026)](https://github.com/calistra-labs/calistra-math-proofs/blob/ce0972911c3149c4efeb72734eaef8a7f498ef2e/sphere-packing-upper-bounds/replay_endpoints.tsv) | <0.000662358184409341<br>[Compact cyclic profile + degree-121 Laguerre expansion](research/compact_profiles_20261212/) · [Sources & formulas](COMPARISONS.md) | 1.0259% | 1.3419% |
| 28<br>**L:** [≈0.00010464](https://cohn.mit.edu/sphere-packing/) | 0.00046727334769384223<br>[Three-point SDP — C. Kremer (2026)](https://github.com/calistra-labs/calistra-math-proofs/blob/ce0972911c3149c4efeb72734eaef8a7f498ef2e/sphere-packing-upper-bounds/replay_endpoints.tsv) | <0.000461445411224693<br>[Compact cyclic profile + degree-121 Laguerre expansion](research/compact_profiles_20261212/) · [Sources & formulas](COMPARISONS.md) | 1.2472% | 1.6071% |
| 29<br>**L:** [≈0.000034145](https://cohn.mit.edu/sphere-packing/) | 0.00033080070520263215<br>[Three-point SDP — C. Kremer (2026)](https://github.com/calistra-labs/calistra-math-proofs/blob/ce0972911c3149c4efeb72734eaef8a7f498ef2e/sphere-packing-upper-bounds/replay_endpoints.tsv) | <0.000325497810416987<br>[Compact cyclic profile + degree-121 Laguerre expansion](research/compact_profiles_20261212/) · [Sources & formulas](COMPARISONS.md) | 1.6030% | 1.7876% |
| 30<br>**L:** [≈0.000021915](https://cohn.mit.edu/sphere-packing/) | 0.0002375505559620455<br>[Three-point SDP — C. Kremer (2026)](https://github.com/calistra-labs/calistra-math-proofs/blob/ce0972911c3149c4efeb72734eaef8a7f498ef2e/sphere-packing-upper-bounds/replay_endpoints.tsv) | <0.000234292449847463<br>[Compact cyclic profile + degree-121 Laguerre expansion](research/compact_profiles_20261212/) · [Sources & formulas](COMPARISONS.md) | 1.3715% | 1.5109% |
| 31<br>**L:** [≈0.000011838](https://cohn.mit.edu/sphere-packing/) | 0.00017210433404915676<br>[Three-point SDP — C. Kremer (2026)](https://github.com/calistra-labs/calistra-math-proofs/blob/ce0972911c3149c4efeb72734eaef8a7f498ef2e/sphere-packing-upper-bounds/replay_endpoints.tsv) | <0.000170022876913461<br>[Compact cyclic profile + degree-121 Laguerre expansion](research/compact_profiles_20261212/) · [Sources & formulas](COMPARISONS.md) | 1.2094% | 1.2987% |
| 32<br>**L:** [≈0.000011041](https://cohn.mit.edu/sphere-packing/) | 0.00012240261849164762<br>[Three-point SDP — C. Kremer (2026)](https://github.com/calistra-labs/calistra-math-proofs/blob/ce0972911c3149c4efeb72734eaef8a7f498ef2e/sphere-packing-upper-bounds/replay_endpoints.tsv) | <0.000121163313076409<br>[Compact cyclic profile + degree-121 Laguerre expansion](research/compact_profiles_20261212/) · [Sources & formulas](COMPARISONS.md) | 1.0125% | 1.1129% |
| 33<br>**L:** [≈0.0000041407](https://cohn.mit.edu/sphere-packing/) | 0.000089011136917210458<br>[Three-point SDP — C. Kremer (2026)](https://github.com/calistra-labs/calistra-math-proofs/blob/ce0972911c3149c4efeb72734eaef8a7f498ef2e/sphere-packing-upper-bounds/replay_endpoints.tsv) | <0.0000882857443147647<br>[Compact cyclic profile + degree-121 Laguerre expansion](research/compact_profiles_20261212/) · [Sources & formulas](COMPARISONS.md) | 0.8149% | 0.8547% |
| 34<br>**L:** [≈0.0000017670](https://cohn.mit.edu/sphere-packing/) | 0.000063176178910404876<br>[Three-point SDP — C. Kremer (2026)](https://github.com/calistra-labs/calistra-math-proofs/blob/ce0972911c3149c4efeb72734eaef8a7f498ef2e/sphere-packing-upper-bounds/replay_endpoints.tsv) | <0.0000628173094882608<br>[Compact cyclic profile + degree-121 Laguerre expansion](research/compact_profiles_20261212/) · [Sources & formulas](COMPARISONS.md) | 0.5680% | 0.5844% |
| 35<br>**L:** [≈9.4619e-7](https://cohn.mit.edu/sphere-packing/) | 0.000043737859362565522<br>[Three-point SDP — C. Kremer (2026)](https://github.com/calistra-labs/calistra-math-proofs/blob/ce0972911c3149c4efeb72734eaef8a7f498ef2e/sphere-packing-upper-bounds/replay_endpoints.tsv) | <0.0000435001934964583<br>[Compact cyclic profile + degree-121 Laguerre expansion](research/compact_profiles_20261212/) · [Sources & formulas](COMPARISONS.md) | 0.5434% | 0.5554% |
| 36<br>**L:** [≈7.3303e-7 (this work)](constructions/dim36/) | 0.000030413299963300233<br>[Three-point SDP — C. Kremer (2026)](https://github.com/calistra-labs/calistra-math-proofs/blob/ce0972911c3149c4efeb72734eaef8a7f498ef2e/sphere-packing-upper-bounds/replay_endpoints.tsv) | <0.0000301668840899418<br>[Compact cyclic profile + degree-121 Laguerre expansion](research/compact_profiles_20261212/) · [Sources & formulas](COMPARISONS.md) | 0.8102% | 0.8302% |
| 37<br>**L:** [≈3.2136e-7](https://cohn.mit.edu/sphere-packing/) | 0.000020887999118893652<br>[Three-point SDP — C. Kremer (2026)](https://github.com/calistra-labs/calistra-math-proofs/blob/ce0972911c3149c4efeb72734eaef8a7f498ef2e/sphere-packing-upper-bounds/replay_endpoints.tsv) | <0.0000206556272249825<br>[Compact cyclic profile + degree-121 Laguerre expansion](research/compact_profiles_20261212/) · [Sources & formulas](COMPARISONS.md) | 1.1125% | 1.1298% |
| 38<br>**L:** [≈2.1757e-7](https://arxiv.org/html/2607.20359v4) | 0.000014502605201565657<br>[Three-point SDP — C. Kremer (2026)](https://github.com/calistra-labs/calistra-math-proofs/blob/ce0972911c3149c4efeb72734eaef8a7f498ef2e/sphere-packing-upper-bounds/replay_endpoints.tsv) | <0.0000142963815166758<br>[Compact cyclic profile + degree-121 Laguerre expansion](research/compact_profiles_20261212/) · [Sources & formulas](COMPARISONS.md) | 1.4220% | 1.4436% |
| 39<br>**L:** [≈1.6803e-7](https://arxiv.org/html/2607.20359v4) | 0.000010211376552808777<br>[Three-point SDP — C. Kremer (2026)](https://github.com/calistra-labs/calistra-math-proofs/blob/ce0972911c3149c4efeb72734eaef8a7f498ef2e/sphere-packing-upper-bounds/replay_endpoints.tsv) | <0.0000100650622678509<br>[Compact cyclic profile + degree-121 Laguerre expansion](research/compact_profiles_20261212/) · [Sources & formulas](COMPARISONS.md) | 1.4329% | 1.4568% |
| 40<br>**L:** [≈1.4798e-7](https://arxiv.org/html/2607.20359v4) | 0.000007304083869094317<br>[Three-point SDP — C. Kremer (2026)](https://github.com/calistra-labs/calistra-math-proofs/blob/ce0972911c3149c4efeb72734eaef8a7f498ef2e/sphere-packing-upper-bounds/replay_endpoints.tsv) | <0.00000721316614188342<br>[Compact cyclic profile + degree-121 Laguerre expansion](research/compact_profiles_20261212/) · [Sources & formulas](COMPARISONS.md) | 1.2448% | 1.2705% |
| 41<br>**L:** [≈8.6368e-8](https://arxiv.org/html/2607.20359v4) | 0.000005124813726776019<br>[Three-point SDP — C. Kremer (2026)](https://github.com/calistra-labs/calistra-math-proofs/blob/ce0972911c3149c4efeb72734eaef8a7f498ef2e/sphere-packing-upper-bounds/replay_endpoints.tsv) | <0.00000506541822761746<br>[Compact cyclic profile + degree-121 Laguerre expansion](research/compact_profiles_20261212/) · [Sources & formulas](COMPARISONS.md) | 1.1590% | 1.1788% |
| 42<br>**L:** [≈5.7517e-8](https://arxiv.org/html/2607.20359v4) | 0.0000036171520503231894<br>[Three-point SDP — C. Kremer (2026)](https://github.com/calistra-labs/calistra-math-proofs/blob/ce0972911c3149c4efeb72734eaef8a7f498ef2e/sphere-packing-upper-bounds/replay_endpoints.tsv) | <0.00000357569256772577<br>[Compact cyclic profile + degree-121 Laguerre expansion](research/compact_profiles_20261212/) · [Sources & formulas](COMPARISONS.md) | 1.1462% | 1.1647% |
| 43<br>**L:** [≈4.6423e-8](https://arxiv.org/html/2607.20359v4) | 0.0000026024976073872626<br>[Three-point SDP — C. Kremer (2026)](https://github.com/calistra-labs/calistra-math-proofs/blob/ce0972911c3149c4efeb72734eaef8a7f498ef2e/sphere-packing-upper-bounds/replay_endpoints.tsv) | <0.00000258046931885615<br>[Compact cyclic profile + degree-121 Laguerre expansion](research/compact_profiles_20261212/) · [Sources & formulas](COMPARISONS.md) | 0.8464% | 0.8618% |
| 44<br>**L:** [≈3.9244e-8](https://arxiv.org/abs/2505.02394v1) | 0.0000018263411402778424<br>[Three-point SDP — C. Kremer (2026)](https://github.com/calistra-labs/calistra-math-proofs/blob/ce0972911c3149c4efeb72734eaef8a7f498ef2e/sphere-packing-upper-bounds/replay_endpoints.tsv) | <0.00000181476527968031<br>[Compact cyclic profile + degree-121 Laguerre expansion](research/compact_profiles_20261212/) · [Sources & formulas](COMPARISONS.md) | 0.6338% | 0.6477% |
| 45<br>**L:** [≈3.5582e-8](https://arxiv.org/abs/2505.02394v1) | 0.0000012602037663717817<br>[Three-point SDP — C. Kremer (2026)](https://github.com/calistra-labs/calistra-math-proofs/blob/ce0972911c3149c4efeb72734eaef8a7f498ef2e/sphere-packing-upper-bounds/replay_endpoints.tsv) | <0.00000125184668547461<br>[Compact cyclic profile + degree-121 Laguerre expansion](research/compact_profiles_20261212/) · [Sources & formulas](COMPARISONS.md) | 0.6632% | 0.6824% |
| 46<br>**L:** [≈2.8610e-8](https://doi.org/10.1007/BF01232378) | 8.7122467624031644E-7<br>[Three-point SDP — C. Kremer (2026)](https://github.com/calistra-labs/calistra-math-proofs/blob/ce0972911c3149c4efeb72734eaef8a7f498ef2e/sphere-packing-upper-bounds/replay_endpoints.tsv) | <8.60777912687993E-7<br>[Compact cyclic profile + degree-121 Laguerre expansion](research/compact_profiles_20261212/) · [Sources & formulas](COMPARISONS.md) | 1.1991% | 1.2398% |
| 47<br>**L:** [≈2.2670e-8](https://arxiv.org/abs/2505.02394v1) | 5.91529137029874E-7<br>[Three-point SDP — C. Kremer (2026)](https://github.com/calistra-labs/calistra-math-proofs/blob/ce0972911c3149c4efeb72734eaef8a7f498ef2e/sphere-packing-upper-bounds/replay_endpoints.tsv) | <5.84600189998077E-7<br>[Compact cyclic profile + degree-121 Laguerre expansion](research/compact_profiles_20261212/) · [Sources & formulas](COMPARISONS.md) | 1.1714% | 1.2180% |
| 48<br>**L:** [≈2.3178e-8](https://doi.org/10.4153/CJM-1971-081-3) | 4.066849937192801E-7<br>[Three-point SDP — C. Kremer (2026)](https://github.com/calistra-labs/calistra-math-proofs/blob/ce0972911c3149c4efeb72734eaef8a7f498ef2e/sphere-packing-upper-bounds/replay_endpoints.tsv) | <4.01976281343870E-7<br>[Compact cyclic profile + degree-121 Laguerre expansion](research/compact_profiles_20261212/) · [Sources & formulas](COMPARISONS.md) | 1.1578% | 1.2278% |

The 4D and 5D rows use historical displayed references; the 6D and 7D rows use Li's pinned pointwise crop bounds. Their proof notes state the precise directed inequalities and dependencies. Extra digits show the small strict improvements. The 16D strict bound is 0.024900975, compared with the paper’s displayed 0.02492121. The full widened-shell count certificate is included and independently replayed. No worldwide-priority claim is made. Other densities are shown approximately to five significant digits and percentages to two decimals. Rounded display values are not substitute rigorous bounds. Full values and certificate bounds remain in [RESULTS.json](RESULTS.json); percentages use those unshortened values. The 9–16D baselines are pinned paper-reported decimal values, not independently replayed here.

These certificates use the existing [Cohn–de Laat–Salmon continuum framework](https://arxiv.org/abs/2206.15373). Proof notes state the analytic hypotheses and normalization; exact rational witnesses and independent interval verifiers check the computational conditions over full domains. Historical numerical comparisons in package notes are pinned comparisons, not current best-known claims.

<!-- lattice-lower-1-96:start -->
## Lattice-only lower bounds in 1D–96D

Verified improvements over the named prior lattice comparisons. Densities are
occupied-volume fractions. Periodic packings that are not lattices are excluded.
[Full 1D–48D catalog](LATTICE_LOWER_BOUNDS_1_48.md) ·
[Full 49D–96D catalog](LATTICE_LOWER_BOUNDS_49_96.md)

| n | Prior lattice density / source | Our lattice density / construction | Increase |
|---:|---|---|---:|
| 29 | ≈2.78789874568e-5<br>[B29 lattice — Bacher (1996)](https://doi.org/10.1007/S002220050180) | **≥3.9426842166770e-5**<br>[A3 layers over Bacher’s 26D lattice](research/bacher26_layers_20261212/) | **+41.42%** |
| 30 | ≈1.44286438425e-5<br>[Q30 lattice — Quebbemann (1984)](https://doi.org/10.1112/S0025579300010731) | **≥2.1915353447830e-5**<br>[Quaternary-code lattice, exact center density `1`](research/quaternary_29_30_20261122/) | **51.89%** |
| 31 | ≈1.18377651859338e-5<br>[Q31 lattice — Quebbemann (1984), section of Q32](https://doi.org/10.1112/S0025579300010731) · [Nebe–Sloane catalog](https://www.math.rwth-aachen.de/homes/Gabriele.Nebe/LATTICES/density.html) | **≥1.38411060495194e-5**<br>[Parity-corrected Cheng–Sloane lattice, exact center density `sqrt(2)`](research/cheng_sloane_lattice31_20261125/) | **16.923303%** |
| 33 | ≈4.14068828964967e-6<br>[Q33 — Elkies, in Conway–Sloane (1999), p. xx](https://neilsloane.com/doc/splag.html) | **≥4.30349290013661e-6**<br>[Primitive D6/E7 lattice section; center density `4/sqrt(3)`](research/e7_d6_lattice34_20261125/) | **3.931825%** |
| 34 | ≈1.76697388915406e-6<br>[Q34 — Elkies, in Conway–Sloane (1999), p. xx](https://neilsloane.com/doc/splag.html) | **≥3.18082160059020e-6**<br>[Index-two D6/E7 lattice; center density `4`](research/e7_d6_lattice34_20261125/) | **80.015201%** |
| 35 | ≈9.46190415115372e-7<br>[B35 — Nebe–Sloane catalogue](https://www.math.rwth-aachen.de/homes/Gabriele.Nebe/LATTICES/density.html) | **≥1.54512247769657e-6**<br>[Nonradical D6/E7 lattice lift; center density `8/sqrt(3)`](research/e7_d6_nonradical_lift35_20261125/) | **63.30%** |
| 36 | ≈6.16146609469180e-7<br>[KP36 — Kschischang–Pasupathy (1992)](https://doi.org/10.1109/18.119683) | **≥1.11031619697710e-6**<br>[Hermitian E7 glue: order-four lift; center density `8`](research/e7_hermitian35_20261123/) | **80.20%** |
| 37 | ≈3.21356200759300e-7<br>[D37 — Conway–Sloane (1999), p. xxxvii](https://www.math.rwth-aachen.de/homes/Gabriele.Nebe/LATTICES/density.html) | **≥5.24772478359786e-7**<br>[Primitive 37D section of the coupled E7 lift; center density `16/sqrt(3)`](research/e7_37_section_20261123/) | **63.30%** |
| 38 | ≈2.17566730891289e-7<br>[Dorofeev–Sun–Wang (2026), Table 1](https://arxiv.org/html/2607.20359v4#S1.T1) | **≥2.8265134205979e-7**<br>[Triangular E7 lift, center density `64/(3*sqrt(3))`](research/e7_triangular38_20261212/) | **29.91%** |
| 49 | ≈4.12883717059e-9<br>[Thompson’s P48q x classical 1D lattice](research/lattice_lower_49_96_20261122/SOURCE_NOTES.md#dates-for-derived-comparators) (derived; 1971/1982 sources) | **≥7.15135575565e-9**<br>[P48q half-coset lift](research/covering_and_deep_cosets_20261115/DEEPER_PROOF.md) | **+73.20%** |
| 50 | ≈8.40815545965e-10<br>[Thompson’s P48q x classical 2D lattice](research/lattice_lower_49_96_20261122/SOURCE_NOTES.md#dates-for-derived-comparators) (derived; 1971/1982 sources) | **≥2.52244663789e-9**<br>[P48q deep plane with fitted vertical metric](research/adaptive_layers_20261115/results.json) | **+200.00%** |
| 51 | ≈1.79842551173e-10<br>[Thompson’s P48q x classical 3D lattice](research/lattice_lower_49_96_20261122/SOURCE_NOTES.md#dates-for-derived-comparators) (derived; 1971/1982 sources) | **≥9.34489307985e-10**<br>[P48n quaternionic extension](research/p48n_hurwitz_20261122/README.md) | **+419.61%** |
| 52 | ≈1.09497963768e-10<br>[Leterrier54, Corollary 1.4 / Blichfeldt section to 52D](https://doi.org/10.1007/s40993-022-00321-0) (derived; 2022 source) | **≥3.95931817049e-10**<br>[P48n quaternionic extension](research/p48n_hurwitz_20261122/README.md) | **+261.58%** |
| 53 | ≈1.25612580964e-10<br>[Leterrier54, Corollary 1.4 / Blichfeldt section to 53D](https://doi.org/10.1007/s40993-022-00321-0) (derived; 2022 source) | **≥2.34763816000e-10**<br>[Barnes–Wall section](research/bw64_layers_20261212/SECTIONS.md) | **+86.89%** |
| 54 | ≈1.46699394710e-10<br>[Leterrier54 (2022), Corollary 1.4](https://doi.org/10.1007/s40993-022-00321-0) | **≥1.59420329492e-10**<br>[Barnes–Wall section](research/bw64_layers_20261212/SECTIONS.md) | **+8.67%** |
| 55 | ≈7.40379206818e-11<br>[Repaired order-three Leterrier lamination](research/tilted55_20261116/PROOF.md#external-source-correction) (derived; 2024 source) | **≥1.07277422498e-10**<br>[Barnes–Wall section](research/bw64_layers_20261212/SECTIONS.md) | **+44.89%** |
| 56 | ≈5.35530073542e-11<br>[Shioda MW56](https://web.archive.org/web/20200209144320id_/http://www2.iag.uni-hannover.de/%7Eschuett/BookMWL17.pdf) | **≥7.15476765664e-11**<br>[MW64 parity section](research/mw64_parity_20261212/README.md) | **+33.60%** |
| 57 | ≈8.85119018167e-12<br>[Shioda MW56 x classical 1D lattice](https://web.archive.org/web/20200209144320id_/http://www2.iag.uni-hannover.de/%7Eschuett/BookMWL17.pdf) (derived; 1991/2019 sources) | **≥3.34470898293e-11**<br>[MW64 parity section](research/mw64_parity_20261212/README.md) | **+277.88%** |
| 58 | ≈4.47493552650e-12<br>[Classical Gamma72/Leech-block section](research/novel_routes_20261113/audits/verify_gamma72_leech_sections.py) (derived; 2010/2012 sources) | **≥1.78997421060e-11**<br>[MW64 parity section](research/mw64_parity_20261212/README.md) | **+300.00%** |
| 59 | ≈2.58516365378e-12<br>[Γ72 section normal to √2 κ13](research/covering_and_deep_cosets_20261115/PRIORITY.md) (derived; 2010/2012 sources) | **≥1.00746782870e-11**<br>[MW64 parity section](research/mw64_parity_20261212/README.md) | **+289.71%** |
| 60 | [1.66896497767e-12, 1.68057354713e-12]<br>[Elkies E60, reported by Vardy (1999), §4](https://doi.org/10.1090/S0002-9947-99-02169-8) | **≥6.49330817037e-12**<br>[MW64 norm-2 dual section](research/mw64_jet_parity_20261204/DUAL_NORM2.md) | **+286.37%** |
| 61 | [1.50881995002e-12, 1.51931462272e-12]<br>[Elkies E61, reported by Vardy (1999), §4](https://doi.org/10.1090/S0002-9947-99-02169-8) | **≥4.15088987460e-12**<br>[MW64 norm-2 dual section](research/mw64_jet_parity_20261204/DUAL_NORM2.md) | **+173.20%** |
| 62 | [1.44018435505e-12, 1.45020162943e-12]<br>[Elkies E62, reported by Vardy (1999), §4](https://doi.org/10.1090/S0002-9947-99-02169-8) | **≥3.03936986611e-12**<br>[MW64 norm-2 dual section](research/mw64_jet_parity_20261204/DUAL_NORM2.md) | **+109.58%** |
| 63 | [1.56659999939e-12, 1.57749656411e-12]<br>[Elkies E63, reported by Vardy (1999), §4](https://doi.org/10.1090/S0002-9947-99-02169-8) | **≥2.34183083200e-12**<br>[MW64 norm-2 dual section](research/mw64_jet_parity_20261204/DUAL_NORM2.md) | **+48.45%** |
| 64 | ≈1.32606329668e-12<br>[Nebe Ne64](https://www.math.rwth-aachen.de/~Gabriele.Nebe/LATTICES/CQ64b.html) | **≥2.06730267406e-12**<br>[MW64 jet-parity lattice](research/mw64_jet_parity_20261204/README.md) | **+55.89%** |
| 65 | ≈3.20137853771e-13<br>[Classical Gamma72/Leech-block section](research/novel_routes_20261113/audits/verify_gamma72_leech_sections.py) (derived; 2010/2012 sources) | **≥6.84483523057e-13**<br>[MW64 height-14 tilt section](research/mw64_height14_tilt_20261205/README.md) | **+113.80%** |
| 66 | ≈2.27252865205e-13<br>[Γ72 Leech-block section](research/novel_routes_20261113/audits/verify_gamma72_leech_sections.py) (derived; 2010/2012 sources) | **≥2.59717560235e-13**<br>[MW64 height-14 tilt lattice](research/mw64_height14_tilt_20261205/README.md) | **+14.28%** |
| 73 | ≈2.13231497472e-14<br>[Nebe Gamma72 x classical 1D lattice](https://arxiv.org/abs/1008.2862) (derived; 2010/2012 sources) | **≥4.26462994945e-14**<br>[Γ72 deep half-coset lift](research/gamma72_depth6_20261122/README.md) | **+100.00%** |
| 74 | ≈3.57517773793e-15<br>[Nebe Gamma72 x classical 2D lattice](https://arxiv.org/abs/1008.2862) (derived; 2010/2012 sources) | **≥1.43007109517e-14**<br>[Γ72 deep half-coset lift](research/gamma72_depth6_20261122/README.md) | **+300.00%** |
| 75 | ≈6.31575054665e-16<br>[Nebe Gamma72 x classical 3D lattice](https://arxiv.org/abs/1008.2862) (derived; 2010/2012 sources) | **≥5.05260043732e-15**<br>[Γ72 deep half-coset lift](research/gamma72_depth6_20261122/README.md) | **+700.00%** |
| 76 | ≈1.27986613975e-16<br>[Nebe Gamma72 x classical 4D lattice](https://arxiv.org/abs/1008.2862) (derived; 2010/2012 sources) | **≥2.04778582360e-15**<br>[Γ72 deep half-coset lift](research/gamma72_depth6_20261122/README.md) | **+1500.00%** |
| 77 | ≈1.03072807892e-16<br>[Bachoc–Nebe L80 section normal to 2A3](research/lattice_lower_49_96_20261122/SOURCE_NOTES.md#77d-bachocnebe-section) (derived; 1998 source) | **≥6.73268761846e-16**<br>[Half-root Γ72–D4 tilt](research/gamma72_root_tilt_20261122/README.md) | **+553.19%** |
| 78 | ≈9.52377596140e-17<br>[Bachoc--Nebe L80 bare section, normal rank 2](research/cross_dimension_lower_20261115/l80_results.json) (derived; 1998 source) | **≥2.53967358970e-16**<br>[Half-root Γ72–D4 tilt](research/gamma72_root_tilt_20261122/README.md) | **+166.66%** |
| 79 | ≈9.27474267490e-17<br>[Bachoc--Nebe L80 perpendicular to a minimum vector](https://www.math.rwth-aachen.de/~Gabriele.Nebe/papers/extremm22.pdf) (derived; 1998 source) | **≥1.10606606099e-16**<br>[MW80 primitive section normal to 162/41](research/lattice_lower_49_96_20261122/SOURCE_NOTES.md#79d-bare-mw80-section) | **+19.25%** |
| 81 | ≈1.59531159360e-17<br>[Shioda MW80 x classical 1D lattice](https://web.archive.org/web/20200209144320id_/http://www2.iag.uni-hannover.de/%7Eschuett/BookMWL17.pdf) (derived; 1991/2019 sources) | **≥3.11676686777e-17**<br>[Displaced MW80 layers](research/mw80_tilt_20261212/README.md) | **+95.37%** |
| 82 | ≈2.54181457849e-18<br>[Shioda MW80 x classical 2D lattice](https://web.archive.org/web/20200209144320id_/http://www2.iag.uni-hannover.de/%7Eschuett/BookMWL17.pdf) (derived; 1991/2019 sources) | **≥9.70200425175e-18**<br>[Displaced MW80 layers](research/mw80_tilt_20261212/README.md) | **+281.69%** |
| 83 | ≈5.44626155723e-19<br>[BCS88 section normal to √2 D5](research/bcs83_comparator_20261117/README.md) (derived; 1982 source) | **≥3.08087078338e-18**<br>[Bachoc–Nebe parity extension](research/packing83_85_deep_verified_20261117/README_DEEP.md) | **+465.68%** |
| 84 | ≈2.97020393266e-19<br>[BCS88 root-normal section (4 normals)](research/priority_resolution_20261115/CLASSICAL_SECTIONS.md) (derived; 1982 source) | **≥1.18808157306e-18**<br>[Bachoc–Nebe parity extension](research/packing83_85_deep_verified_20261117/README_DEEP.md) | **+300.00%** |
| 85 | ≈1.61034685155e-19<br>[BCS88 root-normal section (3 normals)](research/priority_resolution_20261115/CLASSICAL_SECTIONS.md) (derived; 1982 source) | **≥4.55474871517e-19**<br>[Bachoc–Nebe parity extension](research/packing83_85_deep_verified_20261117/README_DEEP.md) | **+182.84%** |
| 86 | ≈1.00229841948e-19<br>[BCS88 root-normal section (2 normals)](research/priority_resolution_20261115/CLASSICAL_SECTIONS.md) (derived; 1982 source) | **≥2.71056663602e-19**<br>[Primitive MW92 section](research/mw92_dual_20261212/README.md) | **+170.43%** |
| 87 | ≈6.57892648392e-20<br>[BCS88 root-normal section (1 normals)](research/priority_resolution_20261115/CLASSICAL_SECTIONS.md) (derived; 1982 source) | **≥2.11545542170e-19**<br>[Primitive MW92 section](research/mw92_dual_20261212/README.md) | **+221.55%** |
| 88 | ≈4.95809518917e-20<br>[Bos–Conway–Sloane BCS88 (1982)](https://neilsloane.com/doc/Me103.pdf) | **≥1.89561225099e-19**<br>[Primitive MW92 section](research/mw92_dual_20261212/README.md) | **+282.32%** |
| 89 | [5.33520442881e-20, 5.33661675466e-20]<br>[Guaranteed MW92 section via Rogers’ inequality](research/covering_and_deep_cosets_20261115/SECTIONS_PROOF.md) (derived; 1958/1991/2019 sources) | **≥1.53001125924e-19**<br>[Primitive MW92 section](research/mw92_dual_20261212/README.md) | **+186.70%** |
| 90 | [7.10853349171e-20, 7.10978166244e-20]<br>[Guaranteed MW92 section via Rogers’ inequality](research/covering_and_deep_cosets_20261115/SECTIONS_PROOF.md) (derived; 1958/1991/2019 sources) | **≥1.43364905437e-19**<br>[Primitive MW92 kernel section](research/lattice_lower_49_96_20261122/SOURCE_NOTES.md#8691d-mw92-bare-kernels) | **+101.64%** |
| 91 | [9.59862180378e-20, 9.59946031324e-20]<br>[Guaranteed MW92 section via Rogers’ inequality](research/covering_and_deep_cosets_20261115/SECTIONS_PROOF.md) (derived; 1958/1991/2019 sources) | **≥1.28046110298e-19**<br>[Primitive MW92 kernel section](research/lattice_lower_49_96_20261122/SOURCE_NOTES.md#8691d-mw92-bare-kernels) | **+33.38%** |
| 93 | ≈1.70235478236e-20<br>[Shioda MW92 x classical 1D lattice](https://web.archive.org/web/20200209144320id_/http://www2.iag.uni-hannover.de/%7Eschuett/BookMWL17.pdf) (derived; 1991/2019 sources) | **≥3.40470956472e-20**<br>[Explicit MW92 cyclic-phase lattice](research/mw92_cyclic_93_96_20261128/README.md) | **+100.00%** |
| 94 | ≈2.53431409158e-21<br>[Shioda MW92 x classical 2D lattice](https://web.archive.org/web/20200209144320id_/http://www2.iag.uni-hannover.de/%7Eschuett/BookMWL17.pdf) (derived; 1991/2019 sources) | **≥1.01372563663e-20**<br>[Explicit MW92 cyclic-phase lattice](research/mw92_cyclic_93_96_20261128/README.md) | **+300.00%** |
| 95 | ≈3.98071737750e-22<br>[Shioda MW92 x classical 3D lattice](https://web.archive.org/web/20200209144320id_/http://www2.iag.uni-hannover.de/%7Eschuett/BookMWL17.pdf) (derived; 1991/2019 sources) | **≥3.18457390200e-21**<br>[Explicit MW92 cyclic-phase lattice](research/mw92_cyclic_93_96_20261128/README.md) | **+700.00%** |
| 96 | ≈2.79502329482e-22<br>[BCS96, Table 1 (1982)](https://neilsloane.com/doc/Me103.pdf) | **≥1.14918432202e-21**<br>[Explicit MW92 cyclic-phase lattice](research/mw92_cyclic_93_96_20261128/README.md) | **+311.15%** |

The 29D A3 lift improves the preceding quaternary lattice by 15.47%. The
unrestricted 29D packing has center density 1. The 30D lattice matches the
unrestricted bound. The 34–37D E7 rows improve both pinned tables. The 36D
gain is measured against the preceding Cohn-listed metric-deformation lattice.
The 38D triangular lift improves the [previous lattice](research/e7_lattice38_20261123/) and the [periodic packing](research/e7_periodic38_20261123/) by 8.87%. The 37D section uses the previous lattice.
From 49D onward, the gains are rounded down and use the upper end of a prior
comparison interval where applicable. Years in derived rows date the cited
sources, not publication of the derived bound. The catalogs include ties, source
notes and exact center densities. The comparisons do not establish global
optimality or exhaustive historical priority.
<!-- lattice-lower-1-96:end -->

<!-- lattice-upper-20261116:start -->
## Lattice-only upper bounds

The current register gives certified upper bounds in **9–48D** and compares them with Zubrilina’s **13–48D** repository and our prior registry. The latest high-dimensional bounds jointly optimize the Fourier test and the interactions of short vectors in each lattice plane. The [48D signed weighted-plane follow-up](verifications/lattice/signed_plane_schur_48_20261130/) improves the preceding 48D lattice certificate by 0.009214%. In 13D a determinant-denominator bound gives a strict improvement of about 8.03 × 10⁻⁶³⁶% over the exact Mordell value. In 25D, 31D and 32D the Fourier test also bounds how many short vectors can occupy selected squared-length intervals. [Short-vector count certificates](verifications/lattice/poisson_anchor_windows_20261122/) · [Joint certificate and replay](verifications/lattice/joint_fourier_plane_20261122/) · [13D proof](verifications/lattice/perfect_determinant_13/) · [Full comparison](LATTICE_RESULTS.md#current-lattice-upper-bounds-in-dimensions-948) · [Machine-readable bounds](LATTICE_UPPER_BOUNDS_9_48.json)

| Dimension | Current lattice density upper | Below Zubrilina’s 13–48D bound |
|---:|---:|---:|
| 14 | **0.033996852420018639356** | 0.00008% |
| 15 | **0.025163909222702077102** | 0.000026% |
| 16 | **0.017231432341539144664** | 2.89e−10% |
| 19 | **0.0076312827957442716237** | 8.3193e−12% |
| 23 | **0.0025265652019047523943** | 1.9131e−12% |
| 25 | **0.0012865460837431921899** | 0.00093% |
| 31 | **0.00013541049750198333762** | 0.01411% |
| 32 | **0.000095866360403730692796** | 0.010993% |
| 36 | **0.000027145852648811524495** | 0.000109% |
| 37 | **0.00001817642454038903306** | 0.378933% |
| 38 | **0.00001229554573503757040** | 0.383695% |
| 39 | **0.00000845291367154137428** | 0.282223% |
| 42 | **0.00000346603735498588186** | 0.18193% |
| 48 | **0.00000034507530298811410697** | 0.066706% |

The exact comparison gives **35 smaller upper bounds** and **one tie**, the exact 24D optimum, across the 36 benchmark dimensions. The largest reduction is **0.383695% in 38D**. [Pinned benchmark](https://github.com/AstroNinja389/sphere-packings/blob/7b63ee2094b7489aea3da83349c547c8da4cb388/proofs/COMPARISON.md) · [Historical project registry](LATTICE_RESULTS.md#historical-project-registry)
<!-- lattice-upper-20261116:end -->

## Recent updates

**29 November, 87D:** a [six-translate MW92 projection](research/mw92_87d_six_bank_20261129/README.md) gives occupied density at least **2.807304451015927e-19**, **7.022338%** above the previous verified unrestricted bound. The packing is periodic and nonlattice; the lattice-only table is unchanged.

**29 November (Moscow):** three [depth-8 MW56 lattice extensions](research/mw56_depth8_split_20261128/README.md) improve the previous unrestricted lower bounds by **22.47% (57D)**, **50% (58D)**, and **40.81% (59D)**. The new packings are lattices and also improve the lattice-only bounds.

**27 November:** [Strict 11D improvement over P11a](#packing-11d).
**24 November:** a [twelve-color periodic MW92 packing](research/mw92_96_periodic12_20261124/) improves the **96D** occupied density lower bound to **≥6.367774598225213e-22**, up **1.8708%** from the preceding repository bound. The lattice-only lower bound is unchanged.

**22 November:** a [quaternary-code lattice and its section](research/quaternary_29_30_20261122/) matched the then-listed unrestricted lower bounds in **29D** and **30D**, improving the immediately preceding lattice bounds by **1.55%** and **28.09%**, respectively.

**22 November:** shifted Bacher lattices improve the catalogued **29D and 30D lattice-only density lower bounds by 20.60% and 18.58%**, respectively. The unrestricted B29* and T30 bounds are unchanged. [Exact construction and replay](research/bacher_slip_29_30_20261122/).
**22 November:** the summary table now reflects the already verified **82D density lower bound of 9.17033181889404e-18**, 7.0436% above the stale mixed-depth entry. The [principal-section proof](research/l80_a2_section_20261122/) is a simpler alternative to the [earlier all-deep binary-plane proof](research/packing83_85_deep_verified_20261117/README.md), not a new density record.

**22 November:** explicit lattices based on Nebe’s Γ72 improve the previous lower bounds in **73–77D** by **9.5445%, 20%, 31.4534%, 44% and 33.3180%**, respectively. The same construction gives a new 78D lattice lower bound of **1.39319236921112e-16**. [Construction and exact replay](research/gamma72_leech_layers_20261122/).

**22 November:** explicit minimum-6 lattices improve the preceding **51–53D** lower bounds by **17.2603%**, **37.5%** and **11.0281%**, respectively. A nine-translate periodic packing improves **96D** by **2.2869%**. New lattice existence bounds cover **93–96D**. [51–53D proof](research/p48n_hurwitz_20261122/) · [93–96D proofs](research/mw92_extensions_20261122/) · [Complete 1–96D lower-bound table](LOWER_BOUNDS_1_96.md).

**18 November:** seven independently verified unrestricted upper-bound improvements in **17–23D**, reducing the previous repository upper bounds by **0.319–1.498%**. [Exact before/after values and verification scope](CHANGES_20261118.md).

<details>
<summary><strong>Week of 16 November 2026</strong> · stronger upper bounds and new packing constructions</summary>

**17 November:** unrestricted 49–54D certificates were followed by stronger compact-kernel refinements, while three-feature kernels and dimensional transfers tightened lattice-only bounds. Packing work added advances in 57–58D, 81–90D and 94–95D; explicit constructions and existence results remain distinguished in their tables. [Chronological release notes and exact comparisons](CHANGES_20261117.md).

Latest verified values from this week:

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

## Reproduce

For the upper-bound suite, Python 3.12 or newer and a C++20 compiler are required by the pinned 4D proof. Install dependencies and run:

    python -m pip install -r requirements.txt
    python run_all.py

Never disable assertions (`python -O`). No optimization solver or network is needed after dependency installation. The 48D compact triangle replay may take several minutes. Logs record the original audits; fresh replay is recommended. No GitHub Actions workflow is installed.

For the latest 34–37D lower bounds, run `python research/e7_hermitian35_20261123/verify.py` and `python research/e7_hermitian35_20261123/basis.py`. The separate historical 36D lower-bound replay is `python constructions/dim36/verify_all.py`; it requires SymPy and a C++17 compiler and performs the complete minimum enumeration. It is not silently included in the historical upper-bound suite.

The [51–53D lattice certificate](research/p48n_hurwitz_20261122/#replay) includes a full replay of its coset exclusions. The [93–96D proofs](research/mw92_extensions_20261122/#replay) and the [1–96D table](LOWER_BOUNDS_1_96.md) can be checked with the Python standard library.

## Layout

- [verifications/](verifications/): unrestricted and lattice-only upper-bound certificates, with package-specific proofs and replay instructions.
- [RESULTS.json](RESULTS.json) and [LATTICE_RESULTS.json](LATTICE_RESULTS.json): separate machine-readable registries. [Additional high-dimensional releases](NUMERICAL_BENCHMARKS49_96.md#certified-results-compared-with-these-numerical-benchmarks) link their self-contained certificates.
- [constructions/](constructions/) and [research/](research/): packing constructions, source audits and experiments. A research directory alone is not a verified result; consult its stated status and proof.
- [Root replay suite](run_all.py) and [lattice replay suite](verifications/lattice/replay.py): separate entry points. Later releases may have their own runners; follow each package’s README rather than assuming the root suite covers everything.
- [Release history](RELEASE_NOTES_20261117.md): chronology, superseded witnesses and detailed audit notes.

The referenced continuum theorem and standard positive-definite Gegenbauer addition theorem are mathematical inputs, not independently formalized theorems in this repository.

[Origin-coordinate](verifications/origin_slack/) and [cyclic-origin refinements](verifications/cyclic_origin_slack/) remain available as earlier proof stages. Use the registries and current release links for the latest certificates.

## Research tools

The [research index](research/README.md) separates registered certificates,
historical results and unsuccessful searches. The [16 November branch
reconciliation](research/branch_integration_20261116/README.md) records where
the three research branches were incorporated and which results were superseded.

- [Dimension-generic annular three-point search](research/annular_three_point/): global-positivity SDP discovery, exact export and full-domain checks. The degree-31 18D witness is now registered after independent audit. Degree-23 17D/18D and degree-31 17D certificates are weaker than published bounds; 22D/23D candidates are rejected. All earlier experiments remain preserved.
- [Origin-coordinate slack research](research/origin_slack/): exact Schur-complement postprocessing and independent 5D audit. This preserves the initial research snapshot; the subsequent fully replayed refinements are registered in [verifications/origin_slack](verifications/origin_slack/).

Research dependencies are separate from the verification-only root requirements. See each package for reproducibility commands, tested versions, scope and checksums.

The newly audited [18D certificate](verifications/dim18/) proves density <0.013408931, improving the pinned published upper by 0.566611%. It uses the continuum theorem without external neighbor-count bounds. Comparison freshness and worldwide-priority caveats remain in force.

The [17D solid-harmonic cyclic certificate](verifications/dim17/) proves density <0.018335552. Its proof uses an explicit cyclic generalization and periodic PSD summation, not the individual-sign hypothesis of the printed Theorem 1.1. The [search code and rejected experiments](research/solid_cyclic/) are retained separately.

The [18D cyclic refinement](verifications/dim18/refinement_cyclic/) strengthens the earlier bound to <0.013284728. Both cyclic packages retain explicit summation proofs and independent exact-domain audits; earlier witnesses remain available.

The [19D cyclic refinement](verifications/dim19/refinement_cyclic/) proves density <0.009557491 and the [20D cyclic refinement](verifications/dim20/refinement_cyclic/) proves <0.006977702. Both use the explicitly proved cyclic generalization and independently reconstructed exact-domain checks. All older witnesses and Schur certificates remain replayable.

The current 17D bound <0.018204096 uses a [mixed-Gaussian repaired cyclic witness and separate saturation](verifications/dim17/refinement_repaired/). The [common cyclic origin saturation](verifications/cyclic_origin_slack/) sharpens 18D, 19D and 20D to <0.013224473, <0.009521000 and <0.006936042. All prior witnesses remain preserved and replayed. See [methods and experiments](METHODS_AND_EXPERIMENTS.md) for the systematic distinction between valid proof transformations and unverified search directions.

The [47D restriction and origin-Gram certificate](verifications/dim47/) gives <6.16879891e-7 by transferring the fully replayed 48D witness. The pinned upper decreases 4.96%, and the additive gap to the cited 2025 antipode construction decreases 5.14%. The proof and independent verifier explicitly preserve the cyclic theorem and Fourier restriction hypotheses.

The [6D count-enhanced certificate](verifications/dim6/) gives <0.410189987, using externally published near-neighbor bounds. The [45D](verifications/dim45/) and [46D](verifications/dim46/) exact radial/angular certificates give <1.311423575e-6 and <9.14882847e-7. All new proof chains and preserved historical packages are included in the aggregate replay.

The [portable 6D discovery/export package](research/dim6_discovery/) reproduces the successful bounded warm-start search and exports its frozen candidate for full exact verification.

The [improved 6D certificate](verifications/dim6/refinement_mixture99/) strengthens the earlier result to <0.409135399, closing 3.09% of the pinned additive gap. Its physical and Fourier signs hold without Gaussian repair; the same published neighbor-count dependencies remain. The earlier 6D proof is preserved.

The [6D refinement discovery package](research/dim6_refinement_discovery/) reconstructs the frozen 99/100 source exactly from preserved checkpoints and exports it for full verification.

The [44D Gaussian cyclic certificate](verifications/dim44/) gives <1.842868599e-6, about 3.10% below the pinned upper. The [small 6D follow-on](verifications/dim6/refinement_patch5/) gives <0.409128533, with no Gaussian repair and unchanged external count dependencies.

The [7D count-enhanced certificate](verifications/dim7/) gives <0.320584772, closing 2.05% of the pinned additive gap to E7. Its external near-neighbor count inputs are cited explicitly.

The [guarded 5D refinement](verifications/dim5/refinement_guarded/) gives <0.510129239; its unguarded checkpoint is invalid. The [22D tetrahedral aggregate research](research/tetrahedral_aggregate/) proves stronger auxiliary edge/triangle inequalities but makes no density-record claim.

Portable exact-source reconstruction and export companions are available for [guarded 5D](research/dim5_guarded_discovery/), [7D](research/dim7_discovery/) and the [small 6D follow-on](research/dim6_patch5_discovery/). Numerical checkpoints remain distinct from certified witnesses.

The [5D long-edge lens extension](verifications/dim5/refinement_lens/) gives <0.509996147, closing 4.83% of the pinned additive gap. It uses newly audited long-edge PSD accounting, not the old pointwise far-sign condition. Earlier proof packages remain preserved.

The [stronger 5D spherical-lens follow-on](verifications/dim5/refinement_spherical_lens/) gives <0.509953498, closing 4.92% of the pinned additive gap. Its exact transverse spherical-cap proofs and new tail budgets are replayed; the centroid-only version remains available. Portable search/export companions are included for [centroid](research/dim5_lens_discovery/) and [spherical](research/dim5_spherical_lens_discovery/) lenses.

The [22D](verifications/dim22/), [23D](verifications/dim23/), [26D](verifications/dim26/) and [27D](verifications/dim27/) Gaussian cyclic certificates have fresh primary and independent proof replays. [Release checks](research/gaussian_22_27_release/) distinguish those from reused historical audits. Portable discovery and exact export are included for [22/23](research/gaussian22_23_discovery/), [26](research/dim26_gaussian_discovery/) and [27](research/dim27_gaussian_discovery/).

The remaining [29D](verifications/dim29/), [30D](verifications/dim30/), [31D](verifications/dim31/), [33D](verifications/dim33/), [35D](verifications/dim35/) and [37D](verifications/dim37/) entries complete the Gaussian cyclic certificates in dimensions 25–40. Their [release checks](research/gaussian_remaining_release/) distinguish fresh primary/export replays, complete independent audits and reused unchanged historical proofs.

The [21D Gaussian cyclic refinement](verifications/dim21/refinement_gaussian/) proves density<0.004985977000, retaining all earlier21D proofs. Its [release evidence](research/gaussian21_release/) distinguishes fresh proof checks from unchanged historical audits.

The [21D discovery companion](research/dim21_gaussian_discovery/) includes the original seven-solve search history, exact inputs and deterministic export replay; numerical checkpoints are not proof certificates.

The [46D](verifications/dim46/refinement_angular/) and [47D](verifications/dim47/refinement_angular/) angular refinements lower the origin cost with rebuilt target-dimensional angular kernels and unchanged radial witnesses. Earlier proofs are preserved; [release checks](research/angular_border_release/) document fresh new and historical46/47 replays and reuse of other unchanged audits.

The subsequent [46D](verifications/dim46/refinement_joint/) and [47D](verifications/dim47/refinement_joint/) joint refits reoptimize the radial Fourier pair for the rebuilt angular kernel, improving both bounds further. [Release evidence](research/angular_radial_refit_release/) includes fresh primary/independent replays, exact export checks and explicit historical-check scope.

## Citation

If you use these bounds, packing constructions, or verification packages, please cite:

Alexey Kravatskiy. (2026). *Sphere-packing density: lower and upper bounds for unrestricted and lattice packings*. https://github.com/alexlegeartis/SpherePackings

[CITATION.cff](CITATION.cff) supplies GitHub's citation metadata; [CITATION.bib](CITATION.bib) provides BibTeX. For a reproducible reference to particular results, also record the commit used.


## AI-assisted development

The constructions, the verification code and the write-ups in this repository were developed by the author working with Claude Code (Anthropic), ChatGPT Pro (GPT 6), and Astra & Sol 6.1 in Codex.

