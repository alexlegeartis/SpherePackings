# Sphere-packing density bounds and constructions

This repository collects sphere packings, density bounds and reproducible proofs. A **lower bound** comes from a packing or an existence proof. An **upper bound** limits every packing in the stated class. Unrestricted packings include lattices.

| Packing class | Lower bounds and constructions | Upper bounds and proofs |
| --- | --- | --- |
| Unrestricted | [1–96D catalog](LOWER_BOUNDS_1_96.md) · [Project gains](#general-lower-bounds) | [4–7, 9–23 and 25–48D](#general-upper-bounds) · [49–96D certificates](research/two_shells_20261225/BOUNDS.md#4958d-compared-with-earlier-certificates) |
| Lattice only | [1–48D](LATTICE_LOWER_BOUNDS_1_48.md) · [49–96D](LATTICE_LOWER_BOUNDS_49_96.md) · [Project gains](#lattice-only-lower-bounds) | [9–48D catalog](LATTICE_RESULTS.md) · [Benchmark comparison](#lattice-only-upper-bounds) |

[Recent updates](#recent-updates) · [Reproduce](#reproduce) · [History](HISTORY.md) · [Research index](research/README.md) · [Citation](#citation)

## Comparison with Cohn’s tables

On **25 December 2026**, [Henry Cohn’s tables](https://cohn.mit.edu/sphere-packing/) credited this repository in the following dimensions. Both tables end at 48D.

| Packing class | Lower bounds | Upper bounds |
| --- | --- | --- |
| Unrestricted | **9** dimensions · 14, 29, 31, 33–38 | None |
| Lattice only | **9** dimensions · 29–31, 33–38 | **34** dimensions · 14–23, 25–48 |

Cohn now lists the exact unrestricted density **π²/16 in 4D** and [Kummer’s denser packing in 26D](https://doi.org/10.5281/zenodo.25582915).

The [latest project bounds](research/contact_layers_20261225/BOUNDS.md) are below the listed unrestricted upper bounds in **all 42 dimensions through 48D without a listed exact answer**. The snapshot predates these proofs. The attribution counts above refer to the snapshot. The comparisons below use its published decimal endpoints.

[Side-by-side comparison and sources](research/cohn_listing_20261225/) · [Dated data](research/cohn_listing_20261225/snapshot.json) · [MIT archive](https://dspace.mit.edu/handle/1721.1/153311)

## Recent updates

| Date in 2026 | Dimensions | Result |
| --- | --- | --- |
| 25 Dec | 5–7, 9–23, 25–48 | [42 unrestricted upper bounds](research/contact_layers_20261225/BOUNDS.md). The largest decrease against the listing is **0.424488% in 34D**. |
| 25 Dec | 37 | [Nine nested neighbor counts](research/nested_counts_37_20261225/) reduce the unrestricted upper bound to **<0.000020584246696046**, **0.343920%** below the value in Cohn’s table. |
| 25 Dec | 10–15, 17–23, 25–50, 52–96 | [84 unrestricted upper bounds](research/two_shells_20261225/BOUNDS.md). In 55D the bound falls by **8.81%** to **<3.3132940774938e-8**. |
| 14 Dec | 4–7 | Refined unrestricted upper bounds using [Voronoi flags in 4D and 5D](research/d4-d5-coupled-flag-exterior-20261214/), [coupled hinges in 6D](research/d6-coupled-hinge-exterior-20261214/) and [sliced flags in 7D](research/d7-sliced-flag-exterior-20261214/). |
| 12 Dec | 9–23, 25–48 | [Compact cyclic profiles](research/compact_profiles_20261212/) lowered 37 of Kremer’s bounds and two earlier project bounds. |
| 12 Dec | 29, 38 | [A3 layers](research/bacher26_layers_20261212/) raised the 29D lattice center density to √(2/3). A [triangular lift](research/e7_triangular38_20261212/) raised both 38D lower bounds by 8.87%. |
| 12 Dec | 53–59 | [Barnes–Wall sections](research/bw64_layers_20261212/SECTIONS.md) and [MW64 parity sections](research/mw64_parity_20261212/) improved both lower bounds, with a 75% gain in 58D. |
| 12 Dec | 66–67 | [Barnes–Wall layers](research/bw64_layers_20261212/) improved unrestricted packings by 15.47% in 66D and 6.40% in 67D. |
| 12 Dec | 81–82, 86–89 | [MW80 layers](research/mw80_tilt_20261212/) improved both classes. [MW92 sections and projections](research/mw92_dual_20261212/) improved four lattice bounds and three unrestricted bounds. |

[Full chronology, intermediate results and limits of the methods](HISTORY.md)

## Reading the tables

Densities are fractions of occupied volume unless labeled **center density**. Multiply center density by the volume of the unit ball to get occupied density. Each percentage compares with the source in its own row. A *derived* value follows from published inputs. The [comparison notes](COMPARISONS.md) explain the calculations.

<a id="packing-constructions-lower-bounds"></a>

## General lower bounds

The [1–96D catalog](LOWER_BOUNDS_1_96.md) includes published bounds and project constructions. In 11D, [Cohn’s alternating slabs](https://cohn.mit.edu/sphere-packing/#9) improved on our earlier construction.

<a id="packing-11d"></a>

<details>
<summary>Project constructions and gains over historical lower bounds</summary>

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

</details>

<a id="registered-results"></a>

## General upper bounds

[All 42 strict bounds and both comparisons](research/contact_layers_20261225/BOUNDS.md) · [Voronoi proof in 5–7D](research/vertex_transfer_20261225/) · [Angular kernels and contact counts in 9–48D](research/contact_layers_20261225/)

The 5–7D proof groups flags at a shared Voronoi vertex. It uses Li’s cropped-cell bounds in 5D and 6D and janahesse580’s 7D estimates. The 9D calculation uses a published average neighbour bound. The other rows have self-contained certificate replay in this repository. These are proposed improvements awaiting independent review.

In **34D** two near-contact counts give **<0.000062550261041083**. In **37D** a tenth count lowers the bound to **<0.000020583889674533**. The [earlier dual certificate](research/nested_counts_37_20261225/dual.py) applies to the nine-count program only.

[Original 84 bounds](research/two_shells_20261225/BOUNDS.md) · [Two-shell proof](research/two_shells_20261225/PROOF.md) · [Verification instructions](research/two_shells_20261225/#replay)

| Dimensions | Result on 25 December | Comparison |
| --- | --- | --- |
| 5–7, 9–23, 25–48 | 42 improvements, median **0.062544%** and maximum **0.424488%** in 34D | [Cohn’s published table](research/cohn_listing_20261225/) |
| 49–58 | 9 improvements, maximum **8.807348%** in 55D. The [51D certificate](verifications/general51_jointp6_20261117/) remains stronger. | [Earlier project certificates](NUMERICAL_BENCHMARKS49_96.md#certified-results-compared-with-these-numerical-benchmarks) |
| 59–96 | 38 certified bounds **9.22–16.26%** below the numerical values | [Numerical benchmarks from 2020](NUMERICAL_BENCHMARKS49_96.md), with no prior certificate implied |

<details>
<summary>Earlier 4–7D, 9–23D and 25–48D certificates and historical gains</summary>

This table preserves the December 14 refinements in 4–7D and the [December 12 compact profiles](research/compact_profiles_20261212/) in 9–23D and 25–48D. See the [original registry](RESULTS.md) for the earlier 4–7D values.

**L** and **U** are the lower and upper bounds used for each historical comparison. **N** is our upper bound. The upper decrease is (U − N)/U and the gap decrease is (U − N)/(U − L). See [sources and conventions](COMPARISONS.md#table-comparison-methods-and-sources).

| Dimension / lower L | Recorded upper U / source | Our upper N / method | Upper decrease | Gap decrease |
|---|---|---|---:|---:|
| 4<br>**L:** [≈0.61685](https://cohn.mit.edu/sphere-packing/) | 0.627861660809877<br>[Kevin Li, pinned full bound](https://github.com/Felpix-Studios/sphere-packing/blob/c575eb63575aa1634cbf98afc3a47627136a9fce/preprints/D4/README.md) | <0.627821923471<br>[Full Voronoi flag exterior](research/d4-d5-coupled-flag-exterior-20261214/) | 0.006329% | 0.360866% |
| 5<br>**L:** [≈0.46526](https://cohn.mit.edu/sphere-packing/) | 0.5044372990232062<br>[Kevin Li, 30 November comparison](COMPARISONS.md#november-2026) | <0.504437298991825<br>[Coupled Voronoi hinge transfer](research/d4-d5-coupled-flag-exterior-20261214/) | <0.000001% | <0.000004% |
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

The 4–7D proofs use Li’s cropped-cell bounds. The [9D certificate](research/compact_profiles_20261212/PROOF.md) uses a published average neighbor count. The 16D replay checks its spherical count locally. See the [continuum framework](https://arxiv.org/abs/2206.15373) and each package’s assumptions.

</details>

## Lattice-only lower bounds

The [1–48D](LATTICE_LOWER_BOUNDS_1_48.md) and [49–96D](LATTICE_LOWER_BOUNDS_49_96.md) catalogs give exact center densities. In 29D the unrestricted packing has center density 1, above the lattice value √(2/3). In 38D one lattice achieves both lower bounds.

<details>
<summary>Lattice improvements by dimension and construction</summary>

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

</details>

<!-- lattice-upper-20261116:start -->
## Lattice-only upper bounds

Across Zubrilina’s 36 benchmark dimensions, the [9–48D register](LATTICE_RESULTS.md) gives **35 smaller upper bounds** and a tie at the exact 24D optimum. The largest reduction is **0.383695% in 38D**.

<details>
<summary>Selected lattice bounds and reductions against Zubrilina</summary>

| Dimension | Project upper bound | Below Zubrilina’s 13–48D bound |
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

[Pinned benchmark](https://github.com/AstroNinja389/sphere-packings/blob/7b63ee2094b7489aea3da83349c547c8da4cb388/proofs/COMPARISON.md) · [All 40 rows](LATTICE_UPPER_BOUNDS_9_48.json) · [Earlier project registry](LATTICE_RESULTS.json)

</details>
<!-- lattice-upper-20261116:end -->

## Reproduce

Run these checks from the repository root with Python 3.12 or newer and assertions enabled. They check table arithmetic and consistency.

```sh
python comparison.py
python research/lower_bounds_1_96_20261122/verify_table.py
python research/lattice_lower_bounds_1_48_20261122/verify_table.py
python research/lattice_lower_49_96_20261122/verify_catalog.py
```

For the registered unrestricted upper-bound proofs, install the pinned dependencies and provide a C++20 compiler for the 4D proof.

```sh
python -m pip install -r requirements.txt
python run_all.py
```

For the [42 current bounds](research/contact_layers_20261225/), use Python with assertions enabled, python-flint 0.9.0 and a C11 compiler.

```sh
python research/vertex_transfer_20261225/verify.py
python research/contact_layers_20261225/verify.py --jobs 4
python research/contact_layers_20261225/catalog.py
```

For the [earlier 37D refinement](research/nested_counts_37_20261225/), run `python research/nested_counts_37_20261225/verify.py --jobs 3` and `python research/nested_counts_37_20261225/dual.py`. The [distance obstruction](research/nested_counts_37_20261225/geometry.py) has a separate replay.

Run the [original 25 December certificates](research/two_shells_20261225/) separately with `python research/two_shells_20261225/verify.py --jobs 4`.

The [root suite](run_all.py) covers the registered unrestricted certificates. The [lattice replay](verifications/lattice/replay.py), individual packing constructions and later refinements have separate instructions. Follow the proof link for the result you want to check. The external comparisons use published values.

## Layout

| Resource | Contents |
| --- | --- |
| [Constructions](constructions/) · [Research index](research/README.md) | Packing witnesses, search code, source reviews and unsuccessful approaches |
| [Verifications](verifications/) · [Methods](METHODS_AND_EXPERIMENTS.md) | Proof packages, dependencies and replay instructions |
| [9–48D bounds](research/contact_layers_20261225/results.json) · [Two-shell bounds through 96D](research/two_shells_20261225/results.json) · [Unrestricted registry](RESULTS.json) · [Lattice bounds](LATTICE_UPPER_BOUNDS_9_48.json) | Machine-readable upper bounds with their own release dates |
| [History](HISTORY.md) · [Earlier release notes](RELEASE_NOTES_20261117.md) | Previous bounds, intermediate proofs and audit notes |

<a id="research-tools"></a>

## Citation

Alexey Kravatskiy (2026). *Sphere-packing density: lower and upper bounds for unrestricted and lattice packings*. [GitHub](https://github.com/alexlegeartis/SpherePackings).

[CITATION.cff](CITATION.cff) · [BibTeX](CITATION.bib). Include the commit for the result you use.

## AI-assisted development

The constructions, the verification code and the write-ups in this repository were developed by the author working with Claude Code (Anthropic), ChatGPT Pro (GPT 6), and Astra & Sol 6.1 in Codex.
