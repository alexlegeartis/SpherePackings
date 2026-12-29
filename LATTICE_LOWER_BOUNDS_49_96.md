# Lattice-only sphere-packing lower bounds, 49D–96D

This catalog separates lattice packings from the [unrestricted 1–96D table](LOWER_BOUNDS_1_96.md).
Each row compares a prior published lattice or an explicitly named derived lattice with
the best verified repository lattice found in this review. A section lattice may be
included even when adding extra translates yields a denser **nonlattice** packing;
only the lattice period counts here. Lattice existence proofs are marked as such.

The center density is δ = (m/4)^(n/2) / sqrt(det G), where m is a proved lower
bound on squared minimum and G is a lattice Gram. Ordinary density is Vₙ δ.
Numerical columns are downward-rounded lower bounds. Gains are rounded down and use
the upper end of a cited rounding interval when supplied; a dash means no
verified increase is claimed. Prior values are the strongest comparisons found
in the cited source audit, not a claim of exhaustive historical priority.
Years in derived rows date the cited inputs, not publication of the derived bound.

| Dim. | Prior lattice center density ≥ | Repository lattice center density ≥ | Gain over prior | Current occupied density ≥ |
|---:|---|---|---:|---:|
| 49 | 8.41705609801e+3 · [Thompson’s P48q x classical 1D lattice](research/lattice_lower_49_96_20261122/SOURCE_NOTES.md#dates-for-derived-comparators) (derived; 1971/1982 sources) | 1.45787688119e+4 · [P48q half-coset lift](research/covering_and_deep_cosets_20261115/DEEPER_PROOF.md) | +73.20% | 7.15135575565e-9 |
| 50 | 4.85958960397e+3 · [Thompson’s P48q x classical 2D lattice](research/lattice_lower_49_96_20261122/SOURCE_NOTES.md#dates-for-derived-comparators) (derived; 1971/1982 sources) | 1.45787688119e+4 · [P48q deep plane with fitted vertical metric](research/adaptive_layers_20261115/results.json) | +200.00% | 2.52244663789e-9 |
| 51 | 2.97587872226e+3 · [Thompson’s P48q x classical 3D lattice](research/lattice_lower_49_96_20261122/SOURCE_NOTES.md#dates-for-derived-comparators) (derived; 1971/1982 sources) | 1.54631194323e+4 · [P48n quaternionic extension](research/p48n_hurwitz_20261122/README.md) | +419.61% | 9.34489307985e-10 |
| 52 | 5.23755238637e+3 · [Leterrier54, Corollary 1.4 / Blichfeldt section to 52D](https://doi.org/10.1007/s40993-022-00321-0) (derived; 2022 source) | 1.89383762205e+4 · [P48n quaternionic extension](research/p48n_hurwitz_20261122/README.md) | +261.58% | 3.95931817049e-10 |
| 53 | 1.75328256422e+4 · [Leterrier54, Corollary 1.4 / Blichfeldt section to 53D](https://doi.org/10.1007/s40993-022-00321-0) (derived; 2022 source) | 3.27680000000e+4 · [Barnes–Wall section](research/bw64_layers_20261212/SECTIONS.md) | +86.89% | 2.34763816000e-10 |
| 54 | 6.03065591597e+4 · [Leterrier54 (2022), Corollary 1.4](https://doi.org/10.1007/s40993-022-00321-0) | 6.55360000000e+4 · [Barnes–Wall section](research/bw64_layers_20261212/SECTIONS.md) | +8.67% | 1.59420329492e-10 |
| 55 | 9.04598387395e+4 · [Repaired order-three Leterrier lamination](research/tilted55_20261116/PROOF.md#external-source-correction) (derived; 2024 source) | 1.31072000000e+5 · [Barnes–Wall section](research/bw64_layers_20261212/SECTIONS.md) | +44.89% | 1.07277422498e-10 |
| 56 | 1.96213213811e+5 · [Shioda MW56](https://web.archive.org/web/20200209144320id_/http://www2.iag.uni-hannover.de/%7Eschuett/BookMWL17.pdf) | 2.62144000000e+5 · [MW64 parity section](research/mw64_parity_20261212/README.md) | +33.60% | 7.15476765664e-11 |
| 57 | 9.81066069059e+4 · [Shioda MW56 x classical 1D lattice](https://web.archive.org/web/20200209144320id_/http://www2.iag.uni-hannover.de/%7Eschuett/BookMWL17.pdf) (derived; 1991/2019 sources) | 3.70727600094e+5 · [MW64 parity section](research/mw64_parity_20261212/README.md) | +277.88% | 3.34470898293e-11 |
| 58 | 1.51348908966e+5 · [Classical Gamma72/Leech-block section](research/novel_routes_20261113/audits/verify_gamma72_leech_sections.py) (derived; 2010/2012 sources) | 6.05395635865e+5 · [MW64 parity section](research/mw64_parity_20261212/README.md) | +300.00% | 1.78997421060e-11 |
| 59 | 2.69064727051e+5 · [Γ72 section normal to √2 κ13](research/covering_and_deep_cosets_20261115/PRIORITY.md) (derived; 2010/2012 sources) | 1.04857600000e+6 · [MW64 parity section](research/mw64_parity_20261212/README.md) | +289.71% | 1.00746782870e-11 |
| 60 | 5.39027741949e+5 · [Elkies E60, reported by Vardy (1999), §4](https://doi.org/10.1090/S0002-9947-99-02169-8) (reported floor) | 2.09715200000e+6 · [MW64 norm-2 dual section](research/mw64_jet_parity_20261204/DUAL_NORM2.md) | +286.37% | 6.49330817037e-12 |
| 61 | 1.52460068632e+6 · [Elkies E61, reported by Vardy (1999), §4](https://doi.org/10.1090/S0002-9947-99-02169-8) (reported floor) | 4.19430400000e+6 · [MW64 norm-2 dual section](research/mw64_jet_parity_20261204/DUAL_NORM2.md) | +173.20% | 4.15088987460e-12 |
| 62 | 4.58980044837e+6 · [Elkies E62, reported by Vardy (1999), §4](https://doi.org/10.1090/S0002-9947-99-02169-8) (reported floor) | 9.68633017385e+6 · [MW64 norm-2 dual section](research/mw64_jet_parity_20261204/DUAL_NORM2.md) | +109.58% | 3.03936986611e-12 |
| 63 | 1.58722134875e+7 · [Elkies E63, reported by Vardy (1999), §4](https://doi.org/10.1090/S0002-9947-99-02169-8) (reported floor) | 2.37265664060e+7 · [MW64 norm-2 dual section](research/mw64_jet_parity_20261204/DUAL_NORM2.md) | +48.45% | 2.34183083200e-12 |
| 64 | 4.30467210000e+7 · [Nebe Ne64](https://www.math.rwth-aachen.de/~Gabriele.Nebe/LATTICES/CQ64b.html) | 6.71088640000e+7 · [MW64 jet-parity lattice](research/mw64_jet_parity_20261204/README.md) | +55.89% | 2.06730267406e-12 |
| 65 | 3.35544320000e+7 · [Classical Gamma72/Leech-block section](research/novel_routes_20261113/audits/verify_gamma72_leech_sections.py) (derived; 2010/2012 sources) | 7.17423933438e+7 · [MW64 height-14 tilt section](research/mw64_height14_tilt_20261205/README.md) | +113.80% | 6.84483523057e-13 |
| 66 | 7.74906413908e+7 · [Γ72 Leech-block section](research/novel_routes_20261113/audits/verify_gamma72_leech_sections.py) (derived; 2010/2012 sources) | 8.85607330180e+7 · [MW64 height-14 tilt lattice](research/mw64_height14_tilt_20261205/README.md) | +14.28% | 2.59717560235e-13 |
| 67 | 1.89812531248e+8 · [Γ72 Leech-block section](research/novel_routes_20261113/audits/verify_gamma72_leech_sections.py) (derived; 2010/2012 sources) | — | — | 1.69831045776e-13 |
| 68 | 5.36870912000e+8 · [Γ72 Leech-block section](research/novel_routes_20261113/audits/verify_gamma72_leech_sections.py) (derived; 2010/2012 sources) | — | — | 1.45479212622e-13 |
| 69 | 1.51850024998e+9 · [Γ72 Leech-block section](research/novel_routes_20261113/audits/verify_gamma72_leech_sections.py) (derived; 2010/2012 sources) | — | — | 1.23719412350e-13 |
| 70 | 4.95940104901e+9 · [Γ72 Leech-block section](research/novel_routes_20261113/audits/verify_gamma72_leech_sections.py) (derived; 2010/2012 sources) | — | — | 1.20626332966e-13 |
| 71 | 1.71798691840e+10 · [Γ72 Leech-block section](research/novel_routes_20261113/audits/verify_gamma72_leech_sections.py) (derived; 2010/2012 sources) | — | — | 1.23869490986e-13 |
| 72 | 6.87194767360e+10 · [Nebe Γ72](https://arxiv.org/abs/1008.2862) | — | — | 1.45861310696e-13 |
| 73 | 3.43597383680e+10 · [Nebe Gamma72 x classical 1D lattice](https://arxiv.org/abs/1008.2862) (derived; 2010/2012 sources) | 6.87194767360e+10 · [Γ72 deep half-coset lift](research/gamma72_depth6_20261122/README.md) | +100.00% | 4.26462994945e-14 |
| 74 | 1.98376041960e+10 · [Nebe Gamma72 x classical 2D lattice](https://arxiv.org/abs/1008.2862) (derived; 2010/2012 sources) | 7.93504167841e+10 · [Γ72 deep half-coset lift](research/gamma72_depth6_20261122/README.md) | +300.00% | 1.43007109517e-14 |
| 75 | 1.21480019999e+10 · [Nebe Gamma72 x classical 3D lattice](https://arxiv.org/abs/1008.2862) (derived; 2010/2012 sources) | 9.71840159992e+10 · [Γ72 deep half-coset lift](research/gamma72_depth6_20261122/README.md) | +700.00% | 5.05260043732e-15 |
| 76 | 8.58993459200e+9 · [Nebe Gamma72 x classical 4D lattice](https://arxiv.org/abs/1008.2862) (derived; 2010/2012 sources) | 1.37438953472e+11 · [Γ72 deep half-coset lift](research/gamma72_depth6_20261122/README.md) | +1500.00% | 2.04778582360e-15 |
| 77 | 2.42960039998e+10 · [Bachoc–Nebe L80 section normal to 2A3](research/lattice_lower_49_96_20261122/SOURCE_NOTES.md#77d-bachocnebe-section) (derived; 1998 source) | 1.58700833568e+11 · [Half-root Γ72–D4 tilt](research/gamma72_root_tilt_20261122/README.md) | +553.19% | 6.73268761846e-16 |
| 78 | 7.93504167841e+10 · [Bachoc--Nebe L80 bare section, normal rank 2](research/cross_dimension_lower_20261115/l80_results.json) (derived; 1998 source) | 2.11601111424e+11 · [Half-root Γ72–D4 tilt](research/gamma72_root_tilt_20261122/README.md) | +166.66% | 2.53967358970e-16 |
| 79 | 2.74877906944e+11 · [Bachoc--Nebe L80 perpendicular to a minimum vector](https://www.math.rwth-aachen.de/~Gabriele.Nebe/papers/extremm22.pdf) (derived; 1998 source) | 3.27807610890e+11 · [MW80 primitive section normal to 162/41](research/lattice_lower_49_96_20261122/SOURCE_NOTES.md#79d-bare-mw80-section) | +19.25% | 1.10606606099e-16 |
| 80 | 1.21904190160e+12 · [Shioda MW80](https://web.archive.org/web/20200209144320id_/http://www2.iag.uni-hannover.de/%7Eschuett/BookMWL17.pdf) | — | — | 1.14912817562e-16 |
| 81 | 6.09520950801e+11 · [Shioda MW80 x classical 1D lattice](https://web.archive.org/web/20200209144320id_/http://www2.iag.uni-hannover.de/%7Eschuett/BookMWL17.pdf) (derived; 1991/2019 sources) | 1.19082360605e+12 · [Displaced MW80 layers](research/mw80_tilt_20261212/README.md) | +95.37% | 3.11676686777e-17 |
| 82 | 3.51907085022e+11 · [Shioda MW80 x classical 2D lattice](https://web.archive.org/web/20200209144320id_/http://www2.iag.uni-hannover.de/%7Eschuett/BookMWL17.pdf) (derived; 1991/2019 sources) | 1.34321522269e+12 · [Displaced MW80 layers](research/mw80_tilt_20261212/README.md) | +281.69% | 9.70200425175e-18 |
| 83 | 2.74877906944e+11 · [BCS88 section normal to √2 D5](research/bcs83_comparator_20261117/README.md) (derived; 1982 source) | 1.55494425598e+12 · [Bachoc–Nebe parity extension](research/packing83_85_deep_verified_20261117/README_DEEP.md) | +465.68% | 3.08087078338e-18 |
| 84 | 5.49755813888e+11 · [BCS88 root-normal section (4 normals)](research/priority_resolution_20261115/CLASSICAL_SECTIONS.md) (derived; 1982 source) | 2.19902325555e+12 · [Bachoc–Nebe parity extension](research/packing83_85_deep_verified_20261117/README_DEEP.md) | +300.00% | 1.18808157306e-18 |
| 85 | 1.09951162777e+12 · [BCS88 root-normal section (3 normals)](research/priority_resolution_20261115/CLASSICAL_SECTIONS.md) (derived; 1982 source) | 3.10988851197e+12 · [Bachoc–Nebe parity extension](research/packing83_85_deep_verified_20261117/README_DEEP.md) | +182.84% | 4.55474871517e-19 |
| 86 | 2.53921333709e+12 · [BCS88 root-normal section (2 normals)](research/priority_resolution_20261115/CLASSICAL_SECTIONS.md) (derived; 1982 source) | 6.86692388164e+12 · [Primitive MW92 section](research/mw92_dual_20261212/README.md) | +170.43% | 2.71056663602e-19 |
| 87 | 6.21977702395e+12 · [BCS88 root-normal section (1 normals)](research/priority_resolution_20261115/CLASSICAL_SECTIONS.md) (derived; 1982 source) | 1.99997082491e+13 · [Primitive MW92 section](research/mw92_dual_20261212/README.md) | +221.55% | 2.11545542170e-19 |
| 88 | 1.75921860444e+13 · [Bos–Conway–Sloane BCS88 (1982)](https://neilsloane.com/doc/Me103.pdf) | 6.72596271656e+13 · [Primitive MW92 section](research/mw92_dual_20261212/README.md) | +282.32% | 1.89561225099e-19 |
| 89 | 7.14465044353e+13 · [Guaranteed MW92 section via Rogers’ inequality](research/covering_and_deep_cosets_20261115/SECTIONS_PROOF.md) (derived; 1958/1991/2019 sources) | 2.06370458207e+14 · [MW92 disphenoid section](research/mw92_disphenoid_20261225/README.md) | +188.76% | 1.54105311561e-19 |
| 90 | 3.61283064288e+14 · [Guaranteed MW92 section via Rogers’ inequality](research/covering_and_deep_cosets_20261115/SECTIONS_PROOF.md) (derived; 1958/1991/2019 sources) | 7.28635694099e+14 · [Primitive MW92 kernel section](research/lattice_lower_49_96_20261122/SOURCE_NOTES.md#8691d-mw92-bare-kernels) | +101.64% | 1.43364905437e-19 |
| 91 | 1.86165981730e+15 · [Guaranteed MW92 section via Rogers’ inequality](research/covering_and_deep_cosets_20261115/SECTIONS_PROOF.md) (derived; 1958/1991/2019 sources) | 2.48346380530e+15 · [Primitive MW92 kernel section](research/lattice_lower_49_96_20261122/SOURCE_NOTES.md#8691d-mw92-bare-kernels) | +33.38% | 1.28046110298e-19 |
| 92 | 9.77405088148e+15 · [Shioda MW92](https://web.archive.org/web/20200209144320id_/http://www2.iag.uni-hannover.de/%7Eschuett/BookMWL17.pdf) | — | — | 1.31340615344e-19 |
| 93 | 4.88702544074e+15 · [Shioda MW92 x classical 1D lattice](https://web.archive.org/web/20200209144320id_/http://www2.iag.uni-hannover.de/%7Eschuett/BookMWL17.pdf) (derived; 1991/2019 sources) | 9.77405088148e+15 · [Explicit MW92 cyclic-phase lattice](research/mw92_cyclic_93_96_20261128/README.md) | +100.00% | 3.40470956472e-20 |
| 94 | 2.82152545374e+15 · [Shioda MW92 x classical 2D lattice](https://web.archive.org/web/20200209144320id_/http://www2.iag.uni-hannover.de/%7Eschuett/BookMWL17.pdf) (derived; 1991/2019 sources) | 1.12861018149e+16 · [Explicit MW92 cyclic-phase lattice](research/mw92_cyclic_93_96_20261128/README.md) | +300.00% | 1.01372563663e-20 |
| 95 | 1.72782441448e+15 · [Shioda MW92 x classical 3D lattice](https://web.archive.org/web/20200209144320id_/http://www2.iag.uni-hannover.de/%7Eschuett/BookMWL17.pdf) (derived; 1991/2019 sources) | 1.38225953159e+16 · [Explicit MW92 cyclic-phase lattice](research/mw92_cyclic_93_96_20261128/README.md) | +700.00% | 3.18457390200e-21 |
| 96 | 4.75445050459e+15 · [BCS96, Table 1 (1982)](https://neilsloane.com/doc/Me103.pdf) | 1.95481017629e+16 · [Explicit MW92 cyclic-phase lattice](research/mw92_cyclic_93_96_20261128/README.md) | +311.15% | 1.14918432202e-21 |

## Scope and replay

- The 55D row compares with the [rigorous repair](research/tilted55_20261116/PROOF.md). The [Barnes–Wall section](research/bw64_layers_20261212/SECTIONS.md) also exceeds the higher disputed thesis figure by 12.23%.
- The 89–91D comparison intervals are bounds for a cited derived construction guarantee, not upper bounds on the optimal density. The same distinction applies to historical printed decimal prefixes in other rows.
- The 79D and 86–91D periodic packings and the nine-translate 96D packing are not counted as lattices. In 86–91D the listed bare kernels form single lattices and retain the parent minimum lower bound.
- This catalog makes no lattice-optimality claim. Printed and derived comparisons, exact squared values, and the proof paths are in [catalog.json](research/lattice_lower_49_96_20261122/catalog.json).

Verified improvements over the named non-disputed prior bounds: **40 dimensions**.

Run the Python script in [the proof directory](research/lattice_lower_49_96_20261122/verify_catalog.py) to check the table, or add --write to rebuild it.
