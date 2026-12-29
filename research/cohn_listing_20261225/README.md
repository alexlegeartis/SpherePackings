# Cohn’s sphere-packing tables · 25 December 2026

[Project overview](../../README.md) · [Snapshot of both tables and references](snapshot.json) · [Live tables](https://cohn.mit.edu/sphere-packing/) · [MIT archive](https://dspace.mit.edu/handle/1721.1/153311) · [Previous snapshot](../cohn_listing_20261128/)

## Attribution

Reference 29 is A. Kravatskiy, *Sphere-packing density bounds and constructions*.
The two tables cover dimensions 1–48. In a row with one reference for both bounds, the credit counts in both columns.

| Packing class | Lower bounds credited to this repository | Upper bounds credited to this repository |
| --- | --- | --- |
| Unrestricted | 14, 29, 31, 33–38 (9) | None |
| Lattice | 29–31, 33–38 (9) | 14–23, 25–48 (34) |

In 44D the lattice upper bound now cites this repository. For 11D unrestricted packings,
[Cohn’s alternating slabs](https://cohn.mit.edu/sphere-packing/#9) improve on the
[earlier phase-slip construction](../witt11_phase_slip_20261127/PHASE_SLIP_11D.md).

## Lower bounds

The only new unrestricted lower bound relative to the project’s 14 December catalog
is [M. Kummer’s 26D packing](https://doi.org/10.5281/zenodo.25582915).
It has eight spheres per cell and center density `0.5784819611289313…`.
The [catalog](../../LOWER_BOUNDS_1_96.md) multiplies the printed prefix by a lower
bound for the unit-ball volume. The 26D lattice entry stays at center density
`1/sqrt(3)`. The 29D lattice lift and 38D triangular lift already appeared in the
project catalog and now appear in Cohn’s tables too.

## Unrestricted upper bounds

For the later results see the [42 improvements against this snapshot](../contact_layers_20261225/BOUNDS.md). The historical comparison below also includes the now exact 4D case.

This comparison uses the December 12 and 14 certificates. Cohn’s table gives a smaller upper bound in all 43 dimensions compared below. The [subsequent certificates](../two_shells_20261225/) improve on 37 of those entries.
The source depends on the dimension.

| Dimensions | Source in Cohn’s table | Project comparison |
| --- | --- | --- |
| 4 | [K. Li](https://hexagonmath.org/2612.02146) and [M. Jaswal](https://hexagonmath.org/2612.02584), exact optimum π²/16 | [Voronoi flags](../d4-d5-coupled-flag-exterior-20261214/) |
| 5–6 | [K. Hashimoto](https://doi.org/10.5281/zenodo.25161938) | [5D flags](../d4-d5-coupled-flag-exterior-20261214/) and [6D hinges](../d6-coupled-hinge-exterior-20261214/) |
| 7 | [janahesse580](https://github.com/janahesse580-star/sphere-packing-7d) | [Sliced flags](../d7-sliced-flag-exterior-20261214/) |
| 9–23, 25–48 | [K. Hashimoto](https://doi.org/10.5281/zenodo.25161938) | [Compact cyclic profiles](../compact_profiles_20261212/) |

The project column uses the [14 December revision](https://github.com/alexlegeartis/SpherePackings/tree/7ae20d70bfe94a27d5ec1da5a053fac5feb99541)
including its later 4–7D refinements. The relative decrease is
`100 × (project − Cohn) / project`, rounded for display. Across the 39 compact
profiles the median decrease is 0.001432% and the largest is 0.192362% in 16D.
These comparisons use the displayed bounds. They do not independently verify external proofs.

| Dimension | Project upper bound | Cohn’s entry | Relative decrease |
| ---: | ---: | ---: | ---: |
| 4 | 0.627821923471 | 0.6168502750680849… | 1.7475733% |
| 5 | 0.504437298991825 | 0.5044372988368534 | 3.0721677e-8% |
| 6 | 0.400340361025 | 0.4003400174053491 | 0.000085831878% |
| 7 | 0.318601781967 | 0.3163739550000000 | 0.69925126% |
| 9 | 0.190916108069910 | 0.1908785198608480 | 0.019688338% |
| 10 | 0.143021592988076 | 0.1430208453022719 | 0.00052277827% |
| 11 | 0.105613776195562 | 0.1056137215472722 | 0.000051743524% |
| 12 | 0.0784925629073958 | 0.0784909532310062 | 0.0020507375% |
| 13 | 0.0593742705544596 | 0.0593729883579519 | 0.0021595154% |
| 14 | 0.0447140474158536 | 0.0447130655693415 | 0.0021958346% |
| 15 | 0.0335653558245324 | 0.0335636222522763 | 0.0051647665% |
| 16 | 0.0248878471037211 | 0.0248399723468723 | 0.19236199% |
| 17 | 0.0179049393745855 | 0.0179044158270535 | 0.0029240397% |
| 18 | 0.0128257670241295 | 0.0128256679334108 | 0.00077259098% |
| 19 | 0.00911355296137446 | 0.0091134747277497 | 0.00085843167% |
| 20 | 0.00654215497544804 | 0.0065421408478048 | 0.00021594785% |
| 21 | 0.00478444951862646 | 0.0047843948200308 | 0.0011432579% |
| 22 | 0.00355511100789803 | 0.0035550010334378 | 0.0030934185% |
| 23 | 0.00257848464455465 | 0.0025784010942145 | 0.0032402885% |
| 25 | 0.00134958777139999 | 0.0013495853735080 | 0.00017767588% |
| 26 | 0.000949367890527997 | 0.0009493112866898 | 0.0059622659% |
| 27 | 0.000662358184409341 | 0.0006623498229394 | 0.0012623789% |
| 28 | 0.000461445411224693 | 0.0004614340089666 | 0.0024709874% |
| 29 | 0.000325497810416987 | 0.0003254931495314 | 0.0014319253% |
| 30 | 0.000234292449847463 | 0.0002342872634659 | 0.0022136358% |
| 31 | 0.000170022876913461 | 0.0001700206684918 | 0.0012988968% |
| 32 | 0.000121163313076409 | 0.0001211622761787 | 0.00085578521% |
| 33 | 0.0000882857443147647 | 0.0000882848437828 | 0.0010200197% |
| 34 | 0.0000628173094882608 | 0.0000628169112170 | 0.00063401515% |
| 35 | 0.0000435001934964583 | 0.0000434987298520 | 0.0033646849% |
| 36 | 0.0000301668840899418 | 0.0000301665529687 | 0.0010976316% |
| 37 | 0.0000206556272249825 | 0.0000206552844072 | 0.0016596823% |
| 38 | 0.0000142963815166758 | 0.0000142960956618 | 0.0019994911% |
| 39 | 0.0000100650622678509 | 0.0000100649232055 | 0.0013816343% |
| 40 | 0.00000721316614188342 | 0.0000072130951749 | 0.00098385344% |
| 41 | 0.00000506541822761746 | 0.0000050653250958 | 0.0018385810% |
| 42 | 0.00000357569256772577 | 0.0000035756373140 | 0.0015452594% |
| 43 | 0.00000258046931885615 | 0.0000025804450186 | 0.00094169909% |
| 44 | 0.00000181476527968031 | 0.0000018147418753 | 0.0012896643% |
| 45 | 0.00000125184668547461 | 0.0000012518291111 | 0.0014038760% |
| 46 | 8.60777912687993E-7 | 0.0000008607525539 | 0.0029460314% |
| 47 | 5.84600189998077E-7 | 0.0000005845928504 | 0.0012554902% |
| 48 | 4.01976281343870E-7 | 0.0000004019703773 | 0.0014687543% |
