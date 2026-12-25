# Strict upper bounds on occupied density

[Proof](PROOF.md) · [Replay](README.md#replay) · [Comparison data](bounds.csv) · [JSON](results.json)

The previous column uses the [contact-layer endpoints](../contact_layers_20261225/results.json),
including the tenth count in 37D. Both new columns give strict upper bounds.
The decrease is $100(1-U_{new}/U_{previous})$, rounded down to six decimal
places in percent. The table uses the occupied volume fraction throughout,
except in the last column where the volume of the unit ball is divided out.

| Dimension | Previous | New | Decrease at least | New center density |
| ---: | ---: | ---: | ---: | ---: |
| [12](proofs/d12.json) | 0.078482275242838 | 0.078455106391018 | 0.034617% | 0.05875630491691 |
| [13](proofs/d13.json) | 0.059331876059181 | 0.059287313054665 | 0.075108% | 0.065105909233861 |
| [14](proofs/d14.json) | 0.044669042489582 | 0.044617491034291 | 0.115407% | 0.074453749306437 |
| [15](proofs/d15.json) | 0.033519037039921 | 0.03342540666095 | 0.279334% | 0.087628772982459 |
| [16](proofs/d16.json) | 0.024823434732586 | 0.024777733677955 | 0.184104% | 0.10528902948234 |
| [17](proofs/d17.json) | 0.017879666307010 | 0.017857218589094 | 0.125548% | 0.12666391248857 |
| [18](proofs/d18.json) | 0.012811897779432 | 0.012802052297991 | 0.076846% | 0.15584532380294 |
| [19](proofs/d19.json) | 0.0091081645584671 | 0.0091055894433995 | 0.028272% | 0.19530838157023 |
| [20](proofs/d20.json) | 0.0065392682818308 | 0.0065380111696348 | 0.019224% | 0.25334361550283 |
| [21](proofs/d21.json) | 0.0047815953862369 | 0.004780656947051 | 0.019626% | 0.34272029527758 |
| [22](proofs/d22.json) | 0.0035524081622935 | 0.0035498243344088 | 0.072734% | 0.48163049902434 |
| [23](proofs/d23.json) | 0.0025775278930675 | 0.0025772852685321 | 0.009413% | 0.67633630715812 |
| [25](proofs/d25.json) | 0.0013489703957119 | 0.0013482342629177 | 0.054569% | 1.4077505658183 |
| [26](proofs/d26.json) | 0.00094837603032953 | 0.00094694112264328 | 0.151301% | 2.0307429226905 |
| [27](proofs/d27.json) | 0.00066169405429881 | 0.00066145465380962 | 0.036179% | 2.9678662355683 |
| [28](proofs/d28.json) | 0.00046116718919889 | 0.00046105932637594 | 0.023389% | 4.4062277953819 |
| [29](proofs/d29.json) | 0.00032536775815244 | 0.00032525199062241 | 0.035580% | 6.7356938493786 |
| [30](proofs/d30.json) | 0.00023406920799230 | 0.00023395607036801 | 0.048335% | 10.675441348685 |
| [31](proofs/d31.json) | 0.00016974955419763 | 0.00016950601727267 | 0.143468% | 17.319259578911 |
| [32](proofs/d32.json) | 0.00012092142815397 | 0.00012067644979913 | 0.202593% | 28.044271039161 |
| [33](proofs/d33.json) | 0.000087947070311677 | 0.000087694948418758 | 0.286674% | 47.06010048213 |
| [34](proofs/d34.json) | 0.000062550261041083 | 0.000062394433812924 | 0.249123% | 78.463292378733 |
| [35](proofs/d35.json) | 0.000043338772768605 | 0.000043248906301944 | 0.207358% | 129.28304677987 |
| [36](proofs/d36.json) | 0.000030083898414414 | 0.000030032204246368 | 0.171833% | 216.3866785201 |
| [37](proofs/d37.json) | 0.000020583889674533 | 0.000020565830858465 | 0.087732% | 362.02166757998 |
| [38](proofs/d38.json) | 0.000014280085121900 | 0.000014271450828633 | 0.060463% | 621.89227987375 |
| [39](proofs/d39.json) | 0.000010053444303767 | 0.00001003926430294 | 0.141046% | 1096.9199407977 |
| [40](proofs/d40.json) | 0.0000072001078752723 | 0.0000071863133383327 | 0.191587% | 1993.5783674586 |
| [41](proofs/d41.json) | 0.0000050551631853672 | 0.0000050441439833076 | 0.217979% | 3596.3711636204 |
| [42](proofs/d42.json) | 0.0000035751515251007 | 0.0000035587525191872 | 0.458694% | 6599.246832207 |
| [43](proofs/d43.json) | 0.0000025803158205358 | 0.0000025641713245759 | 0.625679% | 12511.594434858 |
| [44](proofs/d44.json) | 0.0000018146402891869 | 0.0000017987593325276 | 0.875157% | 23358.365693193 |
| [45](proofs/d45.json) | 0.0000012516705897198 | 0.0000012454657220579 | 0.495726% | 43524.124491136 |
| [46](proofs/d46.json) | 8.6055079245584e-7 | 8.5979800635856E-7 | 0.087477% | 81741.723464874 |
| [47](proofs/d47.json) | 5.8444288154964e-7 | 5.8403584726432E-7 | 0.069644% | 152670.72163574 |
| [48](proofs/d48.json) | 4.0187411230123e-7 | 4.0127412251366E-7 | 0.149297% | 291440.48383427 |

## Comparisons on 25 December 2026

[The CSV](bounds.csv) includes three further occupied-density comparisons.
The new endpoints lie below every available corresponding entry.

* [Henry Cohn’s unrestricted table](https://cohn.mit.edu/sphere-packing/)
  listed the contact-layer release with reference 27. This live reading
  is later than the [earlier snapshot](../cohn_listing_20261225/).
  The CSV records the displayed decimals, some rounded upwards. We use
  the tighter project endpoints to calculate the decreases.
* [Chance Kremer / Calistra Labs, replay endpoints at ed6b6ad](https://github.com/calistra-labs/calistra-math-proofs/blob/ed6b6ad2b93a44d1bd4b8960de01589a9558e0ce/sphere-packing-upper-bounds/replay_endpoints.tsv)
  supplies the proposal rows. There is no 16D proposal in that ledger.
* [K. Hashimoto, version 1.0.4](https://doi.org/10.5281/zenodo.25251616)
  gives multi-kernel, multi-shell bounds. The CSV transcribes the displayed
  values in the cyclic tables for 9–23D and 25–48D. His scalar shell
  inequalities and our earlier counts have independent costs. Here an
  angular contribution from the neighborhood proof and the negative
  triangle contribution in the packing proof are charged together.

The comparisons use the named sources as published. The verifier proves
the new bounds independently of these external decimals. For context,
see the [three-point packing method of Cohn, de Laat and Salmon](https://arxiv.org/abs/2206.15373).
The recent high-dimensional results in [Beyond Cohn–Elkies](https://arxiv.org/abs/2612.31342)
and [A Strict Asymptotic Upper Bound for Unrestricted Sphere Packing](https://hexagonmath.org/pdf/2612.05232v1)
concern asymptotic rates. We found no stronger applicable finite endpoint
for these rows in the sources checked. We make no exhaustive priority claim.
