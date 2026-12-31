# Three nested angular kernels for unrestricted sphere packing in dimension seven

31 December 2026 · Research note for independent review

**Δ₇ < 0.316129774346961** using the exterior fraction of 925.5 millionths. The same calculation without the exterior estimate gives **Δ₇ < 0.316421770541384**. Both decimal upper endpoints are rounded outward. The comparison applies to arbitrary packings of congruent balls.

[Mathematical argument](note.pdf) · [LaTeX source](note.tex) · [Certificate checker](proof.py) · [Verification log](record/seven.log) · [Search notes](SEARCH.md)

| Comparison with the same exterior fraction | Upper endpoint |
|---|---:|
| [30 December snapshot](https://github.com/alexlegeartis/SpherePackings/blob/a02c3e5b5449c50e5ff5dd5c103c4a52074eea28/research/natural_upper_20261230/results.csv) | 0.316141764022889815 |
| [Earlier 31 December note on dimensions six and seven](../d6/note.pdf) | 0.316140880000797 |
| This package | **0.316129774346961** |

## What changes

The three nested neighbor sets have cardinalities n₀ ≤ n₁ ≤ n₂ and outer radii 2.005, 2.14 and 2.355. Each signed comparison uses a kernel on every one of these sets. A pair receives the remaining price in each set according to the number of ways to complete it to a triple there. At each harmonic degree the verifier checks one radial matrix containing all three corrections. The degree-zero angular calculation retains the count and the shared moments at the anchor.

The local gain in millionths of volume increases from 1400.314 to **1926.382**. The smallest certified value is at least 1926.382823539. Its minimizing count triple (97, 139, 139) belongs to case E. This is a minimizer of a lower estimate on a local gain. Its geometric realizability is unknown. The gain increases by about 37.57 percent. The decrease of the density endpoint is 0.000011105653836.

## Reproduce the result

Use trusted Git repositories containing the linked revisions of [JUrban/sp2](https://github.com/JUrban/sp2/tree/fcd7f658e7b1b15bf1811608e59fe8775300dc1a) and [alexlegeartis/SpherePackings](https://github.com/alexlegeartis/SpherePackings/tree/a02c3e5b5449c50e5ff5dd5c103c4a52074eea28). The script exports selected paths from those commits to a temporary directory. It does not change either checkout. The previous 6D–7D package is unnecessary. The published dependencies remain external.

Tested on Linux with Git, CPython 3.13.12, NumPy 2.5.4 and python-flint 0.9.0. Run in the unpacked directory with assertions enabled.

~~~sh
sha256sum -c SHA256SUMS
python -B replay.py /path/to/sp2 /path/to/SpherePackings --logs /tmp/replay-7d
~~~

Use `--jobs 1` to run sequentially. Omitting `--logs` keeps the logs only for the lifetime of the process. Rebuild the PDF by running `pdflatex note.tex` twice.

- [seven.log](record/seven.log) records the data, angular, pair, matrix and radial checks. A rational prefix-minimum calculation and a separate enumeration with downward integer rounding both check the gain. All **5,938,765** ordered count triples fall in exactly one case. The final density comparison uses 256-bit ball arithmetic.
- [exterior7.log](record/exterior7.log) replays the [30 December exterior calculation](https://github.com/alexlegeartis/SpherePackings/blob/a02c3e5b5449c50e5ff5dd5c103c4a52074eea28/research/natural_upper_20261230/inputs.py). The endpoint printed there uses the old linear coefficient. The new calculation takes only the verified exterior fraction from that argument.

## Certificate map

The exact count ranges and minimizing triples appear on page 5 of the note. For each file, `limits` gives the box used for the angular tests, and `box` under each tangent gives its count range. The checker verifies containment and the full partition. The signed matrices, pair coefficients and scalars are integer multiples of 10⁻¹². The slopes and the radial column are rational strings.

| Cases | File | Number of transverse blocks per kernel | Extra localized correction |
|---|---|---:|---|
| A–C | [uniform](certificates/uniform.json) | uniform test | no |
| D | [outer](certificates/outer.json) | 7 | no |
| E | [inner](certificates/inner.json) | 7 | no |
| F | [transition](certificates/transition.json) | 9 | yes |
| G | [middle](certificates/middle.json) | 13 | yes |
| H | [central](certificates/central.json) | 13 | yes |
| I | [core](certificates/core.json) | 13 | yes |
| J | [rim](certificates/rim.json) | 13 | yes |

## Inputs and scope

The proof relies on [janahesse580, A computer-assisted upper bound for sphere packing in seven dimensions, v2.0.0](https://github.com/janahesse580-star/sphere-packing-7d/tree/cdcbd96729f96af0f2a95ff294624ad380a4825d), including the [local energies and anchor conventions](https://github.com/janahesse580-star/sphere-packing-7d/blob/cdcbd96729f96af0f2a95ff294624ad380a4825d/paper/energies.tex), geometry, count bounds, pair signs, outer tail and Fourier inputs. Its unchanged coefficient data are used under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The upstream checker tests the coefficient file's SHA-256 digest. The new proof uses [Urban's signed, nested and localized comparisons](https://github.com/JUrban/sp2/tree/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/sprint/a45/d7), including the overlap majorants, and the exterior calculation linked above.

The package verifies the new numerical inequalities under the stated inputs. Independent review of the mathematical argument remains open. The comparisons are against dated results and make no claim of priority.
