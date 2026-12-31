# Upper bounds for unrestricted sphere packing in dimensions six and seven

**Current in 6D.** This note also preserves the first 7D calculation from 31 December. The [subsequent three-kernel proof](../d7/README.md) lowers the 7D endpoint to **0.316129774346961**. The two replays are independent.

**Research draft for independent review, 31 December 2026.** The computer-assisted comparisons give strict upper bounds for congruent-ball packing without any lattice hypothesis. The exterior fractions are the same as in the [30 December comparison table](https://github.com/alexlegeartis/SpherePackings/blob/a02c3e5b5449c50e5ff5dd5c103c4a52074eea28/research/natural_upper_20261230/results.csv#L3-L4).

[Proof note](note.pdf) · [LaTeX source](note.tex) · [6D log](record/six.log) · [7D log](record/seven.log) · [Moment cross-check](record/moments.log) · [Search notes](SEARCH.md)

| Dimension | 30 December upper bound | New bound without exterior | New bound with exterior | Reduction from 30 December |
|---:|---:|---:|---:|---:|
| 6 | 0.400172802308226001 | 0.400159281330783 | **0.400126728373247** | 0.000046073934979001 |
| 7 | 0.316141764022889815 | 0.316432886393304 | **0.316140880000797** | 0.000000884022092815 |

## What changes

In **six dimensions**, three directions with two graph edges and third cosine at least 0.146 have at most seven common graph neighbors. This reduces the multiplicity in one nonedge term from 364 to 196. The derivative costs keep the original multiplicities. We change the prices paid by near pairs, average radial tests at up to four marked neighbors and check nine signed angular kernels. The smallest certified gain is about 5847.352285623442 in millionths of volume. It occurs in the estimate for at least 77 near and exactly two middle neighbors, both middle lengths in [2.14, 2.22). The calculation uses 5847.352.

In **seven dimensions**, the first nested and localized sums share three coordinates after subtracting the anchor, and the degree-zero coordinate is fixed by the count. We retain these relations and use the unspent first-shell pair terms in a spherical polynomial inequality. The smallest certified gain is about 1400.3140357524567 in the same units. The separate minima are at 128, 135 and 135. The calculation uses 1400.314. The displayed counts describe the proof. Neither argument establishes the existence of an extremizing local configuration.

## Replay

The package contains the new certificates and source. Third-party proofs, checkers and coefficient data remain external. Use trusted Git object stores for [JUrban/sp2](https://github.com/JUrban/sp2/tree/fcd7f658e7b1b15bf1811608e59fe8775300dc1a) and [alexlegeartis/SpherePackings](https://github.com/alexlegeartis/SpherePackings/tree/a02c3e5b5449c50e5ff5dd5c103c4a52074eea28). Both must contain the linked revisions. The script exports selected paths into a temporary directory, so the current branch and uncommitted changes do not affect those inputs. Supply [Li's D6 JSON](https://github.com/Felpix-Studios/sphere-packing/blob/7c17998e895690854512d486e44a824a00c4ee59/preprints/D5-D7/data/D6/D6_BONF_R8_5_2BLK.json) separately. Its expected SHA-256 is `ea2131d8a486fb5322c920f99386dd9a5dfa2da819c32168984606687025eef1`.

Tested on Linux with CPython 3.13.12, Git, NumPy 2.5.4 and python-flint 0.9.0. Run in this directory with assertions enabled.

```sh
sha256sum -c SHA256SUMS
python -B replay.py /path/to/sp2 /path/to/SpherePackings \
  --li /path/to/D6_BONF_R8_5_2BLK.json --logs /tmp/replay-6-7
```

Omit `--li` if the file is in the conventional location `external/Felpix-Studios_sphere-packing/preprints/D5-D7/data/D6/` under sp2. The optional `--jobs 1` runs sequentially. Omitting `--logs` keeps the logs only for the lifetime of the process. The PDF can be rebuilt with two runs of `pdflatex note.tex`.

| Replay | What it checks |
|---|---|
| [old6](record/old6.log) | [Urban's full refined verifier](https://github.com/JUrban/sp2/tree/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/sprint/a44/d6/refined), including Li's pair and triple sign tests |
| [old7](record/old7.log) | [Urban's localized verifier](https://github.com/JUrban/sp2/tree/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/sprint/a45/d7), including the signed nested and localized comparisons |
| [exterior6](record/exterior6.log), [exterior7](record/exterior7.log) | [Kravatskiy's exterior verification](https://github.com/alexlegeartis/SpherePackings/blob/a02c3e5b5449c50e5ff5dd5c103c4a52074eea28/research/natural_upper_20261230/inputs.py), using 81.35 and 925.5 parts per million. These logs print the old density endpoints |
| [six](record/six.log) | [New prices](payment6.py), [24 radial witnesses](mark6.py), [nine angular tests](angle6.py), [all count cases and density](six.py) |
| [seven](record/seven.log) | [Augmented forms, rational pair polynomials, count cases and density](seven.py) |
| [moments](record/moments.log) | [17 exact polynomial identities](check_moments.py) checked by fixing the count before minimizing the other variables |

## Dependencies and scope

The arguments rely on Li's [cropped-volume framework](https://github.com/Felpix-Studios/sphere-packing/blob/7c17998e895690854512d486e44a824a00c4ee59/preprints/D5-D7/paper.pdf), the six-dimensional graph and transfer arguments cited in the note, the [eight-point theorem](https://doi.org/10.1007/BF02054944) and the [seven-dimensional proof by janahesse580](https://github.com/janahesse580-star/sphere-packing-7d/tree/cdcbd96729f96af0f2a95ff294624ad380a4825d). The latter's unchanged coefficient data are used under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The seven-dimensional pair signs, geometry, tail and Fourier inputs are taken from the cited proof. The new files implement additional comparisons. See the [underlying seven-dimensional energies](https://github.com/janahesse580-star/sphere-packing-7d/blob/cdcbd96729f96af0f2a95ff294624ad380a4825d/paper/energies.tex) for the anchor convention.

This is a numerical certificate with a mathematical argument and stated external inputs. Independent review of the argument remains open. The comparison is relative to the dated repository snapshot and makes no priority claim.
