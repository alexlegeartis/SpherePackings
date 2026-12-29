# Unrestricted upper bounds through 48D

**28 December 2026.** The [42 strict endpoints](BOUNDS.md) improve both
[J. Urban's published bounds][urban] and our previous project endpoints
in every dimension from 5 through 48 except 8 and 24, where the densities
are known exactly. These are proposed computer-assisted upper bounds for
arbitrary packings, subject to independent review.

[Table](BOUNDS.md) · [CSV](bounds.csv) · [Certificate index](results.json) ·
[9–48D proof](PROOF.md) · [5–7D proof](EXTERIOR.md) ·
[Replay log](replay.log) · [Crop checks](crops.log)

The [Cohn table](https://cohn.mit.edu/sphere-packing/) on the comparison
date listed Urban in 31 rows and this project in 11. We compare to the
smaller strict source endpoint before the table's display rounding.
The median relative decrease is **0.024576%** rounded down. The largest
absolute decrease is **0.0000846563689113** in 9D.

| Dimension | Earlier source | Earlier upper bound | New strict upper bound | Decrease at least |
| ---: | --- | ---: | ---: | ---: |
| 9 | Urban | 0.18761974898640 | 0.1875350926174887 | 0.045121% |
| 17 | Urban | 0.017543005503117 | 0.01752463019438733 | 0.104744% |
| 26 | This project | 0.00094694112264328 | 0.0009461731139819323 | 0.081104% |
| 40 | Urban | 0.0000071810004532722 | 0.000007173705682390543 | 0.101584% |
| 42 | This project | 0.0000035587525191872 | 0.000003552337384603808 | 0.180263% |
| 48 | Urban | 0.00000040073049476568 | 0.0000004004279487472346 | 0.075498% |

## What changes in the proof

* **The pole can move in the full degree-zero block.** We combine the
  [previous vector argument](../weighted_stars_20261225/PROOF.md) with
  cancellation over complete triangles and distance-dependent weights.
  A [dual comparison in 26D](PROOF.md#5-an-all-degree-comparison-in-26d)
  bounds the best scalar-direction cost even with unbounded harmonic
  degree. The three vector costs beat these lower bounds by over
  0.781%, 0.843% and 1.335% respectively. These percentages apply to
  the local inequalities.
* **A matrix for each harmonic in 9D and 10D** couples two features of
  distance. The resulting product of deficits survives the cyclic sum.
  The bivariate integer test in [triangles.py](triangles.py) certifies
  its sign on the whole domain. In 10–12D the allowance from mixed
  triangles varies across the angular interval.
* **The sign of the angle error matters in 5–7D.** Keeping the entire
  signed trace and bounding the error only at positive cosines raises
  the guaranteed [exterior fractions](EXTERIOR.md) from 8, 80 and 915
  to 8.55, 81.3 and 925 millionths. The resulting density decreases are
  much smaller, especially in 5D.

## Replay

Run from the root of **SpherePackings** with assertions enabled.
The main verifier uses Python (tested on 3.13), python-flint 0.9.0
and a C11 compiler available as `cc`. No solver or network is used by
the verifier. Parallelism is optional.

~~~sh
python -m pip install python-flint==0.9.0
pkg=research/variable_poles_20261228
python "$pkg/tests.py"
python "$pkg/catalog.py"
python "$pkg/verify.py" --jobs 4
~~~

The last command checks all 39 higher-dimensional proofs offline,
including the three dual bounds. Supply dimensions to select a subset,
for example `python "$pkg/verify.py" 9 10 26 48 --jobs 4`. The catalog
checks the 42 comparisons, the earlier project endpoints, CSV and
Markdown using just the Python standard library.

### Include 5D through 7D

Use a separate checkout of [J. Urban, *Congruent ball packings*][tree].
The verifier checks the SHA-256 digests of the two geometry modules
from that checkout before importing them. This stage uses the external
crop inequalities in [Section 5](EXTERIOR.md#5-external-inputs-and-the-density-calculation).

~~~sh
git clone https://github.com/JUrban/sp2.git ../sp2-20261228
sp2=../sp2-20261228
git -C "$sp2" checkout --detach fcd7f658e7b1b15bf1811608e59fe8775300dc1a
python "$pkg/verify.py" --sp2 "$sp2" --jobs 4
python "$pkg/catalog.py" --sp2 "$sp2"
~~~

The second command using Python also compares all 42 Urban decimals,
checks the angular inputs and traces the additional Gram matrices to
the source witnesses. Optionally add `--cohn /path/to/sphere-packing.html`
to check the dated HTML, including each unrestricted upper reference.
The digest in [catalog.py](catalog.py) ignores trailing CR and LF only.
A later revision of the page will have a different digest.

### Check the external crop calculations

[crops.py](crops.py) runs seven upstream checks and verifies the rounding
of the two Li-based crop constants. Use the clean pinned checkout above,
NumPy and the two [Li data files][li]. The files belong under the
checkout's ignored `external` directory. For a fresh checkout run

~~~sh
python -m pip install numpy
li=Felpix-Studios/sphere-packing
rev=7c17998e895690854512d486e44a824a00c4ee59
for n in 5 6
do
    path="preprints/D5-D7/data/D$n"
    file="D${n}_BONF_R8_5_2BLK.json"
    target="$sp2/external/Felpix-Studios_sphere-packing/$path"
    mkdir -p "$target"
    curl -fL "https://raw.githubusercontent.com/$li/$rev/$path/$file" -o "$target/$file"
done
python "$pkg/crops.py" "$sp2" --jobs 4
~~~

The [crop log](crops.log) lists the checks and digests. The 7D argument
still uses the original [Hesse local and Fourier results][hesse].
The seven checks cover the sp2 refinements. They do not rerun Hesse's
full original proof suite.

## Sources and numerical discovery

The angular profiles and starting spherical data come from the project
releases linked in the [table](BOUNDS.md) and Urban's [9–12D][low],
[13–16D][middle] and [17–48D][high] witnesses, including the references
they resolve to in `bounds/caps` and the earlier SpherePackings data.
See [Urban's cyclic argument][cyclic], [power weights][power] and
[mixed-shell cancellation][joint]. We store the additional 58 matrix
inputs as upper triangles of exact dyadic pairs in [gram](gram/).
The other 72 distinct inputs are referenced by path and digest.
The [131 star records](proofs/) use 130 distinct inputs. The pinned
[Chance Kremer / Calistra Labs verifier](../nested_counts_37_20261225/calistra/)
checks Gram positivity and the three-direction sign on these data.

To search, factor $G_0$ by high-precision Cholesky and work in coordinates
where the pole norm is Euclidean. For a fixed credit and cutoff the
epigraph of the squared norm divided by $\beta$ is a second-order cone.
The two-by-two harmonic blocks are also second-order cones. The pair
and cleared cyclic expressions are linear in these variables. Fit
candidates with Clarabel, adding violated angle constraints at local
maxima. With a collection of candidates and tangent masses, solve
the radial Laguerre program with HiGHS, normalizing the Fourier value
at zero and adding constraints at new extrema. Combine repeated terms
with the same matrix and power using weights proportional to cost
divided by squared tangent mass. Recheck all resulting coefficients
from scratch. The released radial polynomials have degrees 135–149.
The numerical fits are never used as sign tests.

[urban]: https://github.com/JUrban/sp2/blob/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/sprint/results.csv
[tree]: https://github.com/JUrban/sp2/tree/fcd7f658e7b1b15bf1811608e59fe8775300dc1a
[low]: https://github.com/JUrban/sp2/tree/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/sprint/a02/bv3/joint
[middle]: https://github.com/JUrban/sp2/tree/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/sprint/a19/bv3/certificates
[high]: https://github.com/JUrban/sp2/tree/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/sprint/a06/bv3/certificates
[cyclic]: https://github.com/JUrban/sp2/blob/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/sprint/a09/README.md
[power]: https://github.com/JUrban/sp2/blob/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/sprint/a19/bv3/README.md
[joint]: https://github.com/JUrban/sp2/blob/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/sprint/a02/bv3/JOINT.md
[li]: https://github.com/Felpix-Studios/sphere-packing/tree/7c17998e895690854512d486e44a824a00c4ee59/preprints/D5-D7
[hesse]: https://github.com/janahesse580-star/sphere-packing-7d/tree/cdcbd96729f96af0f2a95ff294624ad380a4825d
