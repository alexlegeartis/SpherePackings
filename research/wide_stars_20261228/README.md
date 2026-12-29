# Wider weighted neighborhoods for unrestricted sphere packings

**28 December 2026.** The new certificates lower the project's
[earlier upper bounds](https://github.com/alexlegeartis/SpherePackings/commit/b76d4054ba2272d660c0a43422dbd170b28962b5)
in **25 dimensions** (9, 11–23 and 25–35). The decrease exceeds 1% in
19 dimensions and 2% in 13. The largest relative change is in 33D.
The largest absolute change is in 17D, where the bound falls by
0.00073289231461171. These are computer-assisted proofs awaiting
independent review.

[All 42 bounds](BOUNDS.md) · [CSV](bounds.csv) · [JSON](results.json) ·
[Proof and method](PROOF.md) · [Full verification log](replay.log)

| Dimension | Earlier project upper | Current strict upper | Decrease from earlier project | Decrease from Urban |
| ---: | ---: | ---: | ---: | ---: |
| 17 | 0.01752463019438733 | 0.01679173787977562 | 4.182070% | 4.282433% |
| 18 | 0.01270657706113393 | 0.012241406414753036 | 3.660865% | 3.712491% |
| 31 | 0.0001693223416942673 | 0.00016131475599756606 | 4.729196% | 4.797806% |
| 32 | 0.0001205518688839303 | 0.0001141362598535908 | 5.321866% | 5.455940% |
| 33 | 0.00008763638763706411 | 0.00008122418919806597 | 7.316821% | 7.565456% |
| 34 | 0.00006236179378378135 | 0.00005908037016986775 | 5.261913% | 5.495533% |

Percentages are rounded down. On the comparison date [Cohn's table](https://cohn.mit.edu/sphere-packing/)
credited [J. Urban][urban] in 31 rows and this project in 11.
Of the 25 new certificates, 20 improve rows credited to Urban.
The combined table retains the proofs from b76d405 for the other
17 dimensions (5–7, 10 and 36–48). It beats both source endpoints
on each of the 42 open rows from 5 through 48. Dimensions 8 and 24
have known exact densities.

## What changed

At a packing center consider the directions to neighbors within a
specified radius. The earlier 33D certificate used several local
inequalities whose largest radius was about 1.0021 times the minimum
separation. The [new proof](proofs/d33.json) uses three weighted
neighborhoods reaching about 1.1043, 1.1180 and 1.1532 times the
minimum separation. Each has a separate three-point matrix. We optimize
the pole vector and the neighbor matrices together and allow
cancellation among the three vertices of a complete triangle.
The extra reach gives the radial majorization more room away from
exact contact.

In [34D](proofs/d34.json) a single new matrix supports seven distinct
powers of the distance weight. In [35D](proofs/d35.json) a wide star
coexists with a small contribution from one of the earlier short stars.
The [45 stored matrices](gram/) use the same arithmetic verifier as the
[earlier proofs](../variable_poles_20261228/).

## Radial controls

Could the same gains have been obtained by fitting the previous
radial program more carefully? The following lower bounds hold for
the **best possible output of the refit** at the previous scale and
degree limit. They allow all radial coefficients, angular moments,
star costs and positive tangent masses, including mixtures of masses.
They keep the earlier angular data, cutoffs, powers and pole vectors.
Even dropping the budget constraint on paying for angular slack,
the old program cannot reach the new bounds.

| Dimension | Degree limit | Old program strictly above | New upper beats this floor by more than |
| ---: | ---: | ---: | ---: |
| 17 | 135 | 0.01751879 | 4.150% |
| 18 | 135 | 0.01270232 | 3.628% |
| 22 | 141 | 0.003544578 | 2.966% |
| 30 | 135 | 0.000233418 | 3.258% |
| 31 | 135 | 0.0001692602 | 4.694% |
| 32 | 135 | 0.0001205074 | 5.286% |
| 33 | 135 | 0.00008760438 | 7.282% |
| 34 | 135 | 0.00006233933 | 5.227% |
| 35 | 135 | 0.00004319865 | 2.121% |

The [dual proof](PROOF.md#3-a-lower-bound-on-what-the-earlier-radial-program-can-achieve)
checks a finite set of nodes for each dimension. All nine floors are
within 0.04% of the previous certificates. Changing the degree, scale
or underlying angular inputs lies outside this comparison.

## Replay

From the repository root use Python with assertions enabled,
python-flint 0.9.0 and a C11 compiler available as `cc`. The verifier
uses no numerical optimization packages or network access.

~~~sh
python -m pip install python-flint==0.9.0
pkg=research/wide_stars_20261228
python "$pkg/catalog.py"
python "$pkg/tests.py"
python "$pkg/verify.py" 33
python "$pkg/verify.py" --new --jobs 4
python "$pkg/verify.py" --jobs 4
~~~

The last two commands check the 25 new proofs and the full set of 39
proofs for 9–23D and 25–48D, respectively. Both include the nine
radial controls. The catalog checks comparisons and digests for all
42 dimensions using the Python standard library.

### Include 5D through 7D

Use a local checkout of [J. Urban, *Congruent ball packings*][tree].
The inherited [5–7D proof](../variable_poles_20261228/EXTERIOR.md)
uses external crop inequalities. See also the
[crop calculations and dependencies](../variable_poles_20261228/#check-the-external-crop-calculations).

~~~sh
git clone https://github.com/JUrban/sp2.git ../sp2-20261228
sp2=../sp2-20261228
git -C "$sp2" checkout --detach fcd7f658e7b1b15bf1811608e59fe8775300dc1a
python "$pkg/catalog.py" --sp2 "$sp2"
python "$pkg/verify.py" --jobs 4 --sp2 "$sp2"
~~~

The catalog accepts `--cohn /path/to/sphere-packing.html` for a local
copy of the dated table. Its hash is checked before the individual
decimals and references.

## Numerical experiment

[search.py](search.py) implements the joint angular search in
[Section 1](PROOF.md#1-choosing-the-pole-and-the-angular-matrices-together).
It uses [Urban's BV3 discovery tools][bv] from the checkout above,
a C++ compiler, NumPy, SciPy, CVXOPT, mpmath, highspy and python-flint.
The upstream scanner compiles a temporary shared library in its source
directory. Use a writable checkout.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python "$pkg/search.py" "$sp2" /tmp/angular33.npz
~~~

The default experiment targets the 33D matrix at $c=0.60$.
Use `--seed` to reuse sampled angles from a previous experiment.
The output contains numerical matrices and exchange points. Sampled
maxima do not certify a sign. The calculation is sensitive to
initial angles, basis conditioning and the solver. To reproduce the
density claims use the stored dyadics and the replay commands.
[Section 2](PROOF.md#2-what-the-certificates-prove) describes the
refit and certification stages after angular discovery.

[urban]: https://github.com/JUrban/sp2/blob/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/sprint/results.csv
[tree]: https://github.com/JUrban/sp2/tree/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/sprint
[bv]: https://github.com/JUrban/sp2/tree/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/sprint/a19/bv3
