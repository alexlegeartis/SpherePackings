# Weighted near neighbors and unrestricted sphere packing

**25 December 2026.** These computer-assisted upper bounds improve the
[previous strict endpoints](../contact_layers_20261225/results.json) in all
36 dimensions from 12 to 48 except the solved dimension 24. They apply to
arbitrary packings. They are proposed results awaiting independent review.

[All endpoints](BOUNDS.md) · [Published comparisons](bounds.csv) ·
[Proof](PROOF.md) · [Certificate index](results.json) · [Full replay](replay.log)

| Dimension | Previous occupied upper bound | New strict upper bound | Decrease at least |
| ---: | ---: | ---: | ---: |
| 15 | 0.033519037039921 | 0.03342540666095 | 0.279334% |
| 34 | 0.000062550261041083 | 0.000062394433812924 | 0.249123% |
| 37 | 0.000020583889674533 | 0.000020565830858465 | 0.087732% |
| 43 | 0.0000025803158205358 | 0.0000025641713245759 | 0.625679% |
| 44 | 0.0000018146402891869 | 0.0000017987593325276 | 0.875157% |

The largest absolute decrease is 0.000093630378971 in 15D. The largest
relative decrease is in 44D. Center density appears separately in the
full table. This release makes no change in 5–7D, 9–11D or 49–96D and
makes no claim of improvement to a lattice-only bound.

## Why the improvement is possible

At a fixed packing center consider its nearby neighbors. Each one acts in
turn as the pole of a spherical three-point inequality. Its feature vector
can depend on how close it lies to the center. Nearer points constrain the
available angles more strongly. A fixed spherical count discards this
information.

We also allow the spherical inequality to have an error at certain angles.
The opposite side of such a triangle is too long for the three-point
packing kernel. Only one vertex contributes there and its contribution is
negative. One inequality on the sum of the charges across all cutoffs
prevents double spending. This is how the four-point neighborhood
constraint interacts with the three-point packing proof.

The [finite dual certificates](PROOF.md#5-how-much-can-the-same-input-do-with-scalar-counts-alone)
quantify the difference. At the same scale and degree 135, using just the
ten old scalar counts in 37D leaves less than **0.000033%** potential
improvement over the previous endpoint. Even granting the six new 44D
spherical inputs to the scalar method, the new result is over **0.518127%**
below its best possible objective for that fixed kernel.

## Replay

From the repository root, use Python 3.12, python-flint 0.9.0 and a C11
compiler with IEEE binary64 arithmetic. Keep Python assertions enabled.

```sh
python -m pip install python-flint==0.9.0
python research/weighted_stars_20261225/tests.py
python research/weighted_stars_20261225/catalog.py
python research/weighted_stars_20261225/verify.py 37 44 --jobs 2
python research/weighted_stars_20261225/verify.py --jobs 3
```

The last command covers all 36 rows and 103 neighborhoods. Omit `--jobs` for a sequential replay.
The verifier uses only checked-in inputs, with no solver or network access.
It compiles the pinned [C11 checker](../nested_counts_37_20261225/calistra/)
with fast math and fused contractions disabled. It checks the hashes of the new proof records,
spherical inputs and C source, exact matrix positivity, continuous triple and
angular signs, the five weighted pair inequalities and their common cost,
both radial limits at each jump, both infinite rays, the reported strict
endpoints and their decrease. In 37D and 44D it also solves and checks
the finite dual systems. The C checker uses exact dyadic factorization and
Bernstein subdivision with floating-point error bounds. The Python checks
use rationals and outward Arb balls. These results rely on those
implementations and their arithmetic assumptions. They have no formal
proof-assistant verification.

## Files and provenance

* [proofs/](proofs/) supplies the rational angular and radial parameters.
  In each item `poles` contains the two vectors $(e,p)$, outer first.
  `scale`, `credit` and `cost` are $L$, $\kappa$ and $D_r$ in the proof.
  `margin` only describes the numerical search.
* [caps/](caps/) contains the new spherical inputs. Existing ones are
  reused by hash from [contact layers](../contact_layers_20261225/caps/)
  and [the nine-count proof](../nested_counts_37_20261225/caps/).
  The inputs use Bachoc–Vallentin matrices. Their scalar endpoints enter
  only the two dual comparisons.
* The [seed list](seeds.json) gives SHA-256 and paths relative to
  [Chance Kremer / Calistra Labs, ed6b6ad](https://github.com/calistra-labs/calistra-math-proofs/tree/ed6b6ad2b93a44d1bd4b8960de01589a9558e0ce).
  See the [MIT license](../nested_counts_37_20261225/calistra/LICENSE).
  In 13–41D additional inputs started from the largest corresponding
  [previous cap](../contact_layers_20261225/caps/). In 12D and 42–48D the
  new series started from the upstream matrices. Larger caps in 12D and
  42–45D used the 0.501 and 0.50115 intermediates respectively. The
  [transport procedure](../nested_counts_37_20261225/discovery/) uses
  a numerical search followed by the unmodified independent checker.
  Failed certificates are excluded.
* To find the new pole vectors we fixed the spherical matrices and
  $\kappa$, represented each squared norm divided by $\beta$ by a
  second-order cone, and minimized a weighted sum of the two endpoint
  costs. We added violated univariate inequalities at local maxima.
  Some fits needed a positive multiple of an odd monomial in the
  angular polynomial and rescaling before rational verification.
  [moments.py](moments.py) checks the final exact inequalities on the
  entire intervals independently of this search.
* [search.py](search.py) reruns the optional radial optimization from the
  supplied angular inputs, using the [existing cutting-plane method](../nested_counts_37_20261225/search.py).
  The numerical solver uses one more linear inequality for the shared
  triangle cost. Its output always requires proof replay. Dependencies for
  this optional step were NumPy 2.3.5, SciPy 1.17.0 and highspy 1.16.1.
  With a fresh output path, a sample invocation is

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python research/weighted_stars_20261225/search.py 44 /tmp/candidate44.json
cmp /tmp/candidate44.json research/weighted_stars_20261225/proofs/d44.json
```

Solver and platform differences may change the candidate. Reproducing
the numerical search is unnecessary for the proof.
