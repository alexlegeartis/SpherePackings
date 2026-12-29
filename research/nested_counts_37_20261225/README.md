# A 37D upper bound from nine neighbor counts

**25 December 2026.** Every sphere packing in 37 dimensions has occupied density **< 0.000020584246696046** and center density **< 362.34584277508**.

[Proof](PROOF.md) · [Results and hashes](result.json) · [Spherical certificates](caps/) · [Radial certificate](radial.json) · [Replay log](replay.log)

| Reference | Density upper bound | Relative decrease |
| --- | ---: | ---: |
| [Hashimoto in Cohn’s 25 December table](../cohn_listing_20261225/) | 0.0000206552844072 | 0.343920% |
| [Earlier two-shell result](../two_shells_20261225/BOUNDS.md) | 0.000020649963325255 | 0.318241% |

The new bound is about 39.23 times the density of the [known 37D packing](../e7_37_section_20261123/). The improvement closes about 0.327% of the earlier project gap. The comparison uses the dated table and makes no claim of worldwide priority.

## What changes near contact

The previous proof treated every near neighbor through a single angular profile. A kissing bound controls only exact contacts. Here we count neighbors out to nine successively larger radii and give the radial polynomial a separate allowance for each count. This lets the proof use the rapid fall in the polynomial just beyond contact. For comparison, one count at cap 0.50080 gave about 0.182% below the external table in exploratory optimization.

| Inner product cap (approx.) | Maximum neighbors used | Inner product cap (approx.) | Maximum neighbors used |
| ---: | ---: | ---: | ---: |
| 0.50022 | 18,513,300 | 0.50125 | 19,385,800 |
| 0.50045 | 18,740,950 | 0.50150 | 19,658,600 |
| 0.50062 | 18,864,120 | 0.50183 | 19,923,850 |
| 0.50080 | 19,121,200 | 0.50212 | 20,182,100 |
| 0.50104 | 19,163,150 | | |

A separate [dual certificate](PROOF.md#4-how-much-freedom-is-left-in-the-radial-polynomial) proves that changing the radial coefficients and costs alone can improve the result by **less than 0.002%** at the same scale, degree, kernel and count constraints. The dual solution assigns large weight to squared distance 1.362814 as well as to the near-contact steps. The [geometry check](PROOF.md#5-a-geometric-obstruction-to-realizing-the-dual-distances) rules out a simultaneous realization of these counts and distances. With at least 18 million neighbors in the innermost interval, **more than 1.75%** of the pairs between them must have normalized squared distance farther than 0.002 from every physical dual node. This restriction is separate from the density proof.

## Reproduce the proofs

Use the repository checkout, an IEEE binary64 C11 compiler available as `cc`, and Python with assertions enabled. No network access or optimizer is required after installing python-flint. From this directory run

```sh
python -m pip install python-flint==0.9.0
python verify.py --jobs 3
python dual.py
python geometry.py
python tests.py
```

The first command after installation replays all nine spherical proofs, the [original angular kernel](../two_shells_20261225/certificates/d37.json), and all radial signs and comparisons. The second solves the dual system using [131 rational nodes](nodes.json). The third verifies the distance obstruction. The tests check input rejection and the half-open count intervals.

## Discovery and attribution

The [unchanged C11 verifier](calistra/bv3_c11_verifier.c) and the original [37D kissing certificate](https://github.com/calistra-labs/calistra-math-proofs/blob/ed6b6ad2b93a44d1bd4b8960de01589a9558e0ce/kissing-upper-bounds/wave4/certs/kissing_d37.cert.json) come from [Chance Kremer / Calistra Labs](https://github.com/calistra-labs/calistra-math-proofs/blob/ed6b6ad2b93a44d1bd4b8960de01589a9558e0ce/kissing-upper-bounds/low-dimensions/src/tools/math-discovery/packing/bv3_c11_verifier.c) under the [MIT license](calistra/LICENSE). The nine inputs adapt that certificate to wider caps. The new density calculation builds on the [16D count method](../../verifications/dim16/widened_reconstruction/) and the [two-shell kernel](../two_shells_20261225/).

The search factors the three-point matrices, then changes their factors to repair pair and triple inequalities at the larger cap. It linearizes those inequalities, solves a regularized least-norm problem on an active set and adds further violations found by subdivision and continuous optimization. The [example](discovery/example.py) uses a temporary instrumented copy of the checker to find points. Only the original checker establishes the count. The gradient helper uses fast floating-point arithmetic exclusively for discovery.

For an optional search replay on Linux, put the linked seed in `kissing_d37.cert.json`. Use a C++ compiler for the gradient helper. The example targets the first cap. Other caps used different step sizes, starting factors and refinement schedules. Floating-point candidates may vary by platform.

```sh
python -m pip install numpy==2.5.2 scipy==1.17.0 highspy==1.16.1 mpmath==1.3.0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python discovery/example.py kissing_d37.cert.json candidate.json
cc -O3 -std=c11 -ffp-contract=off -fno-fast-math calistra/bv3_c11_verifier.c -lm -o check-code
./check-code --cert candidate.json --expect-int 18513300
python search.py candidate-radial.json
cmp candidate-radial.json radial.json
```
