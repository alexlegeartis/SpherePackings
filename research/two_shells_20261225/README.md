# Unrestricted upper bounds in 84 dimensions

**Later 37D result.** [Nine nested counts](../nested_counts_37_20261225/) lower the 37D endpoint in this release by a further 0.318241%.

**25 December 2026.** The new certificates apply to arbitrary sphere packings. They include 34 two-shell kernels and 50 refinements or extensions of the [one-shell method](../compact_profiles_20261212/). None uses an external neighbor count.

[All bounds and comparisons](BOUNDS.md) · [Proof](PROOF.md) · [Rational inputs](certificates/) · [Results and hashes](results.json) · [Verification log](replay.log)

| Dimensions | Comparison | Result |
| --- | --- | --- |
| 10–15, 17–23, 25–48 | [K. Hashimoto](https://doi.org/10.5281/zenodo.25161938) as listed in [Cohn’s table on 25 December](../cohn_listing_20261225/) | 37 smaller bounds. The median decrease is 0.008839%. The largest is 0.025761% in 37D. |
| 49–50, 52–58 | [Earlier certificates in this repository](../../NUMERICAL_BENCHMARKS49_96.md#certified-results-compared-with-these-numerical-benchmarks) | Nine smaller bounds. The largest decrease is 8.807348% in 55D. |
| 59–96 | [Numerical benchmarks from 2020](../../NUMERICAL_BENCHMARKS49_96.md) | 38 certified upper bounds between 9.22% and 16.26% below the numerical values. |

The snapshot still gives smaller bounds in 9D and 16D. Dimension 24 is exact. In 51D the [earlier certificate](../../verifications/general51_jointp6_20261117/) remains stronger. The last row compares with approximate numerical targets. It does not measure a gain over earlier proofs. The comparisons establish no claim of worldwide priority or endorsement by the external table.

## Replay

Run from this directory in a checkout of the repository. The proof checker imports the adjacent [compact profile verifier](../compact_profiles_20261212/verify.py). It needs only python-flint and standard Python with assertions enabled.

```sh
python -m pip install python-flint==0.9.0
python verify.py 37 55
python verify.py --jobs 4
python tests.py
python catalog.py
```

The full replay checks file hashes, positive semidefiniteness, angular signs, every triangle shape and scale, the radial inequality, both infinite rays and outward-rounded density endpoints. The [tests](tests.py) exercise invalid inputs. The [catalog check](catalog.py) matches the log and comparisons to the underlying tables. It does not rerun external authors’ computations.

## How the search works

The physical inequality for a single shell contains the factor $2h-h^2$. The constraints often bind at contact and again near the outer cutoff, where $h$ is small. The two-shell kernel keeps the contact term and replaces the factor in the outer shell by $2w_0 h-k^2 h^2$. We maximize $w_0$ under a bound on each harmonic and sampled triangle inequalities, then reoptimize the radial polynomial. The [proof](PROOF.md) explains how to verify every mixed triangle between the samples.

In 10D, 11D and 15D we tighten the angular slack and refine the convex profile. In 49D and above we initialize the angular search from 48D and adjust the polynomial in the new dimension. To suppress small spurious positive maxima near $-1$, some candidates add a positive multiple of $t^{2m}(t-1/2)$ and renormalize. The checker verifies the final polynomial directly.

To repeat discovery for one dimension, use a fresh output path. The search uses the [original numerical routines](../compact_profiles_20261212/search.py). The solver can return different candidates on different platforms. Only the exact inputs checked by the verifier support the table.

```sh
python -m pip install numpy==2.5.2 scipy==1.17.0 highspy==1.16.1
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python discover.py 29 candidate29.json
cmp candidate29.json certificates/d29.json
```
