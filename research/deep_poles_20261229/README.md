# Stronger unrestricted upper bounds, 29 December 2026

[42 bounds](BOUNDS.md) · [CSV](bounds.csv) · [JSON](results.json) · [Methods](METHODS.md) · [Replay](#replay) · [Verification log](replay.log)

We improved **29 of the 42** open upper bounds through 48D for the occupied volume fraction of arbitrary sphere packings. The results are computer-assisted and await independent review.

The [preceding project release](../origin16_20261229/results.json) is the baseline for all percentage reductions below. The improved dimensions are 9–13, 15–16, 19–23, 25–37 and 40–43. The table shows 16D and the six largest reductions.

| Dimension | Preceding bound | New upper bound | Reduction |
| ---: | ---: | ---: | ---: |
| 16 | 0.0224272309574409 | 0.0224267588047227 | 0.0021053% |
| 35 | 0.000042282203344323706 | 0.00004083127214677401 | 3.4315411% |
| 34 | 0.00005908037016986775 | 0.00005742896193928152 | 2.7951894% |
| 36 | 0.00002999166084159271 | 0.000029573795674112998 | 1.3932712% |
| 33 | 0.00008122418919806597 | 0.0000804609108558966 | 0.9397180% |
| 25 | 0.0013274077879742495 | 0.001324838366960337 | 0.1935668% |
| 19 | 0.00891112613944252 | 0.008902014661062855 | 0.1022483% |

[Cohn’s table](https://cohn.mit.edu/sphere-packing/#data) listed J. Urban’s 16D upper bound of **0.0224283516313014** on 29 December 2026. The reduction from that value is **0.00710184%**. The [complete table](BOUNDS.md) gives both comparisons for each dimension.

## What changed

**16D.** We used Urban’s criterion, projection, weighted trace estimate and overlap correction. We widened the taper near a right angle from 0.016 to 0.025, added two angular blocks and refitted the local matrices. The [integer](d16/integer.log) and [interval](d16/interval.log) programs both verify the local ceiling of **0.02242678534360524**. The [joint replacement of the origin vector and the radial polynomial](METHODS.md#2-the-16d-certificate) lowers it to **0.0224267588047227**.

**Weighted neighborhoods.** A star consists of a center and its neighbors inside a cutoff. We first checked the matrix for the neighbors and then refitted the vector for the center. This let us keep matrices that satisfy the three-direction constraint even when their old pair coefficients fail. In 34–36D, the effective matrices had degree 18 and cutoffs at cosine 0.59 or 0.60.

**Choosing the weights.** The dual of the radial optimization assigns a price to each distance. For a fixed star and positive coefficients $A,D$, the contribution $2A/M-D/M^2$ is largest at $M=D/A$. The [pricing calculation](pricing.py) reproduces the choice of mass for the leading star in each of 34–36D. In 35D, [updating the prices](METHODS.md#3-pricing-the-weighted-stars) after the first pass made a star with zero budget charge competitive. The reduction grew from about 2.896% to 3.432%.

## What the dual comparisons prove

With the preceding 16D local matrices fixed, allowing a new origin vector and radial coefficients through degree 195 still leaves the quotient above **0.02242722**. The [196 nodes](d16/nodes.json) certify this limit for the [specified comparison](METHODS.md#what-can-the-preceding-local-data-achieve).

In 19D, 26D, 31D and 33–36D, [seven more comparisons](METHODS.md#limits-of-earlier-radial-refits) allow the old stars’ weights and masses to vary with the radial coefficients through degree 135. Each comparison bounds the performance of a particular optimization procedure. It gives no lower bound on packing density.

## Replay

Run from the root of the repository or extracted archive with assertions enabled. Use Python 3.12 or newer, python-flint 0.9.0 and a C11 compiler.

~~~sh
pkg=research/deep_poles_20261229
python -m pip install python-flint==0.9.0
python -B "$pkg/catalog.py"
python -B "$pkg/tests.py"
python -B "$pkg/pricing.py"
python -B "$pkg/verify.py" --jobs 4
python -B "$pkg/sixteen.py" --method quick
~~~

The default verifier fully checks the new rows outside 16D. For a single dimension, use e.g. `python -B "$pkg/verify.py" 35`. The 16D quick check covers the algebra, the rays, the diagonal pieces and the degree-195 comparison. A complete 16D proof also needs the multivariate sign tests.

### Full 16D verification

Use NumPy, C11, C++20 and the pinned [sp2 source](https://github.com/JUrban/sp2/tree/1c2859a5cce0ea4d6d034d2df13ee5efffece8cf). The checkout can be prepared on another machine. The replay itself uses no network. The integer test needs about half a gigabyte of temporary disk space. The following commands include the optional numerical helpers.

~~~sh
python -m pip install numpy
sp2=../sp2-origin16
git clone --filter=blob:none --no-checkout --branch research/solo16 https://github.com/JUrban/sp2.git "$sp2"
git -C "$sp2" sparse-checkout init --cone
git -C "$sp2" sparse-checkout set followup/solo16/universal followup/general16/flat \
    followup/general16/trace followup/general16/varying followup/general16/diamond \
    followup/general16/radial sprint/a19/bv3 sprint/a28/bv3
git -C "$sp2" checkout --detach 1c2859a5cce0ea4d6d034d2df13ee5efffece8cf
python -B "$pkg/sixteen.py" --sp2 "$sp2" --jobs 4 --method both
~~~

[The replay](sixteen.py) reuses the [pinned source manifest](../origin16_20261229/sources.json) and checks the new local input against its own digest. Either method runs a complete proof. The [integer log](d16/integer.log) includes the common preflight, the final quotient and the independent integer tests. The [interval log](d16/interval.log) records the separate upstream interval run on the identical local input. Both upstream programs print the **local** ceiling. The final ratio follows from the separately verified [replacement](d16/origin.json).

Use the full sp2 checkout at the [earlier revision](https://github.com/JUrban/sp2/tree/fcd7f658e7b1b15bf1811608e59fe8775300dc1a) for the inherited [5–7D external crop inequalities](../variable_poles_20261228/EXTERIOR.md).

~~~sh
crop=../sp2-20261228
git clone https://github.com/JUrban/sp2.git "$crop"
git -C "$crop" checkout --detach fcd7f658e7b1b15bf1811608e59fe8775300dc1a
python -B "$pkg/verify.py" --jobs 4 --sp2 "$sp2" --crop-sp2 "$crop" --all
~~~

### Optional numerical experiments

[pricing.py](pricing.py) repeats the dominant-star mass calculation from the stored pilot prices in 34–36D. [The angular search](../wide_stars_20261228/search.py) describes the free-pole model. Discovery depends on solver conditioning, sampling and the correction steps described in [METHODS.md](METHODS.md). The stored rational witnesses suffice for independent verification.

The 16D search can be repeated from the last set of samples. Use a fresh output directory and one BLAS thread. The two generated files matched the released inputs on the development machine. Floating-point results may vary across environments.

~~~sh
python -m pip install scipy cvxopt highspy
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
out=$(mktemp -d)
python -B "$pkg/search16.py" --sp2 "$sp2" "$out/claim.json"
python -B research/origin16_20261229/search.py "$out/claim.json" "$out/origin.json"
cmp "$out/claim.json" "$pkg/d16/claim.json"
cmp "$out/origin.json" "$pkg/d16/origin.json"
~~~

The [catalog](catalog.py) checks all 42 rows and the exact 16D quotient. Its optional argument `--cohn page.html` compares the recorded numbers and references with a saved copy of the dated MIT page. Future revisions may differ. The accompanying [MIT data archive](https://dspace.mit.edu/handle/1721.1/153311) is maintained separately.
