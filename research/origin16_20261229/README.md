# A stronger unrestricted sphere-packing bound in 16D

**29 December 2026** · [Proof and comparison class](PROOF.md) · [Local certificate](claim.json) · [Final coefficients](origin.json) · [42 upper bounds](results.json)

This first 29 December certificate supplies the baseline for the [later 16D result](../deep_poles_20261229/METHODS.md#2-the-16d-certificate), which gives **Δ₁₆ < 0.0224267588047227**. The later proof reuses the verifier and source manifest in this directory.

For arbitrary packings of congruent balls in $\mathbb R^{16}$, the fraction of space occupied satisfies

$$
\Delta_{16}\le\frac{1543183633811422683262969223}{68808478261977625539608815050}
<\mathbf{0.0224272309574409}.
$$

| Comparison | Density ceiling | Decrease to the new ceiling |
| --- | ---: | ---: |
| [Project on 28 December](../wide_stars_20261228/results.json) | 0.02299401389997333 | 2.464915% |
| [Cohn's unrestricted table][cohn] on 29 December, J. Urban | 0.0224283516313014 | 0.00499668% |

The decreases are rounded down. The comparison with [Urban's exact quotient][source]
also exceeds 0.00499668%. The 16D row was the only one of the 42 open
unrestricted rows through dimension 48 citing reference 38 for its upper
bound. The other 41 cite reference 27. The [updated index](results.json)
retains those 41 project bounds and records the displayed MIT endpoints.
For the table see H. Cohn, *Table of sphere packing density bounds*,
[MIT archive][archive]. This is a local research result awaiting external
review. The exact lattice result in 16D is a separate question.

## What changes the bound

We use J. Urban's projected spherical certificate, weighted common-neighbor
bound, four-point overlap correction and triangle tests. We changed the
short-edge threshold and the width allowed for sharing the contribution
of a long edge, increased the number of projection rows from four to six
and optimized new local matrices. The resulting [degree-83 certificate](claim.json)
already gives **<0.02242725757575777**. Keeping the neighbor blocks fixed,
we then jointly varied the center row and column of the degree-zero block
and the radial function through degree 115. The [replacement](origin.json)
lowers the bound to **<0.0224272309574409**.

The [finite dual argument](PROOF.md#3-a-limit-on-refitting-urbans-original-data)
shows why changing the local input matters. With Urban's original local
matrices, his radial comparison constraints and scale, even a free origin
row and a radial polynomial of degree up to 155 give a quotient **above
0.02242833**. This only bounds the specified search method.

## Replay

The proof checks do not need an optimizer. The quick checks use Python
and python-flint. Run the following from the repository root.

~~~sh
pkg=research/origin16_20261229
python -m pip install python-flint==0.9.0 numpy
python -B "$pkg/catalog.py"
python -B "$pkg/tests.py"
python -B "$pkg/check.py"
~~~

The catalog checks the exact ratio, input digests and comparisons. A saved
copy of [Cohn's page][cohn] from 29 December may be supplied with
`--cohn /path/to/table.html`. The quick algebraic checks cover Gram
matrices, the projection Schur complement and every one-variable inequality.
A complete density proof also requires the multivariate tests below.

Use the [pinned sp2 checkout][sp2]. The following sparse checkout includes
the optional numerical helpers. An existing checkout containing these
files works as well.

~~~sh
sp2=../sp2-origin16
git clone --filter=blob:none --no-checkout --branch research/solo16 https://github.com/JUrban/sp2.git "$sp2"
git -C "$sp2" sparse-checkout init --cone
git -C "$sp2" sparse-checkout set followup/solo16/universal followup/general16/flat \
    followup/general16/trace followup/general16/varying followup/general16/diamond \
    followup/general16/radial sprint/a19/bv3 sprint/a28/bv3
git -C "$sp2" checkout --detach 1c2859a5cce0ea4d6d034d2df13ee5efffece8cf
python -B "$pkg/replay.py" --sp2 "$sp2" --jobs 4
~~~

[replay.py](replay.py) checks [27 file digests](sources.json) and stages a
temporary copy from the two repositories. It takes the [Calistra Labs C11
checker](../nested_counts_37_20261225/calistra/) from this repository.
The staging process leaves the source checkout unchanged. It reproduces
the trace and overlap checks, matches the embedded projection and the exact
reference quotient against the upstream files, and runs [control.py](control.py)
and both triangle verifiers. It also checks the replacement again with the
upstream radial routine after substituting the new origin. The local and
final quotients printed by the verifier refer to the two different steps.

Use ordinary Python with assertions enabled, `cc`, `c++` and `g++` with C11,
C++20 and 128-bit integer support. The [upstream requirements][verifiers]
include little-endian IEEE binary64 with gradual underflow and correctly
rounded arithmetic and square root. Allow about 1 GiB of temporary space.
Both full runs passed on Linux x86-64. Their verifiers use different
arithmetic and share the same mathematical reduction.

| Option for `--method` | Scope | Recorded run |
| --- | --- | --- |
| `both` (default) | All checks below | Run the two full methods in sequence |
| `interval` | Rational checks, Bernstein subdivision and outward intervals | [20 workers](interval.log) |
| `integer` | Second implementation using integer enclosures and subdivision | [32 workers](integer.log) |
| `preflight` | Dependency, parameter, dual and radial checks only | Skips multivariate verification |

## Optional numerical reproduction

The search used a sampled semidefinite program and repeated separation of
candidate maxima. In addition to smooth maxima we sampled the overlap cutoff
at $d=1.0045$ with $r=s=1$. The search grid alone cannot establish the
triangle inequalities. [samples.npz](samples.npz) contains the final 1,115
short and 2,788 long triangle samples, 176 diagonal parameters and 1,318
radial and Fourier samples. [local_search.py](local_search.py) repeats the
last optimization on those samples using this repository's Laguerre,
Gegenbauer and projected-kernel routines, the sp2 block solver and its
overlap function.

[search.py](search.py) then writes $B=RR^\top/(2N)$ in the unscaled
variables and parameterizes the origin vector by $c=Rv$. Its contribution
to the quotient numerator is at least $\|v\|^2$. After normalizing $Q(0)$,
the code handles the resulting quadratic perspective with linear tangent
cuts. It rounds the vector first, computes the Schur cost exactly and tests
the resulting polynomials. The proof uses the stored integers regardless
of solver tolerances or floating-point reproducibility.

The [recorded run](discovery.log) reproduced both JSON files byte for byte
with Python 3.13.12, NumPy 2.5.4, SciPy 1.18.1, CVXOPT 1.3.3, highspy 1.15.1
and python-flint 0.9.0. Other numerical libraries and platforms can produce
different proposals.

~~~sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m pip install scipy cvxopt highspy
out=$(mktemp -d)
python -B "$pkg/local_search.py" --sp2 "$sp2" "$out/claim.json"
cmp "$pkg/claim.json" "$out/claim.json"
python -B "$pkg/search.py" "$out/claim.json" "$out/origin.json"
cmp "$pkg/origin.json" "$out/origin.json"
~~~

[cohn]: https://cohn.mit.edu/sphere-packing/#data
[archive]: https://dspace.mit.edu/handle/1721.1/153311
[source]: https://github.com/JUrban/sp2/tree/1c2859a5cce0ea4d6d034d2df13ee5efffece8cf/followup/general16/flat
[sp2]: https://github.com/JUrban/sp2/tree/1c2859a5cce0ea4d6d034d2df13ee5efffece8cf
[verifiers]: https://github.com/JUrban/sp2/blob/1c2859a5cce0ea4d6d034d2df13ee5efffece8cf/followup/solo16/universal/README.md
