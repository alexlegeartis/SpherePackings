# Compact cyclic profiles for sphere-packing upper bounds

**12 December 2026.** The certificates give strict upper bounds for **unrestricted** packings in 9–23D and 25–48D. They improve all 37 proposal rows of [C. Kremer, *Sphere packing density upper bounds* (2026)](https://github.com/calistra-labs/calistra-math-proofs/blob/ce0972911c3149c4efeb72734eaef8a7f498ef2e/sphere-packing-upper-bounds/replay_endpoints.tsv). The median reduction is **0.884395%**. The largest is **1.603048% in 29D**. Sixteen reductions exceed 1%. These comparisons refer to the pinned endpoints and make no claim of global optimality.

The two additional rows, 9D and 16D, improve the [preceding SpherePackings certificates](https://github.com/alexlegeartis/SpherePackings/blob/1cc7ad4f543d0efdd31a91181884f4fd85186869/RESULTS.json). They have separate neighbor-count inputs. The 8D and 24D controls in the source table are excluded.

[Proof](PROOF.md) · [Results and center densities](results.csv) · [Exact input files](certificates/) · [Replay log](replay.log) · [Endpoint and certificate hashes](results.json)

## Verification

Run from this directory with ordinary Python and assertions enabled. For the 37 Kremer rows the only additional package is python-flint. The verifier recomputes all signs, checks the full triangle and pair domains, then compares the rigorous density enclosure with the displayed strict bound. It also checks that the new bound is smaller than both the decimal and exact binary64 source endpoints.

```sh
python -m pip install python-flint==0.9.0
python verify.py --kremer --jobs 4
python verify.py 29 48
python tests.py
```

For all 39 rows, use the complete repository. The 16D replay also needs NumPy and the existing spherical count package. The 9D proof invokes a published average-degree theorem with no local replay of the external SDP. [Section 3 of the proof](PROOF.md#3-pair-condition-and-shell-costs) identifies the inputs.

```sh
python -m pip install numpy
python verify.py --jobs 4
```

The regression tests include a second Fourier calculation from the monomial transform and deliberate sign, convexity, pair and triangle failures. The archived replay uses CPython 3.12.16, python-flint 0.9.0 and NumPy 2.3.5. No optimization software is required for proof replay.

## How the search works

A low value of the angular polynomial at one helps the pair inequality. There is a second consideration. For an isosceles triangle with squared sides 1, 1 and 1+z, the cyclic condition requires

$$
Q((1-z)/2)+2 h(1+z) Q(\sqrt{1+z}/2)\le0.
$$

An interior maximum of Q close to zero can force the profile to decay too soon. Starting from a Delsarte polynomial, the search adds a linearized penalty for the position of its rightmost interior maximum. Moving this maximum left allows a wider support. The search samples the isosceles condition on a quadratic grid concentrated near the cutoff and constructs a convex piecewise linear exponent with 44 segments. The proof checks every triangle shape and every dilation independently of this heuristic.

With this profile fixed, the search uses a degree-121 Laguerre expansion and a free nonnegative kernel coefficient. It adds linear constraints near the largest pair and Fourier violations, then exports exact rational coefficients. Each file includes the minimum-distance parameter, angular and Laguerre coefficients, profile knots and ordinates, kernel coefficient and total count cost.

[search.py](search.py) starts from [seeds.json](seeds.json), which contains the initial Delsarte fits before the position penalty and the radial scales. The angular fits minimize the coefficient sum subject to sampled cap negativity, with additional constraints at angular maxima. The 37 initial radial scales follow Kremer. The new certificates are independent of the source Gram matrices. The penalty weights in [results.json](results.json) reproduce the selected runs. For example, to generate a fresh numerical candidate in a new file, run

```sh
python -m pip install numpy==2.3.5 scipy==1.17.0 highspy==1.16.1
OPENBLAS_NUM_THREADS=1 python search.py 29 /tmp/packing_candidate_29.json
cmp /tmp/packing_candidate_29.json certificates/d29.json
```

All 39 searches reproduced the archived files byte for byte in the test environment. Solver versions and platforms can affect this step. Only independently verified coefficients support a bound.

## Comparison provenance

The baseline is the proposal subset of the Calistra Labs ledger at commit [ce09729](https://github.com/calistra-labs/calistra-math-proofs/tree/ce0972911c3149c4efeb72734eaef8a7f498ef2e/sphere-packing-upper-bounds). All 37 original certificates passed the upstream C verifier locally. The exact endpoints matched the ledger. To check the table and input hashes using a local checkout at that commit, run `python check_baseline.py /path/to/calistra-math-proofs`. For the upstream replay we used GCC with `-O2 -std=c11 -pedantic-errors -ffp-contract=off -frounding-math`, compiled `sphere-packing-upper-bounds/verify_sp3_v2.c` with `-lm`, and ran it once per proposal file.

## Occupied-density results

The new column gives strict upper bounds. Percent decreases use the unshortened decimal comparison value. The full table also gives [center densities](results.csv).

| Dimension | Baseline | New strict upper | Decrease | Comparator |
|---:|---:|---:|---:|---|
| [9](certificates/d9.json) | 0.190926892 | <0.190916108069910 | 0.005648% | SpherePackings 1cc7ad4 |
| [10](certificates/d10.json) | 0.14324016750753729 | <0.143021592988076 | 0.152593% | Kremer |
| [11](certificates/d11.json) | 0.10655615310453395 | <0.105613776195562 | 0.884395% | Kremer |
| [12](certificates/d12.json) | 0.079338981799903743 | <0.0784925629073958 | 1.066839% | Kremer |
| [13](certificates/d13.json) | 0.059832321740113964 | <0.0593742705544596 | 0.765558% | Kremer |
| [14](certificates/d14.json) | 0.044920990700147184 | <0.0447140474158536 | 0.460683% | Kremer |
| [15](certificates/d15.json) | 0.03366570281594973 | <0.0335653558245324 | 0.298069% | Kremer |
| [16](certificates/d16.json) | 0.024900975 | <0.0248878471037211 | 0.052720% | SpherePackings 1cc7ad4 |
| [17](certificates/d17.json) | 0.017983487021387343 | <0.0179049393745855 | 0.436777% | Kremer |
| [18](certificates/d18.json) | 0.012916004536069451 | <0.0128257670241295 | 0.698649% | Kremer |
| [19](certificates/d19.json) | 0.009204001372399186 | <0.00911355296137446 | 0.982707% | Kremer |
| [20](certificates/d20.json) | 0.006608033199864762 | <0.00654215497544804 | 0.996941% | Kremer |
| [21](certificates/d21.json) | 0.0048269547436143234 | <0.00478444951862646 | 0.880581% | Kremer |
| [22](certificates/d22.json) | 0.0035749080323955644 | <0.00355511100789803 | 0.553777% | Kremer |
| [23](certificates/d23.json) | 0.002590955680626855 | <0.00257848464455465 | 0.481330% | Kremer |
| [25](certificates/d25.json) | 0.0013556056015463784 | <0.00134958777139999 | 0.443922% | Kremer |
| [26](certificates/d26.json) | 0.00095501130600064818 | <0.000949367890527997 | 0.590927% | Kremer |
| [27](certificates/d27.json) | 0.00066922392322419288 | <0.000662358184409341 | 1.025925% | Kremer |
| [28](certificates/d28.json) | 0.00046727334769384223 | <0.000461445411224693 | 1.247222% | Kremer |
| [29](certificates/d29.json) | 0.00033080070520263215 | <0.000325497810416987 | 1.603048% | Kremer |
| [30](certificates/d30.json) | 0.0002375505559620455 | <0.000234292449847463 | 1.371542% | Kremer |
| [31](certificates/d31.json) | 0.00017210433404915676 | <0.000170022876913461 | 1.209416% | Kremer |
| [32](certificates/d32.json) | 0.00012240261849164762 | <0.000121163313076409 | 1.012483% | Kremer |
| [33](certificates/d33.json) | 8.9011136917210458e-05 | <0.0000882857443147647 | 0.814946% | Kremer |
| [34](certificates/d34.json) | 6.3176178910404876e-05 | <0.0000628173094882608 | 0.568045% | Kremer |
| [35](certificates/d35.json) | 4.3737859362565522e-05 | <0.0000435001934964583 | 0.543387% | Kremer |
| [36](certificates/d36.json) | 3.0413299963300233e-05 | <0.0000301668840899418 | 0.810224% | Kremer |
| [37](certificates/d37.json) | 2.0887999118893652e-05 | <0.0000206556272249825 | 1.112466% | Kremer |
| [38](certificates/d38.json) | 1.4502605201565657e-05 | <0.0000142963815166758 | 1.421977% | Kremer |
| [39](certificates/d39.json) | 1.0211376552808777e-05 | <0.0000100650622678509 | 1.432856% | Kremer |
| [40](certificates/d40.json) | 7.304083869094317e-06 | <0.00000721316614188342 | 1.244752% | Kremer |
| [41](certificates/d41.json) | 5.124813726776019e-06 | <0.00000506541822761746 | 1.158979% | Kremer |
| [42](certificates/d42.json) | 3.6171520503231894e-06 | <0.00000357569256772577 | 1.146191% | Kremer |
| [43](certificates/d43.json) | 2.6024976073872626e-06 | <0.00000258046931885615 | 0.846429% | Kremer |
| [44](certificates/d44.json) | 1.8263411402778424e-06 | <0.00000181476527968031 | 0.633828% | Kremer |
| [45](certificates/d45.json) | 1.2602037663717817e-06 | <0.00000125184668547461 | 0.663153% | Kremer |
| [46](certificates/d46.json) | 8.7122467624031644e-07 | <8.60777912687993E-7 | 1.199089% | Kremer |
| [47](certificates/d47.json) | 5.91529137029874e-07 | <5.84600189998077E-7 | 1.171362% | Kremer |
| [48](certificates/d48.json) | 4.066849937192801e-07 | <4.01976281343870E-7 | 1.157828% | Kremer |
