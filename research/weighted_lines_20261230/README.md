# Tightening sphere packing bounds with matrix coefficients

30 December 2026 · [All 96 dimensions](bounds-1-96.csv) · [Strict endpoints and certificates](results.csv) · [Proof](PROOF.md) · [Search](SEARCH.md) · [Replay log](REPLAY.txt)

The second pass lowers **48 unrestricted** and **71 lattice** upper bounds on occupied volume fraction relative to the [first December 30 pass](../natural_upper_20261230/bounds-1-96.csv). Every lattice bound in 25–36D and 49–96D improves again. The largest decrease is **12.6381% in lattice 35D**. The unrestricted improvement is largest in **73D at 0.4261%**.

| Scope | Lowered | Median decrease among improvements | Largest decrease |
| --- | ---: | ---: | ---: |
| Unrestricted 46–48D | 3 | 0.0392% | 0.0600% in 46D |
| Unrestricted 49–96D | 45 | 0.2416% | 0.4261% in 73D |
| Lattice 1–24D | 5 | 1.0276% | 2.3882% in 20D |
| Lattice 25–36D | 12 | 7.8612% | 12.6381% in 35D |
| Lattice 37–48D | 6 | 0.2201% | 0.4244% in 40D |
| Lattice 49–96D | 48 | 0.4746% | 0.6761% in 50D |

The unrestricted dimensions improved here are 46–93. The lattice dimensions are 15, 17, 20–22, 25–36, 40–41, 45–96. Earlier unrestricted bounds remain in 94–96D at the top of the range.

| Example | Previous upper | New strict upper | Decrease |
| --- | ---: | ---: | ---: |
| Lattice 33D | 0.0000583484241265308227 | 0.0000519979419565010511 | 10.8837% |
| Lattice 34D | 0.0000441805937963467912 | 0.0000393462131750284278 | 10.9423% |
| Lattice 35D | 0.0000350080221155944617 | 0.0000305836665329606477 | 12.6381% |
| Lattice 50D | 1.68038369612096105E-7 | 1.66902235839393969E-7 | 0.6761% |
| Unrestricted 49D | 2.81642977898776942E-7 | 2.80524991370704326E-7 | 0.3970% |
| Unrestricted 73D | 3.98167936781510997E-11 | 3.96471203559596686E-11 | 0.4261% |

The comparison is local to the project. These are computer-assisted bounds. There is no claim of worldwide priority, independent peer review or a new optimum. The numerical size of a decrease and the distance to the optimum are different quantities. For example, even after the 35D lattice improvement the quotient of the upper and lower endpoints is about 19.79. The project histories are unchanged.

## Why the bounds improve

* **Harmonic matrices.** For each spherical harmonic degree we use a positive matrix on three powers of the distance to a cutoff. Each degree can respond differently to the two lengths. Multiplying odd-degree features by the length turns the angular expressions into rational functions of squared sides. The unrestricted and lattice tests then share the same cyclic sum. Opposite lattice vectors represent the same line, which removes the odd degrees.
* **Joint classes.** In 15D, 17D, 20–22D and 25–36D the [earlier class inequality](../cyclic_lattice_20261229/joint_classes/PROOF.md) lets a single quadratic form account for correlations within each class modulo twice the lattice. Larger bases, corrections in the eigenbasis and a new fit of the origin rows give the strongest reductions.
* **Verification.** All retained candidates pass the matrix, Fourier, radial and angular tests applicable to them. The check covers continuous domains. Optimization tolerances and sampled angles are absent from the proof.

## Reading the files

The comparison table gives both scopes for every dimension. Columns ending in `_previous` and `_decrease_percent` compare the new result to the first December 30 endpoint. Columns ending in `_before_both` and `_cumulative_decrease_percent` compare it to the [earlier snapshot](../natural_upper_20261230/#data-and-scope), including the earlier research bound in lattice 50D. Each percentage is 100 times one minus the ratio of the new upper endpoint to the reference endpoint. In lattice 33D the second pass saves 10.8837%, bringing the cumulative decrease to 29.2018%.

Status **improved** selects a witness in this directory. The other statuses are inherited. **Research** refers to a first-pass witness, **open** to an earlier bound and **optimum** to a previously established optimum. Lower endpoints are inherited for comparison.

[results.csv](results.csv) lists only improvements, including the relative paths and SHA-256 digests of the witnesses. In its final column the counts for a harmonic proof are the ray cells, finite radial intervals, negative cosine cells for unrestricted packings, nonnegative cosine cells and triangle cells. Joint class counts are the three scalar checks, long pair boxes and cyclic triangle boxes. Counts serve as replay diagnostics.

## Replay

Run from this directory in the project checkout with Python assertions enabled. The proof uses local code and does not require the numerical optimizer or an external proof archive. Tested with Python 3.13, python-flint 0.9.0, NumPy 2.5.4 and SymPy 1.14.

~~~bash
python -m pip install python-flint==0.9.0 numpy sympy
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python test_harmonic.py
python verify.py --tables-only
python verify.py --scope general 49 73
python verify.py --scope lattice 35
python verify.py --jobs 8
~~~

The tables-only command checks the comparisons and certificate hashes. The final command replays every proof. The first-pass witnesses referenced by inherited rows have [separate replay instructions](../natural_upper_20261230/#replay). The joint verifier preserves its original default truncation order. For this pass it uses a higher order from 26D onwards to reduce the error bound on the local radial function.

## Optional refit

[refit.py](refit.py) optimizes a new radial function, origin and mass for fixed angular matrices. The [search notes](SEARCH.md) give the convex problem and conditioning choices. For example, use the following commands with a fresh temporary directory. The last command writes a candidate only after a full proof check. Compare its reported enclosure with the current bound before adopting it.

~~~bash
python -m pip install scipy highspy
work=$(mktemp -d)
git clone https://github.com/JUrban/sp2.git "$work/sp2"
git -C "$work/sp2" checkout --detach fcd7f658e7b1b15bf1811608e59fe8775300dc1a
python -B refit.py general 52 --sp2 "$work/sp2" --degree 131 --out "$work/new52.json"
~~~
