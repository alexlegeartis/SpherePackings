# Upper bounds for sphere packing in dimensions 1–96

The [second pass](../weighted_lines_20261230/) builds on this snapshot. Its [combined table](../weighted_lines_20261230/bounds-1-96.csv) includes the tighter bounds from both passes.

30 December 2026 · [Proof](PROOF.md) · [All 96 dimensions](bounds-1-96.csv) · [133 new upper bounds and witnesses](results.csv) · [Prior bounds](baseline.csv)

This research package lowers 51 unrestricted bounds and 82 lattice bounds relative to the project snapshot. The comparisons use ordinary occupied volume fraction. All 82 lattice dimensions marked open in that snapshot improve. The 39 open unrestricted rows in 9–23D and 25–48D retain their previous bounds. **No new optimum follows.** The calculations are computer-assisted. They have not been independently reviewed or formally verified. The historical registries remain unchanged.

| Scope | Dimensions | Improved | Median decrease | Largest decrease |
|---|---|---:|---:|---:|
| Unrestricted | 5–7 | 3 | 0.00000500% | 0.0000499% in 7D |
| Unrestricted | 49–96 | 48 | 0.002308% | 0.015295% in 94D |
| Lattice | 13–15 and 17–23 | 10 | 0.001172% | 0.38674% in 15D |
| Lattice | 25–48 | 24 | 0.52232% | 20.55529% in 33D |
| Lattice | 49–96 | 48 | 7.26153% | 15.53033% in 49D |

The denominator for a decrease is the prior upper bound. The ratio of the new upper bound to the construction density measures how much uncertainty remains. In lattice 33D, for example, the new bound of 0.0000583484241265308227 is still about 13.56 times the listed lower bound. The smallest general change is in 51D, from 1.370058858577721e-7 to 1.37005885184040509e-7.

## Where the improvement comes from

* **Lattice 45–46D and 49–96D.** Identify opposite vectors. One even polynomial on the sphere and a convex piecewise linear profile suffice in all 50 dimensions. The sign proof uses only a triangular two-variable region. The same radial test then applies in every dimension. These witnesses have no external geometry dependency.
* **Lattice 13–15D, 17–23D and 25–36D.** The [joint class method](../cyclic_lattice_20261229/joint_classes/PROOF.md) controls pairs of outputs in a common class modulo twice the lattice. The 25–36D range benefits most from this transfer. The two constant harmonics admit a small joint optimization of their origin rows. [schur.py](schur.py) rounds each top entry to the first strictly feasible integer. The verifier repeats the complete polynomial tests.
* **Lattice 37–44D and 47–48D.** Several powers describe a short line. Six proofs also use a linear combination of elementary class counts. A short enough line excludes all other lines through a prescribed larger radius in its class. This lets the radial function be positive on some small intervals for a controlled cost.
* **Unrestricted 49–96D.** Higher radial degrees and changes to the angular objective sharpen the compact bounds. All 48 results use the same normalization as [Urban's second sprint](https://github.com/JUrban/sp2/tree/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/sprint/a18). Three witnesses retain two shells and 51D retains the three-power angular proof. The other 44 use one shell.
* **Unrestricted 5–7D.** A tighter rational angle estimate gives exterior fractions of 8.57, 81.35 and 925.5 millionths. The crop and flag inputs are inherited from the [exterior volume argument](../variable_poles_20261228/EXTERIOR.md).

## Data and scope

The baseline is the last row per dimension of the four density histories in [SpherePackings at 96dd3d2](https://github.com/alexlegeartis/SpherePackings/tree/96dd3d2844668bfc600ca7cb8d98273dbeb5fb3e/records). The exact upper columns are the rational endpoints in those files. In lattice 50D the comparison uses the stronger [research bound](../lattice50_independent_20261117/README.md) of 1.75102693e-7. The registered value is 1.986791958752341e-7. The new value is 1.68038369612096105e-7.

* [bounds-1-96.csv](bounds-1-96.csv) retains the prior lower endpoints and provides a new comparison for each scope. Status **research** means a new witness here, **optimum** is inherited from the snapshot, and **open** means the prior bound remains. Lower endpoints and inherited optimum labels are comparison data.
* [results.csv](results.csv) gives a strict upper decimal, witness path and SHA-256 for each improvement. Each new endpoint is checked against the exact registered rational. The table does not assert global priority.
* The last column gives the counts reported by the verifier. For compact kernels the sequence is triangle cells, ray cells and pair intervals. For plane kernels it is cap nodes, triangle nodes, ray cells and pair intervals. For joint classes it is the three scalar checks, long boxes and triangle boxes. For exterior proofs it is the two interval cover counts. Only proof coverage and signs are used for the inequalities.

## Replay

The [complete replay](REPLAY.txt) covers all 133 results. The [crop replay](CROPS.txt) records the supplementary 5–7D tests. All 50 single-polynomial lattice witnesses were regenerated byte for byte with the numerical setup used here.

Run from this directory in the project checkout with assertions enabled. Tested with Python 3.13, python-flint 0.9.0, NumPy 2.5.4 and SymPy 1.14. For a quick local check of the even kernels, including all 49–96D lattice results, use Bash and the following commands.

```bash
python -m pip install python-flint==0.9.0 numpy sympy
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python tables.py
python replay.py --scope lattice --jobs 8 45 46 {49..96}
python replay.py --scope lattice 33
```

The general 5–7D proof imports two hash-checked files in Urban's sp2 checkout. Ten lattice plane proofs use the tensor sign test in Zubrilina's archive. The verifier checks the archive digest before import. All other witnesses replay using only the project checkout and the Python dependencies. General 51D recomputes 53,227 angular leaves and can take several minutes.

```bash
work=$(mktemp -d)
git clone https://github.com/JUrban/sp2.git "$work/sp2"
git -C "$work/sp2" checkout --detach fcd7f658e7b1b15bf1811608e59fe8775300dc1a
curl --fail --location https://raw.githubusercontent.com/AstroNinja389/sphere-packings/7b63ee2094b7489aea3da83349c547c8da4cb388/proofs/n25-48-proofs-r9.zip -o "$work/r9.zip"
python -B replay.py --sp2 "$work/sp2" --r9 "$work/r9.zip" --jobs 12 --receipts "$work/proofs"
python -B tables.py --receipts "$work/proofs" --check-git
python -B ../variable_poles_20261228/crops.py "$work/sp2" --jobs 4
```

The last command checks the separate crop dependencies. The optional Git check requires the baseline commit in local history. To run one result, choose the scope and dimension and supply only the external input needed for that result. The proof does not run a numerical solver.

## Discovery

The numerical searches use [Urban's weighted Fekete interpolation](https://github.com/JUrban/sp2/tree/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/sprint/a18), the [compact profile search](../compact_profiles_20261212/search.py) and the [joint class search](../cyclic_lattice_20261229/joint_classes/find_joint.py). Initial plane data come from [the November project refits](../../verifications/lattice/joint_fourier_plane_20261122/), [44D](../../verifications/lattice/dim44_joint_origin_refit_20261201/) and [Zubrilina's frozen archive](https://github.com/AstroNinja389/sphere-packings/tree/7b63ee2094b7489aea3da83349c547c8da4cb388/proofs). The angular tests are repeated on the actual matrices. Discovery is optional.

[discover_lines.py](discover_lines.py) implements the 50 single-polynomial lattice searches. It first minimizes the sum of even coefficients and then penalizes the position of the final interior maximum. In 46 cases the next step linearizes the logarithm of the isosceles profile constraint near the outer contact. This balances the value of the angular polynomial at 1 against the radial correction that remains available near the cutoff. The [parameters](line-parameters.csv) specify the selected weights, degrees and margins. An optimization run may vary with the LP solver. The rational files and the sign checks define the results.

```bash
python -m pip install scipy highspy
python -B discover_lines.py 49 --sp2 "$work/sp2" --out "$work/new49.json"
```

The origin refits use quadratic minimization with linear sampled scalar constraints. The radial refits for several powers use supporting planes for the quadratic-over-linear Schur cost. Those sampled problems supply only proposals. All retained witnesses must pass full-domain verification.
