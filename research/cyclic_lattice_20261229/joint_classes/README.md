# Lattice packing bounds from common output classes

The [proof](PROOF.md) gives **unconditional upper bounds** for all full rank lattices in ten dimensions. The [23D obstruction](LIMIT.md) shows why even a strengthened version of this method cannot reach the record on its own. No new dimension is proved optimal here. These are computer-assisted research results, without a claim of priority, independent review or formal verification.

A short pair $x,y$ produces $x+y,x-y$ in the same class modulo twice the lattice. If several pairs have the same short output, all their other outputs are in that class. We sum weighted vectors over the entire class before taking squared norms. The cross terms compare different representations and their angles. The inverse map by half-sums and half-differences expresses these terms in the cyclic inequalities.

## Ordinary packing density

All bounds use the volume fraction occupied by the balls. The lower column is the [reference density prefix](../results.csv) of the known construction. The comparison column uses the earlier cyclic certificates in this repository. Only the new upper column is a theorem of this calculation. Its decimals are rounded strictly upwards. The last column is the relative decrease from the previous upper bound.

| Dimension | Lower prefix | Previous upper | New upper | Decrease |
|---:|---:|---:|---:|---:|
| 13 | 0.0292084309281079 | 0.04017146278516134 | 0.03901594730502210 | 2.876% |
| 14 | 0.0216240960824471 | 0.02835323918213151 | 0.02781820207340788 | 1.887% |
| 15 | 0.0168575706567626 | 0.02029141957074882 | 0.02011817275081022 | 0.854% |
| 17 | 0.0088113191823211 | 0.01076890078527797 | 0.01044989720605097 | 2.962% |
| 18 | 0.0059283687184694 | 0.00811713233425704 | 0.00763832266598294 | 5.899% |
| 19 | 0.0041208062797686 | 0.00618964935369609 | 0.00577196462784263 | 6.748% |
| 20 | 0.0032258614237517 | 0.00488942714621154 | 0.00450321931630677 | 7.899% |
| 21 | 0.0024658847115024 | 0.00386171602901514 | 0.00356334859319333 | 7.726% |
| 22 | 0.0021276601452758 | 0.00294606457118747 | 0.00283682461887777 | 3.708% |
| 23 | 0.0019053281934260 | 0.00226205713913730 | 0.00223789998585768 | 1.068% |

The [CSV](results.csv) also gives the remaining relative gap. The best 23D upper bound here is about **17.455%** above the known packing. It applies without integrality, perfection, design or spectral gap assumptions. It concerns lattice packings only.

### Two checks on the effect of class constraints

For 23D the following records use the same radial degree 125, $S=18$, global harmonic orders up to 18, $k=9$, five short and five long features per class, $\tau=0.85$ and taper power four.

| Class constraints | Upper bound |
|---|---:|
| [Lengths only](certificates/radial23.json) | 0.00225518825401636 |
| [Lengths and angles](certificates/n23.json) | 0.00223789998585768 |
| [Lengths, angles and occupancy reduction](certificates/occupied23.json) | 0.00223793288454741 |

The second certificate improves on the first by about 0.77%. These values compare particular feasible certificates. The additional option in the third search gave no further certified improvement. That record blends a trial with the occupancy terms and the second record in the ratio 1 to 9, then verifies all inequalities again. The stronger formulation also permits setting the optional coefficients to zero.

### Why the 23D target remains out of reach here

Both [old formal examples](../windows23/BARRIER.md) violate the new class constraints. New formal weights nevertheless pass all even angular orders and the full radial test in [the specified criterion](LIMIT.md). One example matches every length count and length pair count using integer profiles for all 8,388,607 nonzero classes. The support of the class features is restricted to squared lengths below 11.5.

* For **center density** the target is $1/2$. This method gives bounds strictly above $0.512482$ even with those profiles. Multiply by the unit ball volume to compare with the table.
* For **window counts** the direct upper bound is at least 1,509,081. Proving at most 4,242 in the $0.020$ window would have sufficed by the [rounding argument](../windows23/README.md).

The profiles carry counts. They do not specify simultaneous directions for all lines. A restriction on the geometry of three or more lines in a common class could therefore give information unavailable to this criterion.

## Reproduction

Run from this directory using Python 3.10+ and NumPy. Keep the parent directory and its `windows23` subdirectory. Assertions must be enabled.

```sh
sh verify.sh
# Or choose an interpreter and the number of workers
PYTHON=/path/to/python JOBS=4 sh verify.sh
# Individual checks
python3 -B verify_joint.py certificates/n23.json
python3 -B check_witnesses.py
python3 -B check_limit.py
# Optional algebra cross-check
python3 -B test_expansion.py
```

[REPLAY.txt](REPLAY.txt) contains the expected output. The first stage rechecks all ten new bounds and two controls. The comparison values are read from the previous CSV. Use [the previous verification script](../verify.sh) to recheck the previous certificates separately. The optional algebra cross-check compares direct evaluations of the class forms and their expanded polynomials at rational points. The second stage gives explicit negative directions for both old formal examples. The third verifies all three new obstructions including their Fourier signs and angular tails.

### Numerical search

The optional search code uses NumPy, SciPy, CVXPY and Clarabel. Verification has no dependency on the optimizer. These commands illustrate the search from scratch and write trial files in the working directory.

```sh
KM=5 KN=5 POWER=4 ITER=22 python3 find_joint.py 23 125 9 9 18 85 trial
python3 verify_joint.py trial.json
python3 find_limit.py limit
python3 find_limit.py chord
python3 find_limit.py distribution
python3 check_limit.py proposed-limit.json proposed-chord.json proposed-distribution.json
```

[find_joint.py](find_joint.py) solves sampled semidefinite problems, searches for local violations and adds constraint points. Arguments give the dimension, Laguerre degree, $k,p,S$, width in hundredths and output stem. `CANG=0` omits the angle block, `OCC=1` adds the occupancy reduction. `START=trial.npz` reuses a grid. [polish_joint.py](polish_joint.py) accepts two stems and attempts small corrections for trials with both class forms and no occupancy reduction. [export_joint.py](export_joint.py) converts proposals to integer JSON. Some trials need repeated refinement or a positive `PAD`, and a sampled solution can fail verification. The supplied [integer certificates](certificates/) are sufficient for replay.

[find_limit.py](find_limit.py) starts from four fixed short counts and searches for dual examples. [fit_distribution.py](fit_distribution.py) restores exact counts in the last example. All three stored files were regenerated byte for byte with NumPy 2.0.2, SciPy 1.13.1 and CVXPY 1.6.3 in the search environment. Different solver versions can give different results.
