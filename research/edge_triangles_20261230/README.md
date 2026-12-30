# Triangles sharing an edge in arbitrary sphere packings

The [following study](../common_neighbors_20261230/) strengthens the weighted count, treats both scopes and provides the [current table](../common_neighbors_20261230/bounds-1-96.csv).

30 December 2026 · [Shared-edge table](bounds-1-96.csv) · [Paired comparisons](pairs.csv) · [Proof](PROOF.md) · [Control class](CONTROL.md) · [Search](SEARCH.md) · [Replay log](REPLAY.txt)

The strict upper bounds on occupied volume fraction decrease in **all 48 unrestricted dimensions from 46 through 93** relative to the [previous pass](../weighted_lines_20261230/bounds-1-96.csv). The median decrease is **0.05017%** and the largest is **0.21180% in 69D**. The unrestricted bounds outside this range, all lattice-only entries and the lower bounds are carried forward.

**In 24 dimensions the best certificate uses the shared-edge inequality.** In the other 24 the old cyclic test suffices. The two effects can be distinguished in the data.

| Dimension | Previous upper | Best control | New strict upper | Total decrease | Decrease vs control |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 49 | 2.80524991370704326E-7 | 2.80421383775263036E-7 | 2.80421383775263036E-7 | 0.03693% | 0 |
| 51 | 1.36970258470497422E-7 | 1.36892502223692943E-7 | 1.36881005004077407E-7 | 0.06516% | 0.00840% |
| 63 | 1.66825504711384801E-9 | 1.66683613920625470E-9 | 1.66647196871733785E-9 | 0.10688% | 0.02185% |
| 67 | 3.90535535770704188E-10 | 3.90068515601943892E-10 | 3.89984960265959373E-10 | 0.14098% | 0.02142% |
| 69 | 1.80644284657997713E-10 | 1.80268249794674671E-10 | 1.80261671442303853E-10 | 0.21180% | 0.00365% |
| 76 | 1.34292525697416536E-11 | 1.34290835648285865E-11 | 1.34257933145862283E-11 | 0.02576% | 0.02450% |
| 90 | 6.82249912076073594E-14 | 6.81660565452173340E-14 | 6.81607609657259243E-14 | 0.09414% | 0.00777% |

The shared-edge wins are **46, 50–56, 60–61, 63–69, 71–73, 76, 80–81 and 90D**. Among these 24 the median additional decrease relative to the best control is **0.00209%**. The largest additional decrease occurs in 76D. In 69D most of the total decrease also occurs in the control.

## The geometric change

For a fixed segment $AB$, triangles $ABX$ and $ABY$ in a packing are constrained by $|X-Y|\ge1$ in units of the minimum distance. If $v,w,d$ are the squared lengths $AX^2,BX^2,AB^2$, the squared distance of $X$ to the midpoint is $(v+w)/2-d/4$. Thus the common neighbors with bounded average squared length lie in a known ball. Spherical code bounds control their number. Summing these bounds in layers gives a budget for all triangles along the edge, with weights depending on the mean and difference of the two squared lengths.

An individual triangle may then have a positive cyclic sum. For example, the [51D witness](main/relaxed/n51.json) includes a triangle with squared lengths $1,1.358459941936,1.358459941936$. Its old cyclic sum is about $2.22718\cdot10^{-6}$ before multiplication by the mass. The positive sign is checked exactly. The new radial test pays for all such contributions using both orientations of each edge. This extends an [earlier long-edge argument](../origin16_20261229/PROOF.md) to weighted sums along supported edges of the [harmonic construction](../weighted_lines_20261230/PROOF.md).

## How strong is the comparison?

* **Numerical search.** The main comparison improved 43 dimensions. We ran follow-ups on the five remaining dimensions and refined small radial gaps. The [62 retained pairs](pairs.csv) include both arms and all losses. In particular 49D favors the ordinary proof. Raising the radial degree to 151 then lowered 46 of the 48 endpoints further. The earlier degrees still win in 50D and 58D.
* **Necessity for a given witness.** Every shared-edge certificate has an explicit positive triangle. Files that pass the old check after discarding all prices are counted as ordinary harmonic proofs even if they came from the relaxed arm.
* **Excluding purely radial explanations.** In each of the 24 winning dimensions a [finite dual proof](CONTROL.md) bounds every nonnegative mixture of the previous and retained ordinary lists of angular matrices. The origin vector, mass, Schur cost and radial coefficients may all vary. We certify the comparison at the previous degree and again through degree 151 with the original scale, support and powers. In 76D the new endpoint is at least **0.02430% below the degree-151 floor** for this class. These floors constrain values of the specified upper-bound formula. They have no bearing on the lower-bound constructions.

The angular matrices in the relaxed search can change. The comparison leaves open stronger results with other angular matrices satisfying the old test. The scope is local to this project. The computations make no claim of worldwide priority, independent peer review or a new optimum. The gap to known constructions can still be large. For example the ratio of upper to lower endpoints in 76D is about 6556.

## Files

* [bounds-1-96.csv](bounds-1-96.csv) gives both scopes. The column general_same_degree uses the initial radial degree in each dimension. The final general_upper also considers the degree-151 fits. The control is the minimum of the previous upper and all retained ordinary upper endpoints. Percentages use $100(1-U_{\rm new}/U_{\rm reference})$. A blank comparison means the corresponding control was outside the search or the dual claim is absent.
* [results.csv](results.csv) identifies 200 upper certificates, their SHA-256 digests and subdivision counts. The first 124 are full files. The 76 degree-151 files specify a source and replace only its Laguerre coefficients, mass, origin column and Schur cost. The verifier checks the source choice and the complete reconstructed witness. The cell counts are the two rays together, finite radial intervals, negative and nonnegative angular boxes, and cyclic boxes. A shared-edge record prepends the number of spherical count certificates.
* [limits.csv](limits.csv) records the two dual floors for each shared-edge win, the node file digests and the digests of the previous matrices' source files. Decimal floors round down. Strict upper endpoints round up.
* [SEARCH.md](SEARCH.md) describes the optional optimizer, how choices were made, numerical failures and the control design. The registered histories have not changed.

## Replay

Run from this directory with assertions enabled. Verification uses local files only. Tested with Python 3.13, python-flint 0.9.0, NumPy 2.5.4 and SymPy 1.14.0.

~~~bash
python -m pip install python-flint==0.9.0 numpy sympy
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python test_edge.py
python verify.py --tables-only
python verify.py 51 76
python verify.py --jobs 8
~~~

The tables-only check validates consistency and digests. The other verification commands recompute the indicated inequalities. The optional flag --write regenerates all four CSVs after a full proof run.
