# Alternative layers in 39D and mixed normals in 86–89D

30 December 2026 · [Original research log](https://github.com/alexlegeartis/SpherePackings/blob/9eb9ca66d7c6a0ad017e519c9a32eb2ab6613f1c/research/packing_alternatives_20261230/README.md) · [Research catalog](../CATALOG.md) · [Current bounds](../../BOUNDS.md)

These searches leave the [general](../../records/chronology.csv) and [lattice](../../records/lattice-lower.csv) lower bounds at revision 4c89a2f unchanged.

## 39D

With four E₇ blocks and A₁₁, the original scales, period H ⊕ 2A₁₁ and all 131,072 labels, a strict gain requires 5,757 sites. A gain above 1% requires 5,814. The [level tests](LEVELS.md) give the following bounds.

| Allowed levels | Occupied sites at most |
|:--|--:|
| Any three | 5,677 |
| Any four | 5,746 |
| Any of the twelve | 6,977 |

A gain over 1% requires at least 68 sites outside any four levels. Of the 38 five-level types, 16 pass the count tests. The largest remaining ceiling of 6,473 is for levels 0, 1, 3, 6, 9. The [log](levels.txt) gives formal populations. Their geometric feasibility remains open.

The [root simplex check](ROOTS.md) covers all 2⁴¹ half-integral shifts locally. Nine or more neighbors in a root simplex have identical doubled labels. The [preceding study](../mixed_neighbors39_20261229/A11.md) explains why the restriction opposite a six-clique needs at least three sites on the opposite side.

## 86–89D

The [MW92 search](MW.md) extends eight orbits to 300. In 88D and 89D the simplex diameter guarantee gives no improvement in this set. The 86D and 87D computations restrict pairwise inner products and use one new normal.

## Replay

Run here with Bash, Python 3.10+, NumPy, SciPy, SymPy, Node.js, G++ with C++17 and OpenMP, and diff. Adjacent project directories supply data and routines.

~~~sh
OMP_NUM_THREADS=12 bash replay.sh
~~~

For the 39D level bound alone, run `python -B levels.py` with NumPy. The checks use the stored [coefficients](weights.json) and [orbit representatives](orbits.json). They do not repeat the search for these inputs.
