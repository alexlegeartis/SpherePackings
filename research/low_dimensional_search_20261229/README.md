# Low-dimensional sphere packings, 29 December 2026

**No improved unrestricted density.** The search produced two exact finite optima, a sharp real translation bound, exclusions for independently varying scales, and a local rigidity result. The bounds here are on **center density**, prior to multiplication by the unit-ball volume. Comparisons use [Cohn's packing data](https://dspace.mit.edu/handle/1721.1/153311) and the [project table](../../LOWER_BOUNDS_1_96.md).

| Dimension | Search family | Result |
|---|---|---|
| 9 | Four triangular periods and one line, all sixth-period residues | Exact maximum 9 sites at the original scale. A strict record would need 13. Independent stretches cannot beat the record with 18 or fewer sites. |
| 10 | Five triangular periods, all $36^5$ residue words available | Exact maximum 18 sites at the original scale. All maximizers reduce to a single ternary code up to isometries. Independent stretches cannot beat the record with 30 or fewer sites. |
| 11 | Two levels of independent 10D motifs with arbitrary relative translations | No improvement. For full 18-site layers the best minimum squared horizontal separation across layers is exactly $10/9$ when the squared packing minimum is 2. |
| 12 | Arbitrary whole hexacode cosets with ternary labels and quaternary offsets | Exact optimum $1/27$ over all radii. At cost 6 the proposed record needs 65 cosets and the bound is 63. |
| 13–16 | The preceding whole cosets on normal lattices with spacing at least one ball radius and the specified covolume bounds | Below the comparison in each dimension, including aperiodic choices of cosets. |
| 18 | A six-coset Leech section with density 99.3495% of the comparison | Strict local maximum in each fixed finite supercell. |

[The layer proofs](layers.md) give the Fourier bounds, the exhaustive graph reductions and the continuous translation argument. [The hexacode proof](hexacode.md) describes the joint quotient and the additional spacing assumption. [The 18D proof](section18.md) details the integer contact checks and the argument for arbitrary finite periods.

## Reproduce the proofs

From this directory, with Python 3.10 or later, NumPy and GNU C++17 with OpenMP, run

```sh
python3 -B verify.py
```

The runner builds in a temporary directory. The programs use exact arithmetic for all certificate decisions. In 18D a proposed inverse is rounded and then verified by an integer identity. No optimizer is required to replay the results.

## Separate search in dimensions 17–23

[scout.py](scout.py) and [scout.cpp](scout.cpp) are a discovery tool. The following counts are from the default run. No score above the comparison value was found. The scores are estimates for choosing candidates to check. Only the six-coset 18D configuration above is used in the rigidity proof.

| Dimension | Normal rank | Gram matrices | Evaluations | Observed score |
|---|---:|---:|---:|---|
| 23 | 1 | 99 | 99 | Match, determinant 6 and 2 translates |
| 22 | 2 | 1,710 | 1,710 | Match, determinant 12 and 3 translates |
| 21 | 3 | 9 | 10 | Match, determinant 36 and 4 translates |
| 20 | 4 | 45 | 68 | Match, determinant 125 and 5 translates |
| 19 | 5 | 320 | 612 | Match, determinant 300 and 6 translates |
| 18 | 6 | 5,003 | 9,976 | No candidate above 0.99999 of target |
| 17 | 7 | 4,882 | 9,734 | Match, determinant 256 and 1 translate |

For ranks one and two the score uses just the abstract normal form. The input ranges are even diagonal entries from 4 to 200 in rank one, and from 4 to 40 in rank two with reduced off-diagonal entries. For the other ranks the input [normals.txt](normals.txt) lists the strict upper triangles in row order, with 2 added to each digit and diagonal entries fixed at 4. The list was sampled by extending short-vector Gram matrices and retaining representatives by determinant and short-shell statistics. Such statistics can merge inequivalent forms. The rank-seven sample extends only a subset of the rank-six forms.

For ranks three through seven the program samples an embedding by choosing norm-four Leech vectors with the specified pairings. It tries a second embedding when a class lacks a short lift. For a normal Gram matrix $G$ of determinant $D$, a candidate difference label is $G^{-1}z\bmod1$. Search over short representatives with normal cost $q=z^\top G^{-1}z$. The horizontal lower estimate for squared distance is $4-q$, increased to $6-q$ when no norm-four vector with this pairing exists. This follows by reducing the normal part of any lift to the chosen representative and using evenness. The code clips the estimate at 4. It uses a compressed lookup whose collisions can discard this extra gain.

The graph test seeks $m$ translates at squared horizontal separation $4-\beta$. For a primitive normal the corresponding center density score is
\[
   \frac{m}{\sqrt D}(1-\beta/4)^{(24-k)/2}
\]
in normal rank $k$. Candidates would need separate verification of primitivity, available cosets and true distances. The default cutoffs are $\beta\le1.16$ for the two abstract scans and $\beta\le1.12$ for the remaining scans. The search uses floating-point pruning, a maximum of 2,047 nonzero candidates, and stops before a request for 150 additional vertices. No graph node budget was hit in the reported run. Sampling, the cutoffs, and possible stronger distances for missing lifts preclude general exclusions.

```sh
g++ -std=c++17 -fopenmp -O3 -march=native scout.cpp -o /tmp/packing-scout
OMP_NUM_THREADS=8 python3 -B scout.py /tmp/packing-scout
```

Pass one or more ranks after the executable path to replay a subset. For instance, use `6 7` for the 18D and 17D searches.
