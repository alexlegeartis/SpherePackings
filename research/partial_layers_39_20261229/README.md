# Partially occupied layers in dimension 39

29 December 2026 · [Original research log](https://github.com/alexlegeartis/SpherePackings/blob/9eb9ca66d7c6a0ad017e519c9a32eb2ab6613f1c/research/partial_layers_39_20261229/README.md) · [Research catalog](../CATALOG.md)

The target from [Dorofeev, Sun and Wang, Theorem 1](https://arxiv.org/html/2607.20359v4) is a center density strictly greater than

$$
\delta_0=\frac{3^{16}}{2^{20}\sqrt5}=18.35925948419\ldots
$$

None of the tests improves the lower bound. In a fixed dimension the ratios of center densities and occupied fractions agree.

| Model | Choices allowed | Result within the model |
|---|---|---|
| [Five E₇ blocks and four coordinates](FCC.md) | Independent choices of parts of a layer, two partitions into eighths and a separate finer test | Exact maximum $\sqrt{8192/27}$, or 94.87634% of the reference |
| [Four E₇ blocks and A₁₁](A11.md) | Arbitrary subsets of sites, two fractional shifts and independent scales for the two spaces | Below 83.44% for both slope sets |
| [Same blocks with 16 shifts](EXPANDED.md) | Arbitrary subsets at the original scales with the second slope set | At most 5,737 sites against a target of 5,757, below 99.666% |
| [Mixed affine maps](EXPANDED.md#mixed-maps) | Independent map, shift and occupancy choices in each of 32 parts of a level, using two fixed lists of maps | At most 64 parts against a target of 90 |

At the original scales one site in the A₁₁ experiments represents a whole coset of the period lattice. The 5,737 bound need not be attainable. The first slope set with all 16 shifts remains open.

## Replay

Run here with Python 3.10+, NumPy and G++ with C++17 and OpenMP. The scripts compile in a temporary directory. They verify the rounded inequality weights using integers and rational bounds, without external tables or an optimization solver. See the [replay log](replay.txt).

~~~sh
export OMP_NUM_THREADS=8
python3 -B fcc.py
python3 -B a11.py
python3 -B expanded.py
~~~

## Coordinates

The E₇ Gram matrix has diagonal 2 and off-diagonal entries −1 on edges 01, 02, 04, 23, 45, 56, with zero elsewhere. Number the coordinates from zero. The seven-bit label $(x,e)$ gives coordinates modulo two by summing the selected columns 1, 7, 8, 27, 38, 44, 82 using XOR. The low six bits represent $x$ in $\mathbb F_{64}$ modulo $X^6+X+1$. The high bit gives $e$. For slopes $\alpha_i$ the syndrome is

$$
S=\left(\sum_i x_i,\ \sum_i\alpha_i x_i,\ \sum_i e_i\right).
$$

The fields take 6, 6 and 1 bits from low to high. Two distinct slopes ensure surjectivity. The [FCC verifier](fcc.py) checks $60G=F^\mathsf{T}\operatorname{diag}(w)F$ with integral triangular $F$ and $\det G=2$. Enumerating vectors through squared norm 24 reaches every one of the $4^7$ classes modulo $4E_7$ and gives exact minima in doubled coordinates.
