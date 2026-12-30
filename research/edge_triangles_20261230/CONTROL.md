# What the dual certificates separate

For each of the 24 winning shared-edge proofs, [limits.csv](limits.csv)
gives **lower bounds on values of a restricted upper-bound formula**.
These numbers make no assertion about existence of a packing.
There are two degree limits for each dimension. One is the degree in the
[previous file](../weighted_lines_20261230/general/), either 117 or 129.
The second is 151. Each limit covers all smaller radial degrees too.

## Comparison class

Fix the dimension, distance scale $s_0$, cutoff $R$ and powers of the
[previous certificate](../weighted_lines_20261230/PROOF.md). Take all
the following lists of harmonic matrices as generators.

* The previous list.
* Every list in [results.csv](results.csv) of method **harmonics** in
  this dimension, including any found by a relaxed search and certified
  with the old sign. The degree-151 refits reuse these same matrices.

Choose arbitrary common coefficients $\lambda_i\ge0$ across harmonic
degrees and set $B_j=\sum_i\lambda_i A_{ij}$. Thus the cone includes
positive rescaling and arbitrary nonnegative mixtures of whole lists.
Write $B_0$ for its degree-zero block and $D_B$ for the resulting
diagonal. Allow arbitrary $y,C$ subject to

$$
 \begin{pmatrix} C & y^T\\ y & B_0\end{pmatrix}\succeq0.
$$

Use any real Laguerre coefficients through the stated degree.
Require $H(0)>0$, $H\ge0$, and on $v\ge1$ require

$$
 e^{-s_0v/2}P(s_0v)+4y^Tg(v)+4D_B(v)\le0.
$$

As in the [edge proof](PROOF.md), $g$ and $D_B$ vanish outside the
cutoff. The formula being compared is

$$
 U=\frac{(s_0/8)^{n/2}}{\Gamma(1+n/2)}\frac{P(0)+C}{H(0)}.
$$

The dual needs only finitely many necessary radial conditions.
The angular sign constraints can be dropped for this lower bound.
This comparison leaves open new angular matrices, different powers,
scales, cutoffs or higher Laguerre degrees.

## Finite proof

For a target floor $F$ let $q=F\Gamma(1+n/2)/(s_0/8)^{n/2}$.
Each certificate specifies $d+1$ rational arguments $t_i$.
Side 0 is physical with $t_i\ge s_0$, side 1 is Fourier with $t_i\ge0$.
With $L_j$ normalized as in the edge proof, solve the square system

$$
 \sum_{i\text{ physical}} w_i L_j(t_i)
 -\sum_{i\text{ Fourier}} w_i(-1)^j L_j(t_i)
 =q(-1)^j-1,\qquad 0\le j\le d.
$$

The [verifier](control.py) encloses the solution using Arb at 1056 bits
and proves every weight positive. Each column has a positive dyadic
rescaling $2^{-\lfloor 0.72t_i\rfloor}$ for conditioning. The original
weights include that multiplier. The rounded decimal floor in the CSV is
at most the rational target in the file.

Put $v_i=t_i/s_0$. With sums over physical nodes set

$$
 z=\sum_i w_i e^{t_i/2}g(v_i),\qquad
 S_B=\sum_i w_i e^{t_i/2}D_B(v_i).
$$

Multiplying the system by the Laguerre coefficients and using the
radial constraints gives

$$
 P(0)-qH(0)\ge4y^T z+4S_B.
$$

For each generator $A$ the replay proves $S_A>z^TA_0z$ by ball
arithmetic. Both sides are linear in the entire list of matrices, so
$S_B\ge z^TB_0z$ on the cone. The block constraint evaluated on
$(1,2z)$ gives $C+4y^T z+4z^T B_0z\ge0$. Consequently
$P(0)+C\ge qH(0)$ and $U\ge F$. The proof includes $B=0$.

For example, in 76D the degree-151 floor rounds down to
$1.34290567066614568428\cdot10^{-11}$. The strict shared-edge upper
endpoint is $1.34257933145862283\cdot10^{-11}$. Therefore the gap to
this entire comparison class is at least 0.02430% relative to its
floor. No fit of the radial coefficients, origin column, mass or
mixture coefficients in the class can bridge that gap.

The matrix lists and dimensions were selected during exploratory
search. The two checks serve different purposes. A positive triangle
shows why a specific witness needs the relaxation. The finite dual
excludes the stated comparison family. Neither proves a separation
from the optimum over all possible matrices with the old cyclic test.
The numerical gap to a particular fitted control can exceed the
proved separation.
