# Search and numerical conditioning

All of the optimization described here is optional. The claims can be
[replayed](verify.py) from the rational witnesses alone.

## Matrix coefficients

Let $r=(R-v)/(R-1)$. A normalized angular function multiplied by
one radial profile in each argument has proportional coefficient
matrices, all of rank at most one. Replacing them by independent
positive semidefinite matrices retains the sum-of-squares argument.
It adds freedom to move the angular zeros as the two lengths change.
For the odd degrees we use the weight $\sqrt v$ on each feature.
It cancels the last square root in the law of cosines.

The retained harmonic certificates have only three radial coordinates.
We searched with two principal choices for the support and powers.

| Squared cutoff | First exponent | Spacing |
| --- | --- | --- |
| $37/25$ | $\lfloor n/5\rfloor$ | 3 |
| $69/50$ | $\lfloor n/7\rfloor$ | 2 |

For spacing $d$ and first power $p$, the numerical coordinates are
$r^p T_i(2r^d-1)$, where $T_i$ are Chebyshev polynomials. To store
the answer we change back to ordinary powers. In three coordinates
the change of basis is the matrix

$$
 U=\begin{pmatrix}1&0&0\\-1&2&0\\1&-8&8\end{pmatrix}.
$$

Apply $U^T A U$ to each block and $U^T y$ to the center.
The largest trial angular degree was typically $\lfloor n/6\rfloor+14$,
rounded down to an even integer for lattices. We scaled successive
harmonic blocks using the running maximum of earlier angular coefficients
to keep the semidefinite variables on comparable scales.

## The convex problem

With the notation of the [proof](PROOF.md), fix the support, the powers
and $s_0$. Normalize $H(0)=1$. Put $B_j=\lambda A_j$. The objective is
$P(0)+C$, with matrix constraints

$$
 \begin{pmatrix} C & y^T\\ y & B_0\end{pmatrix}\succeq 0,
 \qquad B_j\succeq 0\quad(j>0).
$$

All scalar, cap and cyclic tests are linear in these unknowns
and in the Laguerre coefficients. Thus each additional violating
point gives a linear inequality. We used weighted Fekete interpolation
from [Urban's second sprint](https://github.com/JUrban/sp2/tree/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/sprint/a18),
usually starting at Laguerre degree 89 and $s_0=0.8n+5$.
Initial constraints came from Chebyshev grids. We refined radial maxima
with three-point quadratic fits. For angular maxima we alternated
coordinate steps with bounded Newton steps, checking faces and edges.
We also searched negative cosines independently of the moving cap.
The separate search is useful near opposite vectors of very similar
lengths, where coarse samples can miss a positive maximum.

We solved the sampled semidefinite problems with Clarabel. To correct
a nearly feasible answer $X_*$, minimize

$$
 \tfrac12\|W(X-X_*)\|^2+\beta\,[P(0)+C]
$$

with the same matrix inequalities and additional cuts near the
offending maxima. A positive $\beta$ keeps the corrections sensitive
to the final bound. The scale of the Laguerre coordinates in $W$ can
be smaller than that of the angular blocks. Cone corrections alone
can degrade the density substantially, so we perform a final radial
optimization.

## Fixed angular blocks

[refit.py](refit.py) implements the last optimization. For given $A_j$,
vary all the Laguerre coefficients together with $y,\lambda,C$. Factor
$A_0/N=LL^T$ with $N>0$ chosen for conditioning. Parameterize
$y=uLw$, $\lambda=uv/N$, $C=uc$ for numerical unit $u>0$.
Then $c\ge\|w\|^2/v$ is the only nonlinear constraint on these variables.
For any $t$ the linear inequality

$$
 c\ge 2t^Tw-v\|t\|^2
$$

is necessary. If it is insufficient at the current iterate add the cut
with $t=w/v$. HiGHS solves the successive linear programs. After
rounding $y$ and $\lambda$ we recompute $C$ by the exact Schur complement.
The script checks the candidate on the whole domain before saving.
An individual refit can fail or return a weaker bound.

## Joint classes

We used the [class search](../cyclic_lattice_20261229/joint_classes/find_joint.py)
with Laguerre degree 117 and angular degrees $0,2,\ldots,18$.
The short-line features are $(2-v)T_i(2v-3)$. We enlarged these
blocks while keeping the five short and five long features of the
class forms. The widths and scales can be read directly from the
integer certificates. The width is stored in hundredths.

Near a singular Gram matrix we first rescale the diagonal to one.
In an eigenbasis of the rescaled trial matrix, define $L$ using square
roots of the eigenvalues with a small positive floor. Undo the diagonal
rescaling on the left of $L$. Parameterizing a correction by $LEL^T$
gives a well-scaled cone constraint on $E$ and a quadratic penalty on
its entries. We also constrain the change in the density quotient.
At a fixed target quotient, cross multiplication gives a linear
inequality because the Fourier denominator is positive.

There is an exact simplification for the two origin rows. A term
$(2-v)T_i(2v-3)$ with $i+1$ below the short class dimension belongs
to both spaces. If $t=2v-3$ then

$$
 (2-v)T_i(t)=\tfrac12 T_i(t)-
 \tfrac14\big(T_{i+1}(t)+T_{|i-1|}(t)\big).
$$

Move this expression from one origin row to the other with opposite
sign. The short-line scalar inequality is unchanged. The two Schur
costs form a convex quadratic in the transferred coefficients.
Rounding the transfer to multiples of four preserves integer entries.
A further quadratic fit can change both rows subject to the scalar
inequalities. The exact proof rechecks all constraints after rounding,
including those that were slack on the numerical grid.

The numerical searches were exploratory. The stored files, the
independent sign tests and the outward rounding specify the evidence
for each bound. Search settings and solver tolerances do not certify
optimality in any of these families.
