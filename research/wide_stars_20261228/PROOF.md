# Wide weighted stars and limits of a radial refit

A star consists of a packing center and the neighbors with normalized
squared distance $v<T$. Normalize the minimum separation to one.
The [variable-pole proof](../variable_poles_20261228/PROOF.md) gives
a density theorem for sums of such stars. We use its definitions,
normalization and proof throughout. The changes here are how we obtain
the positive matrices and the comparison theorem in Section 3.

## 1. Choosing the pole and the angular matrices together

In a fixed star the directions $x_i$ have inner products at most
$c=1-1/(2T)$. The three-point test uses each direction as a pole in
turn. At a pole $x_i$, write $t=x_i\cdot x_j$ for a neighbor. The
polynomial features of $t$ are needed only on $[-1,c]$. At the pole
itself the feature is a single vector. Choosing it by extending the
neighbor polynomials to $t=1$ unnecessarily ties two parts of the
optimization together.

Let $B$ be the value at one of the earlier short angular polynomial.
In the degree-zero block use $e=(\sqrt B,0,\ldots,0)^T$
at the pole and $v_0(t)=(0,h_0(t)^T)^T$ at a neighbor. Higher blocks
use neighbor columns $v_j(t)=h_j(t)$ and zero at the pole. Each $h_j$
is a linear combination of shifted Chebyshev polynomials on $[-1,c]$.
For total degree $d$ the top degrees are $d-1$ in block zero and
$d-j$ in block $j>0$. We condition these columns using a discrete
inner product with weights proportional to $(1-t^2)^{\gamma+j}$.

The variables include a positive semidefinite matrix $X_j$ per block
and nonnegative harmonic coefficients $a_l$. In particular the entries
of $X_0$ coupling $e$ and $v_0$ are variables in the same semidefinite
program as the neighbor Gram entries. Write

$$
\begin{aligned}
 A(t)&=1+\sum_{l\ge1}a_lP_l^{(n)}(t),\\
 D_*(t)&=\sum_{j\ge0}(1-t^2)^j v_j(t)^TX_jv_j(t),\\
 p_*(t)&=A(t)+D_*(t)+2e^TX_0 v_0(t),\\
 N_*&=A(1)+e^TX_0 e.
\end{aligned}
$$

These expressions are affine in the variables. We minimize $N_*/B$
with a small trace regularizer. We impose the three-distinct-direction
inequality, $p_*(t)\le0$ up to $1/2$, and the complete triangle
inequality of the [earlier proof, Section 3](../variable_poles_20261228/PROOF.md#3-cancellation-over-triangles)
with $p=p_*$, $f=D_*$, $Z=0$ and $q=v^{-k}$. This is a linear test
at each sampled configuration. The contact objective is useful because
the allowance at contact for unit cost is $(2M-N)/M^2$, maximized at
$M=N$. A small $N$ only helps the final density bound if the star also
has sufficient reach away from contact.

For example, the old 33D proof uses very short cutoffs. With $c=0.60$
one can instead keep terms out to $T=1.25$, a radius of about $1.118$
times the minimum separation. This larger domain also makes the
three-point sign condition harder. The new matrices are constructed
for that domain from the start. In the actual data the exact $c$ is
the binary number in `s0_hex`.

[search.py](search.py) implements the joint search with the
[mesh, angular rows, peak finder and numerical projection from sp2][bv].
The coordinate for the pole is orthogonal to the input columns of
neighbors before applying $X_0^{1/2}$. Its inner products after
that map are free subject to positivity. The earlier variable-pole
theorem already allowed arbitrary fixed vectors in its final test.

## 2. What the certificates prove

We keep the neighbor matrices, convert them to the ordinary
Gegenbauer basis, add small positive diagonal terms and encode entries
as sums of two dyadics. We then refit the pole, its dependence on
$q$, the harmonics and the scale $\beta$ for the **stored** matrices.
The vector at the pole may vary affinely in $1-q$.
The quadratic costs divided by $\beta$ can be imposed by second-order
cones. Finally the radial program can mix several cutoffs and powers.
Repeated references to the same matrix with different parameters
give separate valid inequalities.

For the matrices with $c$ near 0.59 in 33D and 35D, cancellation
during conversion is severe. We form the change-of-basis products
over the rationals before rounding their entries to pairs of dyadics.
At these dimensions the auxiliary scalar test also benefits from a
positive coefficient at an odd harmonic degree. It controls the
polynomial near $-1$ without changing the three-direction test.
The harmonics for the density inequality are stored separately in
the star record.

The proof starts with the stored data. Numerical optimization, sampling,
diagonal adjustments and the proposed change of basis have no role in
establishing the inequalities. [verify.py](verify.py) calls the same
[checker](../variable_poles_20261228/verify.py) used for the earlier
bounds. For every new row it performs the following tests.

1. Reconstruct the coefficients exactly. Check the digest of each Gram
   file, positive definiteness by rational elimination and the sign
   condition on the whole three-direction domain with the
   [independent C11 verifier](../nested_counts_37_20261225/).
   Only $G_j$ and $b_{11}$ enter the star argument. The scalar count
   produced with auxiliary $b_{00},b_{01},a$ is unused.
2. Check missing-edge pairs and the full cyclic sum for complete
   triangles. The latter uses an integer polynomial after clearing
   positive denominators and sorting the side lengths. Boundary
   cases are included. Check the charge for every use of angular slack.
3. Prove the Fourier sign and the exterior radial sign on whole
   rays. Split the compact interval at every profile knot and every
   star cutoff. Prove the allowance inequality on each piece using
   interval arithmetic, with both sides of each jump covered.
4. Evaluate the unrestricted packing bound and the center-density bound
   with enclosing arithmetic. Compare to the strict decimal endpoints.

A proof with only wide stars carrying appreciable weight can retain
a tiny positive angular term. Its actual cost and allowance are included.
The proof for 5–7D is unchanged and uses the
[external crop inequalities](../variable_poles_20261228/EXTERIOR.md).

## 3. A lower bound on what the earlier radial program can achieve

This section bounds the output of an optimization method. It gives
**no lower bound on the density of a packing**.

Fix one [earlier certificate](../variable_poles_20261228/proofs/) and
keep its scale $s$, Laguerre degree limit $d$, angular polynomials,
profile and stars, including each pole pair, $\beta$, harmonic
coefficients, power and cutoff. Allow all real radial coefficients,
all angular moments $C,U,V$ with $C,V\ge0$ and $U^2\le CV$, and
arbitrary nonnegative mixtures of the earlier stars **at any tangent
mass** $M>0$. Drop the budget constraint on paying for angular slack.
This enlarges the optimization problem. A lower bound on this enlarged
problem also applies to the constrained refit.

Let $L_j$ be the Laguerre polynomial of parameter $n/2-1$ normalized to
one at zero. Put $e_j=(-1)^j$, $A(t)=\sum z_jL_j(t)$ and
$F(t)=\sum e_j z_j L_j(t)$, now using $A$ for the radial polynomial.
All the degrees $d$ tested here are odd, so $F\ge0$ on $[0,\infty)$
implies $z_d\ge0$ by its leading coefficient. For a signed node $t$
use the row

$$
 R_j(t)=
 \begin{cases}
 -e_j L_j(-t)& t<0,\\
 L_j(t)& t\ge s .
 \end{cases}
$$

At negative nodes $R(t)z\le0$. At positive nodes
$R(t)z\le\exp(t/2)h(t/s)$, where $h$ is the total allowance.
[control.py](control.py) proves the existence of positive weights
$y_t$, $\lambda$ and $\delta$ satisfying the exact identity

$$
 \mathbf 1+\sum_t y_t R(t)=\lambda e+\delta\,\mathbf e_d ,
$$

where $\mathbf e_d$ denotes the last coordinate vector. A node is a
hexadecimal float interpreted exactly. The second field is either
a positive fixed weight in the same format or an integer $m$ indicating
an unknown weight $2^m x$. The first $d$ coordinates form a square
system for the unknowns and $\lambda$. An Arb solve proves
nonsingularity and encloses the solution. The remaining coordinate
determines $\delta$. All signs are checked with strict inequalities.
Thus the identity holds for the exact solution, without rounding it to
the displayed digits.

Let $\langle f\rangle=\sum_{t>0} y_t\exp(t/2) f(t/s)$.
For the angular term put $a=\langle\alpha g/B\rangle$ and
$b=\langle\eta g^2/B\rangle$ using the two shell factors $\alpha,\eta$
from the [radial allowance](../variable_poles_20261228/PROOF.md#4-paying-for-the-pairs-and-bounding-density).
The check $a^2<b$ implies
$2aU-bV\le 2|a|\sqrt{CV}-bV\le C$.

For each earlier star take $q=v^{-k}$ inside its cutoff and zero
outside, and $r=1-q$. These particular inputs have $S=Z=0$.
With $N,H,L$ as in the earlier proof, put

$$
 a=\langle q\rangle,\qquad b=\langle q(N-rH+r^2L)\rangle .
$$

Again the checker proves $a^2<b$. The allowance per unit cost satisfies
$2a/M-b/M^2\le 1$ for every $M>0$, since
$M^2-2aM+b=(M-a)^2+b-a^2>0$. This also permits an arbitrary mixture of
masses for each star. Hence $\langle h\rangle$ is at most the total
angular and star cost. Taking the dot product of the identity with $z$
shows that $A(0)$ plus that cost is at least $\lambda F(0)$. For
$F(0)>0$ the corresponding density objective is bounded below by

$$
 \lambda\, (s/8)^{n/2}/\Gamma(1+n/2).
$$

The [comparison table](README.md#radial-controls) gives conservative
lower endpoints checked by the verifier. These comparisons separate
the new angular inputs from a radial refit at fixed scale and degree.
They leave open what could be obtained by changing the scale, the
degree limit, the pole vectors or the angular inputs themselves.

[bv]: https://github.com/JUrban/sp2/tree/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/sprint/a19/bv3
