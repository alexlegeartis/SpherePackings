# Kummer’s 26D packing is strictly locally optimal in each finite supercell

**Theorem.** Choose any fixed finite-index sublattice of the displayed period lattice of [Kummer’s packing](https://doi.org/10.5281/zenodo.25582916). Allow its basis and every center in its cell to move independently, extending the motion periodically. Among packings with squared minimum at least 32, every sufficiently close configuration has strictly larger covolume unless it is congruent to the original one. Thus the density is a strict local maximum modulo rigid motions.

The neighborhood can depend on the sublattice. This leaves open distant configurations, changes of occupancy and global optimality.

Run `python3 research/kummer26_20261225/rigidity.py` from the repository root with NumPy, SymPy and python-flint 0.9.0. The script first runs the [distance proof](README.md). All contact tests use exact polynomial remainders. Linear algebra uses integer Hermite normal forms and rigorous Arb balls.

## The original period

Use $H$ for the horizontal basis in the distance proof and write $Y,Z$ for the last two generators, with tails $(4,0),(-4,2h)$. Let $X_0=0,X_1,\ldots,X_7$ be the shifts. A row $(i,j,s,t,b)$ in either witness, with $b\in\mathbb Z^{24}$, names the vector
$$
v=X_j-X_i+sY+tZ+(Hb,0,0).
$$
Every listed vector has squared length 32. Its tail coordinates will be called $x,y$.

Fix translations by pinning $X_0$. By a rotation we may keep the first 24 periods horizontal, deforming them by a symmetric positive definite map near the identity (polar decomposition). Rotate the remaining plane to keep the final coordinate of $Y$ zero. Let $S$ be the first-order symmetric horizontal strain, applied to **all** horizontal coordinates. Allow arbitrary additional velocities $u_1,\ldots,u_7,u_Y,u_Z$ with $u_{Y,y}=0$. This parametrizes all motions modulo rigid motion. The dimension is $300+9\cdot26-1=533$.

Writing $v_H$ for the horizontal part, the derivative of half the squared length is
$$
 a_v = v_H^T S v_H + v\cdot(u_j-u_i+s u_Y+t u_Z).
$$
The log-covolume derivative is
$$
 g=\operatorname{tr} S+u_{Y,x}/4+u_{Z,y}/(2h).
$$
The checker uses $S_{ii}$ and $2S_{ij}$ for $i<j$ as coordinates.

The [533 contacts](stress.json) give an invertible matrix $A$ of rows $a_v$. The solution of $A^T\lambda=g$ has **every entry greater than $7\cdot10^{-6}$**. The search used a linear program to select a basis of contacts. The replay only uses the resulting integer labels. At 160-bit precision a proposed inverse $D$ passes $\|I-DA\|_\infty<1$ by interval arithmetic, and a rigorous preconditioned solve encloses the multipliers. The same inverse test certifies the two rank calculations below.

Every feasible first-order motion satisfies $a_v\ge0$ for each contact. If $g\le0$, positivity forces all selected derivatives to vanish, hence the motion vanishes in this gauge.

## Passing to a supercell

Let $L$ be the original period and $L'\subseteq L$ the chosen finite-index sublattice. Its period velocities extend uniquely to a linear map on real space. Subtract that linear motion to obtain velocities periodic modulo $L'$. Average these periodic parts separately for each site type over $L/L'$, then restore the linear part. This gives a motion of the original period. Its log-covolume derivative is unchanged and each contact derivative is the average of the corresponding derivatives in the large cell.

For a feasible motion with nonpositive log-covolume derivative, the preceding argument makes that average motion rigid. Subtract it. The remaining velocities are periodic modulo $L'$ with zero mean at each type. Every contact derivative is nonnegative and has average zero, so **every individual contact derivative is zero**, including those outside the stress witness.

It suffices to kill each nontrivial character $\chi$ of $L/L'$. Its eight complex velocity coefficients $w_i$ satisfy, by the finite Fourier transform,
$$
 v\cdot\big(\chi(sY+tZ+Hb)w_j-w_i\big)=0
$$
for every contact. Here and below horizontal vectors are embedded with zero tail.

### Case 1. The character is nontrivial on the horizontal period

Write $\mathcal H=H\mathbb Z^{24}$. First every $w_i$ has zero horizontal component. Otherwise let $u$ be such a nonzero component. For every horizontal contact $r$ with $u\cdot r\ne0$, the same-type edge gives $\chi(r)=1$. The roots $4(\pm e_j\pm e_k)$ with this property generate $4D_{24}$. Indeed, write any orthogonal root as $4(e_j+e_k)$ after signing coordinates. It splits into $4(e_j+\epsilon e_l)+4(e_k-\epsilon e_l)$ with $l$ outside the pair and $\epsilon=\pm1$ chosen to give a nonzero pairing on the first summand. Such a choice exists since otherwise $u=0$. The second pairing is its negative.

Every element of $\mathcal H$ has coordinates all even or all odd. Odd elements exist and generate $\mathcal H$ by subtraction. In each odd class modulo $4D_{24}$ write the mod-four representative as a sign vector $\sigma$. It has square 24, so cannot belong to $\mathcal H$. Thus all 24 vectors $\sigma-4\sigma_j e_j$ lie in the given class. They have square 32 and span by invertibility of the all-ones matrix minus $4I$. One pairs nontrivially with $u$, so the character is trivial on this class as well. This is a contradiction.

We now show $w_0=0$. If it is nonzero, write its tail as $(p,q)$. Group the edges out of site 0 from both witnesses by their common indices $j,s,t$ with $j\ne0$. Whenever $xp+yq\ne0$, comparing the character equations forces
$$
 \chi(H(b-b'))=1
$$
for every two edges of this group. The checker places $1000x/y$ in an open interval of radius $1/2$ around an integer, with 11 distinct bins at site 0. All these $y$ are nonzero. If $p=0$, every group contributes. The Hermite normal form of the coefficient differences is the identity after omitting zero rows, so they generate all of $\mathcal H$.

If $p\ne0$, at most one bin can fail to contribute. Also the 48 same-site contacts $(\pm4e_j,4,0)$ differ from $Y$ by elements of $4D_{24}$. Their character values must all be 1. Their differences generate $4D_{24}$. For each of the 11 possible omitted bins the checker verifies that the other coefficient differences together with $H^{-1}(4D_{24})$ generate $\mathbb Z^{24}$. Again this contradicts the character being nontrivial on $\mathcal H$.

### Case 2. The character is trivial on $\mathcal H$ and nontrivial on $Y$

The same 48 contacts force the horizontal and $x$ components of every velocity to vanish. The two edges from 0 to 4 with $t=0$ and $s=0,1$ now give $w_{0,y}=w_{4,y}=\chi(Y)w_{4,y}$, so $w_0=0$.

In **both cases**, zero propagates along the edges
$$
  0\to4,\quad 0\to5,\quad 0\to6,\quad 4\to1,\quad
  4\to2,\quad 5\to3,\quad 3\to7.
$$
For each pair, the checker exhibits two distinct tail slope bins. With horizontal velocities zero the two independent equations force the other tail velocity to vanish.

### Case 3. The character is trivial on $\mathcal H$ and $Y$

Now $\chi(Z)\ne1$. The [182 contacts with $t=0$](strip0.json) give an invertible system on the seven relative velocities $w_i-w_0$. Thus the velocities coincide. The vectors with $t=-1$ in the stress witness span all 26 dimensions, checked by the invertible Gram of the 26 columns. Each is orthogonal to $(\chi(Z)^{-1}-1)w_0$. This proves $w_0=0$ and completes the character argument.

## From first order to a strict local maximum

For the fixed supercell, fix translation and rotation as above, extending the moving supercell basis map linearly to the original period vectors to define the gauge. If distinct feasible packings with no larger covolume converged to the given one, normalize their parameter differences to length one. A convergent subsequence gives a unit direction satisfying all first-order contact inequalities and nonpositive log-covolume derivative by differentiability. The argument above forces this direction to be zero in the gauge, a contradiction.
