# Local rigidity of a six-coset 18D packing in every fixed finite supercell

**Claim.** For the explicit six translates below and for each fixed finite-index sublattice of their period lattice, every sufficiently small deformation preserving or increasing the minimum separation and preserving or decreasing the period volume is a Euclidean motion. The periods and the centers in that larger cell may all vary. The neighborhood is allowed to depend on the sublattice.

This concerns a configuration with center density
\[
  \frac6{\sqrt{243}}(5/6)^9
     =0.07459623\ldots ,
\]
about 99.3495% of the 18D comparison value $(3/4)^9$. The [earlier 18D search](../leech_18d_motifs_20261126/README.md) treats complete cosets of particular periods. Here motions can leave the projected Leech lattice. The character argument builds on the [19D supercell method](../2026-11-26-sphere77-rigidity-all-supercells/README.md). In this example one contact shell alone leaves a missing direction in the midpoint test. Splitting a period vector into a sum of two others supplies the extra equation.

## The section

Use the Leech lattice $\Lambda$ with squared minimum 4 in Golay coordinates with denominator $\sqrt8$. [section18.py](section18.py) constructs its 196,560 shortest vectors in the same order as the earlier 18D verifier. The six normal rows $B$ are the numerator rows indexed by $0,130945,95754,166231,111192,81858$, starting at zero. Put $G=BB^\top/8$ and $J=3G^{-1}$. The verifier checks $\det G=243$ and the exact integral inverse identity.

Write $H$ for the orthogonal complement of the rows and $L=\Lambda\cap H$. For a Leech numerator $v$ its normal pairing vector is $z=Bv/8$. The labels $Jz\bmod 3$ distinguish the classes modulo $G\mathbb Z^6$. The shell attains all 243 labels. The image of the pairing map contains $G\mathbb Z^6$ from the normal basis itself, so the map is onto. In particular the normal section is primitive, its projection lattice is the dual of the displayed normal lattice, and $L$ has covolume $\sqrt{243}$ by unimodularity.

Use the six horizontal cosets obtained from the following exact pairings, projecting onto $H$.
```
 0  0  0  0  0  0
-1  0  0  1  1  0
-1  0  0  1  0  1
-1  0  1  1  0  0
-1  1  0  1  0  0
-1  0  0  1  0  0
```
For each of the 15 pair differences $z$, the squared normal length is $z^\top Jz/3=2/3$. Any horizontal difference can be lifted with exactly that normal, so its squared length is at least $4-2/3=10/3$. The enumerated contacts reach this value. In the verifier all horizontal coordinates have been multiplied by $3\sqrt8$. The contact shell $S_{ij}$ consists of 1,458 rows
\[
   w=3v-B^\top Jz,\qquad Bv/8=z.
\]
There are 6,480 shortest Leech vectors in $H$. The 20 indexed rows in `GENERATORS` generate $L$. Indeed the gcd of the Gram determinants of a collection of 18-subsets is 243, whereas each determinant is 243 times the square of the index of its span in $L$. The determinant test uses integer elimination.

## First-order constraints

Every shell has zero sum and scalar second moment on $H$. Precisely, the verifier checks $\|w\|^2=240$ and
\[
 \sum_{w\in S_{ij}} ww^\top
 =1458\,(240/18)\left(I-B^\top JB/24\right).
\]
Choose an injective chart of 18 coordinate columns on $H$ by pivoting on the horizontal roots. In this chart, for every shell the matrix with columns $w_a w_b$ ($a\le b$) and $w_a$ has rank $171+18=189$ modulo 1009. Thus it has full column rank over the reals. In particular the outer products alone span all symmetric forms.

Use an infinitesimal symmetric strain $E$ in physical Euclidean coordinates and periodic site velocities, removing rotations. For a contact $w$ its half squared-length derivative, up to the common scaling, is
\[
 w^\top E w+w\cdot(u_i-u_j).
\]
The velocities are taken at the endpoints of that individual contact in the chosen supercell. Sum over the cell copies and all contacts of any fixed pair. The linear part cancels by the zero shell sum and periodicity. The quadratic part is a positive multiple of $\operatorname{tr} E$. Nonincreasing volume requires $\operatorname{tr} E\le0$. All contact derivatives are nonnegative, so all vanish. Averaging the resulting equations over the copies of each site and using rank 189 forces $E=0$ and all average velocities equal.

## Eliminating every nonconstant Fourier mode

Let $L'$ be the chosen subperiod and $\chi$ a nontrivial character of $L/L'$. With the strain zero, the equations in this mode have the form
\[
   w\cdot u_i=\chi(\ell_w)\,w\cdot u_j,\qquad w\in S_{ij},
\]
where $\ell_w$ is the period displacement of that contact. The sign convention for all shifts can be reversed. Only ratios of phases will matter.

Taking absolute squares gives identical real symmetric matrices $\operatorname{Re}(u_i u_i^*)$ at all six vertices by the outer-product span. Thus either all vanish, or every $u_i$ is a unit complex multiple of the same nonzero $u$ or its conjugate. Indeed the real matrices having real and imaginary parts as their two columns have equal products with their transposes. They differ by right orthogonal transformations in two dimensions.

Suppose the latter case holds. Choose a generator $d$ with $\chi(d)\ne1$. Hereafter use scaled coordinates, so a period generator from a numerator $r$ is $d=3r$. Among sites 0, 1, 2 at least two have the same conjugation choice. For that edge, if $w,w-d$ both lie in its shell, one must have zero dot product with $u$. Otherwise the two equations force the same character value on shifts differing by $d$. Conjugation does not affect a zero dot product with real $w$.

The verifier uses the following two facts for each of the 20 generators and each of the three possible edges.

1. The 45 directed pairs are found by $w\cdot r=48$, the equal-norm test for $w-3r$. Subtracting the horizontal root preserves the lattice and the prescribed normal. The rows $d$ and the 45 first endpoints have rank at least 17 by the modular test. Select 17 independent rows including $d$. Once $d\cdot u$ is fixed, each endpoint evaluates to either zero or $d\cdot u$.
2. There is a decomposition $d=s+t$ into two scaled horizontal roots, found by testing numerator inner product 16 with $r$. For **each** of $s,t$ there is a corresponding pair in this same shell such that **either** endpoint completes those 17 selected rows to full rank. Since $\chi(d)\ne1$, at least one summand has nontrivial character. One endpoint of its pair therefore has evaluation zero.

This is a full-rank real system. If $d\cdot u=0$ then $u=0$, a contradiction. Normalize to $d\cdot u=1$. The system shows that the normalized direction is real, so every edge now obeys the same zero-or-one test regardless of the initial conjugation choices.

Take the three edges from 0 to 1, 2 and 3. Stack $d$ and all 135 first endpoints. The verifier picks 18 rows including $d$ which are invertible modulo 1009. The right sides are 1 followed by 17 bits. Hence any real solution is rational with denominator prime to 1009. Enumerate all $2^{17}$ assignments modulo that prime and test all 135 equations for values in $\{0,1\}$. None survive for any of the 20 generators. This contradiction rules out the nontrivial mode. The same proof is independent of the order of the character.

Only translations and rotations remain. For a fixed finite cell, a sequence of distinct admissible perturbations converging to the packing would, after removing Euclidean motions, yield a nonzero feasible first-order direction by normalizing the differences and taking a convergent subsequence. This proves the claimed strict local statement. It supplies no uniform radius as the period index grows and no bound on a different 18D packing.
