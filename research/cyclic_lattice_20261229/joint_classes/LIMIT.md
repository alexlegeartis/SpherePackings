# A limit of the joint class method in dimension 23

There is a quantitative obstruction even after adding angular constraints inside classes, accounting for multiple representations of a short line and enforcing integer counts of the lines of each length per class.

**Theorem.** For the direct criterion below every upper bound on **center density** $1/\sqrt D$ exceeds **0.512482**. The target is $1/2$. Every direct upper bound for any one of the [four original window counts](../windows23/README.md) at $D\le4$ is at least **1,509,081**. These assertions are about the criterion. They give no lower bound for the existence of better lattices.

The [data](distribution.json) consist of formal single, triangle and pair weights, a radial measure and a distribution of integer class counts. [check_limit.py](check_limit.py) verifies the obstruction using only the Python standard library. The single and pair tests cover all harmonic degrees. No finite degree cutoff on radial functions is needed.

## Family covered

Take [the summation proof](PROOF.md) with the following freedoms.

* Use $H(r)=2N f(x)$ at $|x|^2=4r$, for any real radial Schwartz function $f$ with $\widehat f\ge0$. Allow arbitrary radial features on short lines and any finite selection of even angular orders in the global positive forms.
* In the class forms allow arbitrary radial features supported on $1\le r<23/8$ and any finite selection of even angular orders. This covers all the computed cutoffs. The specific factor $r/2$ in degree two can be absorbed into the features. The constant augmentation is in degree zero. The optional reductions for classes without a short line may use any nonnegative companion weights on the same support.
* The argument also permits inequalities obtained by summing a nonnegative function of the counts at each length in one class, when the sum is expressed in the single and pair totals used here. The function must be valid on the listed integer profiles. This includes taking convex combinations of the integer tests or using different functions according to the short length. The explicit distribution below also matches the totals of residual long lines separately.
* To bound a window count, include $\lambda I(r)$ in the short-line test, with $\lambda\ge0$ and $I$ the window indicator evaluated at $4r$. The four tests use $(4+a,6-a)\cup(6+a,8-a)$ with $a$ equal to $0.005,0.010,0.015,0.020$. Only one indicator is needed at a time. The same proof works for all windows in the [expanded table](../windows23/README.md) because the four short lengths have the same indicator values.

We retain the scalar, triangle and two-long-output rules, in particular the cyclic pairing of every short output with its longer companion. We do not impose positivity on a joint configuration of three or more directions. The theorem does not address other summation rules, class features extending to $r\ge23/8$, a known gap on the dual side, or a separate rigidity argument.

## Formal weights and exact counts

The short parameters are $r_i=1+i/4$ for $0\le i<4$. The counts `M` are

$$
(47727,\ 18427,\ 3130467,\ 1490654).
$$

Only squared lengths 5 and 7 are in the windows. The sum of those counts is 1,509,081.

The 20 entries of `T` run over triples $i\le j\le k$ in lexicographic order. Each weight is used once for each cyclic rotation, counting repetitions. For a rotation $(i,j,k)$ take a pair with input parameters $r_i,r_j$, outputs $a=r_k$ and $b=2(r_i+r_j)-a$. Also add a single long line at $b$ with this weight.

A row `[i,j,a,w]` of `W` gives a short input pair with both outputs long, taking the rational number $a$ as the smaller output parameter. Here $2\le a\le r_i+r_j$. Use weight $w$ in the pair inequality. These pairs do not add single-line masses. A row `[j,w]` of `tail` supplies $w$ additional long lines at parameter $j/32$. All these finite weights are nonnegative integers. The continuous part of the radial measure is described below.

For the most restrictive example `distribution` has **84** rows. A row `[h,a,b,c,d,w]` means $w$ classes with short type $h$ ($4$ means none) and counts $a,b,c,d$ at squared lengths $8,9,10,11$. All entries are integers. No other lengths in the class support occur with positive single weight. The sum of the repetition counts is $N=8,388,607$. Each class has at most one short line and at most 23 lines of squared length 8.

Let $v$ be the vector of the eight counts in such a class. The checker verifies the exact equality of $\sum w(1,v)(1,v)^\top$ with the matrix formed as follows.

1. Its leading entry is $N$. Put all single counts in the first row and column and on the remaining diagonal.
2. For every input pair whose two outputs lie in the support, add its weight to both output positions $(i,j),(j,i)$ in the length block. If the lengths agree, add twice to the same entry.

The short-long entries count all companions by short type. Subtracting these from the long counts leaves exactly the residual singles assigned to classes with no short line. Thus the distribution realizes all length counts and all same-class length pair counts entering the tests. This is a statement about multiplicities. It supplies no choice of simultaneous Euclidean directions or actual lattice vectors.

## All angular orders

For either the four short input types or the eight class types, start a matrix in each order $2j$ with the diagonal of single weights. For every relevant pair of weight $w$ insert $w C_{2j}(t)$ symmetrically at the two type positions, with repetitions as above. The squared cosines are respectively

$$
t^2=\frac{(r+s-a)^2}{4rs},\qquad
t^2=\frac{(r-s)^2}{ab}.
$$

The global matrix of order zero is exactly $MM^\top$, so the augmented one is $(1,M)(1,M)^\top$. In particular the pair totals are exact for each pair of input types. For classes, the order-zero augmentation is the preceding sum over the 84 profiles. The checker also verifies the matrix with the constant row and column deleted and the residual long diagonal subtracted. This last matrix tests the optional occupancy reduction against arbitrary feature values.

The checker verifies positive definiteness at orders $2,4,\ldots,160$ by rational Schur complements, both globally and inside classes. It verifies $t^2\le9/16$ in both calculations. For $j>80$, use the [spherical average formula](../windows23/BARRIER.md#short-lines-and-pairs), with $U$ a coordinate on the unit sphere in $\mathbb R^{22}$. Then

$$
|C_{2j}(t)|\le \mathbb E(9/16+7U^2/16)^{80}=b_*.
$$

In every row the order-zero row sum, minus the single weight, times $b_*$ is less than that single weight. This yields positive definiteness by strict diagonal dominance, including any repeated-type pair contributions on the diagonal. The positive matrices give the required signs against all positive semidefinite forms by taking their trace products after applying the feature maps.

## Radial part and conclusion

Put $R=11/2$, $A=\texttt{vol}/10^9$, $\eta=A/(V_{23}R^{23})$. Assign twice each single weight as vector mass uniformly on its sphere. With $A_q$ the resulting total mass at squared length $q$, use

$$
\mu=\delta_0+\sum_q A_q\sigma_{\sqrt q}+\eta\,{\bf1}_{|x|>R}\,dx .
$$

Here $\sigma$ is uniform probability on a sphere. As in the [radial functional proof](../windows23/BARRIER.md#a-radial-functional-for-all-nonnegative-fourier-transforms), its Fourier transform is $\eta\delta_0+G(2\pi|y|)\,dy$. The [integer Fourier verifier](../windows23/fourier.py) proves $G>0$ on $[0,40]$ by Taylor bounds and Bernstein subdivision and on the whole remaining ray by the spherical recurrence. It bounds $\pi$ rationally to prove $\eta>0.512482$. Hence $\int f\,d\mu\ge\eta\widehat f(0)$. The continuous part is supported where the scalar test gives $H\le0$.

Sum the direct certificate inequalities with the weights above. Nonnegativity of the global and class forms gives, in [the notation of the proof](PROOF.md), for $B=f(0)+\epsilon+h/2+g/(2N)$,

$$
B\ \ge\ \eta\widehat f(0)+\frac{\lambda}{N}\,1509081.
$$

For density take $\lambda=0$ and $\widehat f(0)>0$. The proposed upper bound $B/\widehat f(0)$ is at least $\eta$. At $D\le4$ and $\lambda>0$, the proposed window bound $N(B-\widehat f(0)/2)/\lambda$ is at least 1,509,081 since $\widehat f(0)\ge0$. A direct proof via the $0.020$ window would require at most 4,242. Both conclusions follow.

## Which constraints matter?

[check_witnesses.py](check_witnesses.py) applies the new class moment tests with the five short and five long features of `n23.json` to the two [old formal examples](../windows23/BARRIER.md). Both have explicit negative quadratic values in **each** of orders zero and two. Those computations use rational directions with denominator 10,000. They show that the new constraints exclude the old data.

The next distinction concerns integer multiplicities. For a short line $z$ of squared length 7 let $p_z$ count its class companions of squared length 9. Write $T_9=\sum_z p_z$, $Z_7$ for the number of such $z$, and $P_{99}$ for all unordered same-class pairs at squared length 9. For every nonnegative integer $m$,

$$
P_{99}\ge\sum_z\binom{p_z}{2}\ge mT_9-\binom{m+1}{2}Z_7.
$$

This follows from $(p_z-m)(p_z-m-1)\ge0$. Each companion pair has a unique inverse pair of short lines. The sharpest chord uses $m=\lfloor T_9/Z_7\rfloor$ when $Z_7>0$. This gives a linear inequality to add to the numerical search. The following three runs have the same short counts. Their lower bounds on the **output of the direct method** apply with the extra tests indicated.

| Data | Extra test beyond class forms | $P_{99}$ | Required by chord | Certified $\eta$ exceeds |
|---|---|---:|---:|---:|
| [limit](limit.json) | none | 288,977,242 | 289,089,600 | 0.512746 |
| [chord](chord.json) | all chords at 7 and 9 | 287,653,476 | 287,643,460 | 0.512782 |
| [distribution](distribution.json) | full integer length profiles | 289,021,926 | 288,739,380 | 0.512482 |

The first run fails the integer test by 112,358. The second satisfies it. The third gives the theorem above. These are feasible witnesses at different numerical settings. Their coefficients are not claimed to be extremal. All three pass the [original orthogonality and representation constraints](../windows23/README.md#two-additional-inequalities-valid-for-lattices). Indeed the sets strictly between 4 and 4.05 and from 7.95 up to but excluding 8 have zero weight, and the checker tests the two bounds on orthogonal pairs directly.

For reproduction [find_limit.py](find_limit.py) uses a semidefinite program with fixed short counts and exact pair total constraints, then a linear program with frequency refinement and integer rounding. The largest entry of each input-pair type absorbs its rounding error. [fit_distribution.py](fit_distribution.py) first solves a linear program over integer length profiles, reserving some profiles for corrections. After rounding it uses first and second finite differences to restore the single and pair totals. The proof checks the resulting equalities directly.
