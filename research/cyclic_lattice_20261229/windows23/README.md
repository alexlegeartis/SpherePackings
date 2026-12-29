# How far can the 23D short-vector test go?

The target remains open for arbitrary lattices. The exact [checks](REPLAY.txt) give a stronger necessary condition on a better optimum, a limit on proving the reverse inequalities by the [cyclic criterion](../PROOF.md), and two extra constraints that distinguish the formal examples from lattices. These are computer-assisted research notes. No claim of priority or independent review is made.

Use squared minimum 4, Gram determinant $D$, and count one line for each pair of opposite nonzero vectors. Define

$$
B_{a,b}=\#\{\{\pm x\}:q(x)\in(4+a,6-b)\cup(6+b,8-b)\},\qquad B_a=B_{a,a}.
$$

## A stronger restriction on any better optimum

**Theorem.** For a perfect 23-dimensional lattice with $D\le4$, either the lattice is even integral with $D=4$, or **all** the new lower bounds hold. Thus if any one new bound fails, the lattice has exactly the record density. In the first case every count vanishes. No uniqueness claim is needed. A global density maximizer exists and is perfect, so a strict improvement of the record would force the second case.

| $a$ | $b$ | [Previous lower bound](../WINDOWS23.md) | New lower bound |
|---:|---:|---:|---:|
| 0.005 | 0.005 | 1,753 | 5,715 |
| 0.010 | 0.010 | 1,401 | 5,337 |
| 0.015 | 0.015 | 974 | 4,853 |
| 0.020 | 0.020 | 452 | 4,243 |
| 0.025 | 0.025 | | 3,478 |
| 0.030 | 0.030 | | 2,525 |
| 0.035 | 0.035 | | 1,352 |
| 0.038 | 0.038 | | 525 |
| 0.040 | 0.040 | | 384 |
| 0.050 | 0.050 | | 207 |
| 0.005 | 0.080 | | 1,482 |
| 0.020 | 0.060 | | 1,161 |

The [rounding proof](THRESHOLDS.md) uses a character of prescribed length and a cap bound for the exceptions. The tests at $a=b=0.040$ and $0.050$ use an alternative argument with a basis of 23 vectors. In particular a hypothetical better optimum needs at least 207 lines even in $(4.05,5.95)\cup(6.05,7.95)$.

## The obstruction to the proposed upper bound

To close 23D by the $a=0.020$ test it would now suffice to prove $B_{0.020}\le4242$ for a hypothetical better optimum. The following limits apply to **direct bounds in the stated criterion**.

* [count.json](count.json) forces any such direct upper bound to be at least **8,000,000** for each of the four original counts. The elementary class cap is $2^{23}-1=8,388,607$ before subtracting the minimum lines.
* [density.json](density.json) forces any direct upper bound on **center density** in the same family to exceed **0.5645**. The target is $1/2$. Multiply by the unit ball volume to convert to ordinary density.

The [proof](BARRIER.md) allows arbitrary radial Schwartz tests with nonnegative Fourier transform and all even harmonic orders, for the specified class prices with $0<\tau\le0.35$. Both examples are formal weights. They cannot come from lattices. The obstruction applies to the direct certificate before adding rounding or other geometric constraints.

## Two additional inequalities valid for lattices

Let $M$ count minimum lines. Let $k$ count lines of norm squared in $(4,4+a]$, $Z$ count those in $[8-a,8)$, $J$ count those at 8, and $N=2^{23}-1$. Use $0<a\le0.05$. Let $W$ count unordered pairs of orthogonal minimum lines. Let $T$ count unordered pairs of distinct minimum lines whose shorter output $x\pm y$ has squared norm in $[8-a,8)$. Then

$$
W\le11J,\qquad
B_a\le N-M-k-\left\lceil W/253\right\rceil-Z,\qquad
T^2\le Z\big(T+2kM+k(k-1)\big).
$$

For the first two bounds, all lines of norm squared 8 in a common class modulo $2L$ are mutually orthogonal. Their half-sums and half-differences have norm squared at least 4 and average 4. Thus there are at most 23 per class, and such a class has no short line. Each same-class pair at 8 corresponds bijectively to an orthogonal minimum pair. If there are $j$ lines at 8 in this class, its contribution is $\binom j2\le11j$ and at most 253. The three short counts $M,k,Z$ are disjoint from $B_a$. Every short line takes a different nonzero class. This proves the bounds.

For the third bound fix a short output $z$ in the last interval. Let $p_z$ be its number of representations counted by $T$. The other outputs $w$ are different lines in its class, of common squared norm $16-q(z)$. Each pair $w,w'$ gives distinct nonzero lines represented by $u=(w+w')/2$ and $v=(w-w')/2$ with

$$
8<q(u)+q(v)=16-q(z)\le8+a.
$$

At least one is in the set counted by $k$, and the other is there or minimal. The pair $u,v$ determines $w,w'$ up to signs and order, and their class determines the unique short line $z$. Consequently $\sum_z\binom{p_z}{2}\le kM+\binom k2$. Apply Cauchy–Schwarz to $T=\sum_zp_z$.

Both formal examples have $k=0$ at $a=0.05$, so they would require $T\le Z$.

| File | $T$ | $Z$ | $W$ | Lattice upper from $J$ and empty classes |
|---|---:|---:|---:|---:|
| count | 60,116,262 | 4,627,725 | 446,330,447 | 57,315,501 |
| density | 15,102,393 | 1,271,821 | 630,902,257 | 652,868,328 |

The first example fails both checks. The second passes the orthogonality bound and fails the representation bound. This distinguishes the two mechanisms. The [joint class calculation](../joint_classes/README.md) implements weighted versions of these constraints, improves the general density bound, and gives a [new obstruction](../joint_classes/LIMIT.md) even with integer counts in each class.

## Reproduction

Run `sh verify.sh` here with Python 3.10+ and NumPy available. Set `PYTHON` to an absolute interpreter path if needed. The script rechecks the rank-22 determinant input, then the [14 shifted Poisson records](thresholds.json) and both formal examples. The latter two checkers use only the standard library. The results are in [REPLAY.txt](REPLAY.txt). The verifiers check the supplied weights without invoking a numerical optimizer.

To repeat the numerical threshold search, run `python3 find_thresholds.py` with NumPy, SciPy and CVXPY (tested with 2.0.2, 1.13.1 and 1.6.3 respectively). It writes `proposed-thresholds.json` in the working directory. The barrier data can be verified without rerunning the optimization. Its search procedure is described in [BARRIER.md](BARRIER.md#how-the-weights-were-found).
