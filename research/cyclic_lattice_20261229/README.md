# Lattice sphere packings in dimensions 1–48

Research notes, 29 December 2026. A [separate review](URBAN.md) examines Urban’s 16D proofs and independently checks the lattice kissing bound of 4,320.

**Results.** This search yielded five partial results. Establishing a global lattice optimum in a further dimension remains open. The [comparison with lower bounds](MATCH.md) covers both lattice and unrestricted packings.

1. In 13–15D and 17–23D we obtained upper bounds on density for **all lattices**. These improve on [Henry Cohn’s lattice table](https://cohn.mit.edu/sphere-packing/#lattice-data) by 4.41% to 20.50%. [Proof and verification](PROOF.md)
2. In 13–23D the proof gives the **exact optimum** under the additional assumption that all inner products are integral after normalization. [Kedlaya’s theorem](https://arxiv.org/pdf/2612.34060) supplies the even case and attainment. The certificates here rule out the odd case. In 25–28D we exclude strictly denser integral competitors. In 29–48D the known bounds and integrality of the determinant suffice for the same conclusion. [Proof and scope](INTEGRAL.md)
3. In the ten dimensions of the first result we bound how many inner products must be far from integers in any hypothetical optimum that beats the record. [Quantitative bound](ROUNDING.md)
4. In 23D the bound matches the density of $\Lambda_{23}$ if the shortest vectors contain an antipodal spherical 7-design with an odd number of pairs. No integrality assumption on inner products is needed. The parity condition can also be dropped if the reduced denominator of the normalized Gram determinant is not a multiple of $3^{23}$. [Proof using dual lattice moments](DESIGN23.md)
5. If the 23D lattice record can be improved, every global lattice optimum must have at least 1,401 antipodal pairs with squared lengths in the union of $(4.01,5.99)$ and $(6.01,7.99)$. [Proof and three other thresholds](WINDOWS23.md)

These computer-assisted proofs are drafts. The checks ran locally. We make no claim of priority, independent peer review or formal verification of the new results. The comparison uses the table on the date above.

## Optimization problem

The centers are all integer linear combinations of $n$ independent vectors. They form a lattice $L$. Scale it so that the shortest nonzero vectors have length 2, which permits unit balls. The Gram matrix $G$ records the inner products of the basis vectors. A fundamental cell has volume $\sqrt{\det G}$. The occupied fraction of space is

$$
\Delta(L)=\frac{\pi^{n/2}}{\Gamma(1+n/2)\sqrt D},\qquad D=\det G,\qquad
\min_{0\ne m\in\mathbb Z^n} m^\top Gm=4.
$$

Proving optimality for a known lattice with Gram determinant $d_n$ requires proving $D\ge d_n$ for every feasible matrix. Local optimality alone is insufficient. The lattice kissing number counts all shortest vectors, including both signs.

In [Cohn’s lattice table](https://cohn.mit.edu/sphere-packing/#lattice-data) the lower and upper bounds agree in 1–12D, 16D and 24D. This leaves 34 open dimensions through 48D. For each dimension [scope.csv](scope.csv) records the exact target determinant, the reciprocal of the squared center density. The label `gap` refers to the problem over all lattices.

## Density comparison

The reduction is $100(1-U/U_{\rm table})$, where $U$ is the certified upper bound. In the last column $L$ denotes the density of the best known lattice. A ratio closer to 1 means a narrower relative gap. The densities are occupied volume fractions. [Source data](results.csv)

| n | $d_n$ | Known density $L$ | Cohn upper bound | Certified $U$ | Reduction | Approx. $U/L$ |
|---:|---:|---:|---:|---:|---:|---:|
| 13 | 972 | 0.0292084309281079… | 0.0420235135625774 | 0.04017146278516134 | 4.41% | 1.37534 |
| 14 | 768 | 0.0216240960824471… | 0.0339968524200187 | 0.02835323918213151 | 16.60% | 1.31119 |
| 15 | 512 | 0.0168575706567626… | 0.0251639092227021 | 0.02029141957074882 | 19.36% | 1.20370 |
| 17 | 256 | 0.0088113191823211… | 0.0133554624574551 | 0.01076890078527797 | 19.37% | 1.22217 |
| 18 | 192 | 0.0059283687184694… | 0.0102097902193019 | 0.00811713233425704 | 20.50% | 1.36920 |
| 19 | 128 | 0.0041208062797686… | 0.0076312827957443 | 0.00618964935369609 | 18.89% | 1.50205 |
| 20 | 64 | 0.0032258614237517… | 0.0058128746402905 | 0.00488942714621154 | 15.89% | 1.51570 |
| 21 | 32 | 0.0024658847115024… | 0.0044091934123106 | 0.00386171602901514 | 12.42% | 1.56606 |
| 22 | 12 | 0.0021276601452758… | 0.0033300672928229 | 0.00294606457118747 | 11.53% | 1.38465 |
| 23 | 4 | 0.0019053281934260… | 0.0025265652019048 | 0.00226205713913730 | 10.47% | 1.18723 |

All entries in column $U$ are upper bounds. The search produced no new packing constructions. Short trials of the same method in 25, 26, 27, 28, 30, 32, 36, 40, 44 and 48D yielded no certified improvements. The parameter search there was limited.

## How earlier proofs depend on dimension

* **9D.** At a global optimum the shortest vectors determine the quadratic form. Otherwise a symmetric perturbation vanishing on those vectors could decrease the volume. Such forms are called perfect. Voronoi’s algorithm enumerates finitely many of them up to similarity. [Dutour Sikirić and van Woerden](https://arxiv.org/abs/2508.20719) found 2,237,251,040 classes in dimension 9 alone.
* **10D and 11D.** [Rémi Géraud-Stewart and David Naccache](https://eprint.iacr.org/2026/2825) take sections perpendicular to a shortest dual vector. For a primitive dual vector $u$ the section has Gram determinant $D|u|^2$. In 10D a single section reduces the problem to rank 9, with three reference forms after filtering. In 11D two sections are needed and ten local cases survive preliminary exclusions. The arguments use contact geometry and finite coverings by rational sets. The analytic part in Lean relies on external enumeration and exact checkers. We did not repeat that enumeration here.
* **12D.** The Hermite constant is $\gamma_n=4/D_{\min}^{1/n}$. With the 11D result, Mordell’s inequality $\gamma_n\le \gamma_{n-1}^{(n-1)/(n-2)}$ at $n=12$ gives exactly $4/\sqrt3$. The Coxeter–Todd lattice attains that value. The next step in 13D gives only $D\ge (729/4)^{13/11}$ against a target of 972.
* **16D.** [Urban](https://github.com/JUrban/hl-bw16-optimality/blob/6ed79913de70222b8ecdb5f67316003f019eb290/papers/lattice.pdf) uses lattice addition. The vectors $x+y$ and $x-y$ lie in the same class modulo $2L$. If one is short it completes a triangle, allowing control of the sum of three contributions. Spherical harmonics and Poisson summation then constrain the shape of a nearly optimal lattice. Exact equality needs a quantitative estimate strong enough to round the form and use perfection. [Further details and the lattice kissing problem](URBAN.md)

## Remaining steps toward exact bounds

The smallest ratio of upper to lower bounds occurs in 23D. The 15D ratio is close, in a smaller dimension. Both give concrete targets.

Choose one representative of each pair $\pm x$ with $0<|x|^2<10$. Mark an ordered pair $(x,y)$ when the distance from $x\cdot y$ to the nearest integer exceeds $1/25$. In 15D every perfect lattice beating the record must have at least 1,913 representatives with at least 1,913 marked partners each. In 23D both thresholds are 807,701. The count includes the diagonal.

Two estimates give the result. Shifted Poisson summation forces a vector with few violations to lie near the dual lattice. A degree-two harmonic estimate guarantees many substantial projections in every direction. Together these yield a single symmetric rounding with operator norm error below $1/4$. Perfection completes the argument. [Thresholds and derivation](ROUNDING.md)

We still need an upper bound on the number of violations in a candidate lattice. One approach would be to majorize the violation indicator by a nonnegative function and prove that its sum over ordered pairs is below the threshold $k^2$ in [the rounding argument](ROUNDING.md). The current angular test covers $|x|^2<8$. Extending it to squared lengths from 8 to 10 encounters a counting problem, since one class modulo $2L$ can already contain several short pairs. A separate approach to 13D would be to constrain nearly optimal 12-dimensional sections tightly enough to cover every extension by one rank.

Integrality must hold after normalization. Multiplication by a common denominator also multiplies the minimum, weakening the bound at minimum 4. In 28D the record determinant is $9/4$, so the normalized record Gram matrix cannot be integral. In 31–48D the determinant is below 1. Direct rounding to integral inner products at the same scale cannot recover the record examples in those ranks.

## Verification

The main checks require Python 3.10+ and NumPy. The independent univariate checks and the 16D test also use SymPy. We tested Python 3.13.12, NumPy 2.5.4 and SymPy 1.14.0. The wrapper looks for a project `.venv`. Run `sh verify.sh` in this directory after installing the [dependencies](requirements.txt). To run individual checks, substitute your interpreter for `python3` below.

```sh
python3 -B replay.py -j 4
python3 -B crosscheck.py
python3 -B check_kissing16.py
python3 -B check_targets.py
python3 -B check_design23.py
python3 -B check_windows.py
```

* [replay.py](replay.py) checks ten general lattice bounds, fifteen odd-lattice exclusions and twenty rounding bounds. It compares the results with the tables. [Log](REPLAY.txt)
* [crosscheck.py](crosscheck.py) constructs Laguerre polynomials by recurrence and isolates their real roots with SymPy. It rechecks 200 one-dimensional sign conditions, including both rays of each general lattice bound. The main verifier handles the multivariate tests. [Log](CROSSCHECK.txt)
* [check_kissing16.py](check_kissing16.py) reconstructs Urban’s inequalities directly from the 103 numbers in the paper. [Log](KISSING_REPLAY.txt)
* [check_targets.py](check_targets.py) compares known lower bounds and tests the direct bounds for exact equality. [Log](TARGETS.txt)
* [check_design23.py](check_design23.py) verifies the arithmetic of the conditional 23D moment argument. It also needs the general bound checked by [replay.py](replay.py). [Log](DESIGN23.txt)
* [check_windows.py](check_windows.py) verifies four short-vector counts in 23D. It also needs the 22D density certificate checked by [replay.py](replay.py). [Log](WINDOWS23.txt)
* For a quick check of the odd case, `python3 -B check_odd.py` uses only the standard library. [check_round.py](check_round.py) relies on lower-rank results. The full argument also needs a successful run of [check.py](check.py). The verifier rejects `-O` and `-OO` because it relies on `assert`.

The proofs identify the external mathematical results they use. The scripts take these as inputs. Verification uses the supplied certificates and requires no search for coefficients.

## Searching for certificates

[find_cyclic.py](find_cyclic.py) solves an approximate semidefinite program, searches a denser grid for violations and adds the violating points as constraints. It draws on [Urban’s criterion](https://github.com/JUrban/hl-bw16-optimality/blob/6ed79913de70222b8ecdb5f67316003f019eb290/papers/lattice.pdf) and [his research branch](https://github.com/JUrban/sp2/tree/research/solo16). [find_odd.py](find_odd.py) and [find_round.py](find_round.py) search for auxiliary polynomials for the two other arguments. The search used Python 3.12.16, NumPy 2.0.2, SciPy 1.13.1, CVXPY 1.6.3 and Clarabel 0.10.0.

The following commands write trial candidates to separate files.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
DENSE=51 ITER=36 TOL=1.5 python3 -B find_cyclic.py 13 79 7 7 16 35 candidate
python3 -B check.py candidate.json
python3 -B find_odd.py 13
python3 -B check_odd.py candidate-odd13.json
python3 -B find_round.py 13
python3 -B check_round.py round candidate-round13.json
python3 -B check_round.py width candidate-width13.json
```

For the density search in 13, 14, 19 and 22D we used the example parameters with `S=16` through 15D and `S=18` above. In 18, 20 and 21D we used degree 61, block sizes 6 and 6, `S=min(n,18)` and width 29. The first run used `DENSE=42 ITER=24 TOL=0.25` with output name `warm`, followed by `DENSE=56 ITER=27 TOL=2 START=warm.npz`. The numerical solver sometimes warns about accuracy. Repeating the search may give different coefficients. The proof uses the supplied integer files and verifies the conditions on continuous domains.

The 29 December refinements used `15 95 8 7 16 35` in 15D, `17 79 7 7 16 35` in 17D and `23 101 7 7 18 35` in 23D. We reused grids from the preceding degrees. In 23D we also tested the neighborhood of $(1,1,1.50165)$ alongside points identified by sign checks. The final certificates pass on the full continuous domains independently of which sample points the search used.
