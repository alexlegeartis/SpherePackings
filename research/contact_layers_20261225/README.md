# Independent angular blocks and counts near contact

**25 December 2026.** The [table of strict bounds](BOUNDS.md) ([CSV](bounds.csv)) covers all 42 dimensions through 48D without an exact unrestricted density in [the dated Cohn listing](../cohn_listing_20261225/). The 5D–7D results use a separate [Voronoi argument](../vertex_transfer_20261225/). This directory proves the other 39 improvements. The comparison is against the displayed values on that date. These are proposed bounds, subject to independent review.

[Results and input hashes](results.json) · [Radial and angular inputs](radial/) · [New spherical inputs](caps/) · [Replay summary](replay.log) · [Search](search.py)

## What changes

* In **9–12D and 16D**, the outer angular polynomial can change shape independently of the inner one. This matters when two neighbours lie close to the edge of the kernel support. The mixed polynomial can give a larger pair allowance while the outer polynomial controls triangles with two long sides.
* In **13–23D and 25–41D**, one or more spherical code certificates limit how many neighbours can sit just beyond contact. In 16D we combine both changes. In 37D we add a tenth count at a cap of approximately 0.5001 and use the exact integer bounds from replay for the nine earlier inputs.
* In **42–48D**, we retain the earlier angular proof and raise the radial degree from 121 to 135. The additional improvements there are below 0.0001% of the previous project bound.

## Gram matrices and the triangle test

Use the [two-shell normalization](../two_shells_20261225/PROOF.md). Write $v$ for squared length in units of the squared minimum separation, $1+R$ for the support endpoint and $1+b$ for the split. For every normalized Gegenbauer degree $j$, let the matrix of the inner and outer features be

$$
 \begin{pmatrix} c_j & l_j \\ l_j & d_j \end{pmatrix},
 \qquad c_j,d_j\ge0,\quad l_j^2\le c_jd_j,\quad c_0=1 .
$$

Write $Q,L,Z$ for the polynomials with coefficients $c,l,d$. Missing inner coefficients are zero. Previously $d_j=k^2c_j$ was required. The exact determinant condition allows a different ratio in each degree. Take the unit inner vector of the degree-zero block for the origin, with the same scaling and signs as in the two-shell proof. The cross product of that vector with the outer vector is $l_0$. With $B=Q(1)$ and the original compact profile $h$, the resulting pair allowance per unit cost is

$$
 g(v)=\frac{h(v)}{B}
 \begin{cases}
 2-h(v) & v\le1+b,\\
 2l_0-Z(1)h(v)/B & v>1+b.
 \end{cases}
$$

The verifier proves the cyclic sign by the following partition.

1. Outside support, at most the term opposite the largest side survives. Its cosine is at most $1/2$. Both $Q$ and $L$ are negative through $1/2$, and $Z$ is checked on a larger interval.
2. With three inner sides the compact-profile proof applies. With three outer sides every cosine is at most $1-(1+b)/(2(1+R))$. Indeed the cosine decreases in the opposite squared side and increases in either adjacent squared side since $R<1$. The verifier excludes every real root of $Z$ on the interval from $-1$ to this maximum and checks the sign at both ends.
3. For a mixed triangle use the [two mixed cases](../two_shells_20261225/PROOF.md#mixed-triangles). In the case with two outer sides replace $k^2 Q(\beta)$ by $Z(\beta)$. The enclosure only uses an upper bound on this term, discarding it when negative. All scale and profile ratio bounds are unchanged. The proof covers both limits at the split.

Rows using a previous kernel retain its original one- or two-shell checks. All rows use the knots, profile and inner polynomial from [the compact profiles](../compact_profiles_20261212/certificates/) in 9–12D and 16D, and [the two-shell release](../two_shells_20261225/certificates/) elsewhere.

## Code counts and the radial problem

For each spherical input the original [Calistra C11 checker](../nested_counts_37_20261225/calistra/) proves a bound $M_i$ for unit vectors in dimension $n$ at inner product cap $s_i$. The [three-point argument](../nested_counts_37_20261225/PROOF.md) applies with $37,36,24$ replaced by $n,n-1$ and the file's block degree, and Gegenbauer parameter $(n-2)/2+k$. In particular the neighbours with $1\le v<\tau_i=1/(2(1-s_i))$ number at most $M_i$. We use the exact hexadecimal cap in each input. The [nine earlier 37D files](../nested_counts_37_20261225/caps/) are read directly from the earlier package.

**External input in 9D.** As in the [original proof](../compact_profiles_20261212/PROOF.md), the single count is the published average degree bound 373 of de Laat, de Oliveira Filho and Vallentin, [Theorem 1.4 and Table 2](https://arxiv.org/pdf/1206.2608#page=29), used at the slightly smaller squared cutoff $(1.003012)^2$. This proof does not rerun their SDP. An average is sufficient because the pair inequality is summed over centres.

Let $P,H$ be the [normalized Laguerre polynomials](../compact_profiles_20261212/PROOF.md) of the physical and Fourier sides. With $s=s_0v$ the verifier proves $H>0$ on the nonnegative ray and

$$
 e^{-s/2}P(s)\le Cg(v)+\sum_i(D_i/M_i)\mathbf1_{[1,\tau_i)}(v)
 \quad(v\ge1),\qquad C>0,\quad D_i\ge0.
$$

Here $\mathbf1$ denotes an indicator. Each threshold is checked with the outer allowance as well as the inner one. The pair checks use interval derivatives. Both unbounded rays are checked by exact polynomial construction and certified root isolation. By the periodic summation argument in the linked proof, the occupied density is bounded by

$$
 \frac{P(0)+C+\sum_iD_i}{H(0)}
 \frac{(s_0/8)^{n/2}}{\Gamma(1+n/2)} .
$$

In particular each nested constraint pays its own cost. No independence of the counts is assumed. The proof checks strict outward decimal endpoints for occupied and centre density.

## Replay

Run from this directory in the complete repository with an ordinary Python build and assertions enabled. Use a C11 compiler available as **cc**. No optimizer is needed for verification.

~~~sh
python -m pip install python-flint==0.9.0
python tests.py
python verify.py 9 16 34 --jobs 3
python verify.py --jobs 3
python ../vertex_transfer_20261225/verify.py
python catalog.py
~~~

## Numerical discovery and attribution

The [seed index](seeds.json) lists paths relative to [Chance Kremer / Calistra Labs at ed6b6ad](https://github.com/calistra-labs/calistra-math-proofs/tree/ed6b6ad2b93a44d1bd4b8960de01589a9558e0ce) and SHA-256 values. The new spherical inputs adapt those matrices under the [MIT license](../nested_counts_37_20261225/calistra/LICENSE). The [generalized transport example](../nested_counts_37_20261225/discovery/example.py) adjusts factors of the positive blocks using a regularized least-norm step, local maximization and subdivision. Final runs used different margins, restarts and denser boundary grids. The temporary sampling program in the search is separate from the unchanged verifier.

The [angular search](search.py) samples mixed triangles and approximates $l_j^2\le c_jd_j$ by linear inequalities $2t l_j-d_j\le0.996t^2 c_j$ on a finite signed grid. The sampled conditions are heuristic. The proof tests the actual determinants and continuous domains. The radial LP then adds cuts near local maxima with one cost variable per count.

To repeat a 16D search, place the indexed seed in this directory under the filename shown below. Use fresh output filenames.

~~~sh
python -m pip install numpy==2.5.2 scipy==1.17.0 highspy==1.16.1 mpmath==1.3.0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python ../nested_counts_37_20261225/discovery/example.py kissing_d16.cert.json sample.json --batch --cap .501 --growth .016
cc -O3 -std=c11 -ffp-contract=off -fno-fast-math ../nested_counts_37_20261225/calistra/bv3_c11_verifier.c -lm -o check-code
./check-code --cert sample.json
python search.py 16 candidate.json
cmp candidate.json radial/d16.json
~~~

Search output may depend on the platform. Only verified inputs support the published inequalities.
