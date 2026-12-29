# Complete hexacode cosets in 12 through 16 dimensions

We test the [mixed Eisenstein construction](../mixed_eisenstein_qr_lifts_12_19_20261127/README.md) with arbitrary coupling between the ternary labels and the quaternary cosets. The restriction here is that each selected coset contributes all 64 words at one fixed ternary label. The certificate does not cover arbitrary partial cosets.

## The finite quotient

Use six triangular periods as in [layers.md](layers.md), and the subgroup $B$ in each plane. In this note the cost unit is **six times** the squared distance. The four local costs are $0,3,4,1$. With $\omega^2=\omega+1$ over $\mathbb F_4$, take the hexacode
\[
 H=\{(a,b,c,a+b+c,a+\omega b+\omega^2 c,a+\omega^2 b+\omega c)\}.
\]
It has size 64 and minimum Hamming distance four. The horizontal period has covolume 27 and every whole coset has internal minimum cost 12. The alphabet for whole cosets is
\[
   \mathbb F_3^6\times(\mathbb F_4^6/H)
   \cong\mathbb F_3^6\times\mathbb F_2^6 .
\]
Use the last three quaternary coordinates as the offset $v$, since the first three form an information set. Write $T$ for the support of a ternary difference. The cost of the corresponding pair of cosets is
\[
 g(T,v)=|T|+3\min_{h\in H}
   |\operatorname{supp}(h+(0,0,0,v))\mathbin{\triangle} T|.
\]
[hexagonal12.py](hexagonal12.py) computes every entry. The maximum is 8, reached precisely when $v=0$ and $|T|=2$ or 5.

At minimum cost $D$ the radius is $\sqrt{D/24}$. For $M$ cosets the center density is $M(D/12)^6/27$. A nonempty construction satisfies $0<D\le12$. Here are bounds $c(d)$ on the number of cosets at integer threshold $d=\lceil D\rceil$.

| Minimum cost | 1–2 | 3 | 4 | 5 | 6 | 7 | 8 | 9–12 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Upper bound | 46,656 | 3,721 | 729 | 141 | **63** | 18 | 8 | 1 |

The first bound is the alphabet size. At threshold 8 all offsets agree and the squared distance over $\mathbb F_3$ is 2 between any two labels. Subtract one label. The remaining Gram matrix has diagonal 2 and off-diagonal 1, hence rank at least $M-2$, at most six.

For the other bounds [hex_weights.json](hex_weights.json) stores nonnegative integer spectral weights. Each of the 64 rows selects the support of a ternary character and each of the 64 columns a binary character. In the ternary factors multiply the character average by 2 per coordinate, producing rows $(2,2)$ and $(2,-1)$ for zero versus nonzero differences. On the binary offset take the ordinary Walsh transform. Each resulting function $F$ is positive definite by construction. If $-a<0$ is its maximum on the allowed differences, summing over ordered pairs gives $M\le1+\lfloor F(0)/a\rfloor$. The verifier applies the transforms and checks every sign and ratio with integers.

All entries satisfy $c(d)d^6\le12^6$. A single coset at 12 and every ternary label at offset zero at 4 both attain center density $1/27$. In particular the proposed 65-coset construction at 6 is impossible.

## Paired sites with one to four additional coordinates

Let $e\in\{1,2,3,4\}$. At every site of the normal lattice choose an arbitrary collection of whole cosets in the same fixed horizontal grid. Empty collections are permitted and the assignment may be aperiodic. Write the normal lattice as $s\Lambda$, where $\Lambda$ has minimum length 1 and covolume at least $v_e$. The respective $v_e^2$ are $1,3/4,1/2,1/4$, including the unit-minimum versions of the line, triangular lattice, FCC and $D_4$. Suppose $s$ is at least the sphere radius. Both the horizontal and normal scales can vary.

Let $D$ be six times the overall squared separation and $t=6s^2/D\ge1/4$. For two adjacent sites in the direction of a shortest normal vector, the required horizontal costs within a site and between sites are
\[
 d=\lceil D\rceil,\qquad b=\max(0,\lceil D(1-t)\rceil).
\]
The combined number $m$ of cosets is at most $2c(d)$. If $b>0$ it is also at most $c(b)$ by taking the union. Two further inequalities use the Fourier transform on the previous group times a two-element height group. Combine the two transformed weight arrays by addition within a site and subtraction across sites, then apply the same bound on the allowed pairs. This proves
\[
 m\le1170\quad(d\ge4,\ b\ge3),\qquad
 m\le105\quad(d\ge6,\ b\ge5).
\]

Averaging over adjacent pairs bounds the mean site population by half the corresponding pair cap $m$. This works for upper densities by taking growing boxes, since each site is counted twice apart from boundary terms. The overall center density is bounded by
\[
 \delta\le\frac{m}{54v_e}(D/12)^6(2\sqrt t)^{-e}.
\]
For fixed integers $d,b$ replace $t$ by its lower bound $\max(1/4,1-b/D)$. The resulting bound is nondecreasing in $D$. On the nonconstant branch the variable factor is $D^{6+e/2}/(D-b)^{e/2}$, increasing when $D\ge(1+e/12)b$, which follows from $D\ge4b/3$. Thus substituting $D=d$ gives a valid upper bound. The verifier checks the squared ratios for all integer pairs.

| Dimension | Comparison center density | Bound on squared ratio |
|---|---:|---:|
| 13 | $9/256$ | $16384/19683$ |
| 14 | $25/(384\sqrt3)$ | $196/225$ |
| 15 | $2^{-9/2}$ | $1225/1296$ |
| 16 | $1/16$ | $1225/1296$ |

In dimension 13 the same conclusion holds for arbitrary ordered normal positions with successive gaps at least the radius. Apply the two-site estimate separately to each gap, with that gap as $s$, and sum the resulting bounds proportional to gap length. Finer grids and independent continuous horizontal changes of registry are outside this calculation.
