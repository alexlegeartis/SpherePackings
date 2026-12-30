# Bounds for specific packing families

[Study overview](README.md) · [Original derivation](https://github.com/alexlegeartis/SpherePackings/blob/9eb9ca66d7c6a0ad017e519c9a32eb2ab6613f1c/research/packing_outlook_20261230/LIMITS.md) · [Research catalog](../CATALOG.md)

Depth means $d_L(t)=\min_{x\in L}\|x+t\|^2$. Comparisons within one dimension give the same ratio for center density and occupied fraction.

## Two shifted copies of D₅ or D₇ in 33D and 35D

Use the [horizontal kernel](../e7_a11_39_20261229/README.md#construction-and-normalization) $H\subset E_7^4$ of covolume $2^{15}$ and squared minimum eight. At each occupied vertical point place a full translate of $H$ with common orientation. Allow arbitrary omissions and independent shifts in $(\tfrac12 E_7^*)^4$ up to common translation. Require squared minimum at least eight and squared length multipliers $h,s\ge1$ horizontally and vertically.

* In 33D take two copies of $D_5$ at arbitrary relative shift with slopes $(1,14,15,22)$ or $(0,1,14,15)$.
* In 35D take two copies of $D_7$ at relative shift $(1/2)^7$ with the first slopes only.

At radius $\sqrt2$ the density is at most $\sqrt{24/25}$ times the reference. One full copy at unit scale has center density $2^{(28+k)/2}/2^{16}$ for $k=5,7$. Both would give $\sqrt{3/2}$ times $4/\sqrt3$ or $8/\sqrt3$ respectively. Volume settles the case $h^{14}s^{k/2}>5/4$. Otherwise $h<1.017$, with $s<1.094$ for $k=5$ and $s<1.067$ for $k=7$. Rescaling a larger minimum is valid only if these hypotheses still hold.

### Finite checks

[depth.cpp](depth.cpp) uses the [local tables and symmetries](../e7_a11_39_20261229/verify.cpp) to convolve four minimum tables at each of 2,737,881 mask representatives per model, for all 8,192 syndromes. Distances are stored as eight times their squares. Both maximum depths are $13/2$. In the first model every depth above six has form

$$\tfrac12(m_1r,m_2r,m_3r,m_4r)+y,\quad |m|=3,\quad y\in E_7^4/H,$$

where $r$ has simple-root mask 82. Each of four masks has 72 such syndromes. [banks.py](banks.py) recomputes twice the depths $d(m,y)$ for the sixteen radical masks using [neighbors.py](../mixed_neighbors39_20261229/neighbors.py). For a nonzero mask the possible carry 4096 has no effect. Deep syndromes lie on the respective lines

$$\ell_a=\{(x,ax,e):x\in\mathbb F_{64},e\in\mathbb F_2\},\quad a=0,25,24,23.$$

Two lines share two labels. Distinct weight-three masks differ at depth at most five. On each line set $A(x,y)$ if $d(0,x+y)\ge12$ and $B(x,y)$ if $d(m,x+y)=13$. Indexing by $(x,e)$ gives identical matrices. Each of the 10,080 five-cliques through zero for $A$ has exactly one sixth vertex forming an $A$-clique with a common $B$-neighbor.

### 33D

Round the coordinates of the shift. If the largest absolute error is $a\le1/2$, parity correction costs at most $1-2a$. Convexity gives $5a^2+1-2a\le5/4$. The resulting displacement matches both copies bijectively. Since $(13/2)h+(5/4)s<8$, at most one site per pair is occupied.

### 35D

At an odd-sum integral center $c$ consider the fourteen sites $X=c\pm e_i$ and 64 sites $Y=c+(\pm1/2)^7$ of prescribed sign parity. Let $t,u$ be their occupancies. A match means agreement on the sign of the axis of $X$, giving vertical square $7/4$ before scaling.

A match needs horizontal depth above six since $6h+7s/4<8$. Two matches to one $Y$ use different axes with identical fractional masks since $5h+2s<8$. Their integral difference has depth at least six. After translation their labels lie on a common line. All occupied $X$ labels are distinct since $4s<8$. Five common matches determine the line. The clique test excludes seven matches and forces a common sixth whenever two sixes agree on five.

Enumerate opposite pairs and singles for both sign parities. For five pairs and one single or six pairs without singles, flip the signs of the first pair and the empty axis to group six-match patterns. For four pairs with three singles or five pairs with two singles fix the signs of the full pairs. Distinct sixes in a group share five matches. The resulting bounds imply $32t+3u\le512$, immediate for $t\le10$.

| $t$ | 10 | 11 | 12 | 13 | 14 |
|---:|---:|---:|---:|---:|---:|
| Maximum allowed $u$ | 64 | 48 | 32 | 32 | 0 |

Averaging gives $448p+192q\le512$ and, by exchanging copies, $192p+448q\le512$. Thus $p+q\le8/5$. For nonperiodic sets sum in the same large cube with inverse-side boundary error before taking the upper limit. The ratio is at most $(4/5)\sqrt{3/2}$.

## The MW92 plane in 93–96D

The [two-block model](../mw92_cyclic_93_96_20261128/README.md#the-cyclic-model-and-its-torsion-label) has squared minimum 16 and covolume $47^7$. Every nonzero class of $L_1/L\cong\mathbb F_{47}^2$ has two orbits of vectors of square twelve spanning 92 dimensions. Hence depth is **at most** twelve on the plane.

[contacts.json](contacts.json) stores pairs $a,b$ and $c,d$ of length 47 for lines $(i,1)$ followed by $(1,0)$. Subtract four from each digit and divide by two for the physical vectors. [mw92.py](mw92.py) reconstructs all nonzero multiples by permutations and signs. It checks sums, moments through degree three, both binary codes, divisibility of $Pa-2b$ by four and membership of the quotient in the second code. Simultaneous cyclic shifts preserve each class.

In the ring modulo $X^{47}-1$, $ad-bc$ is nonzero. Each block sums to zero. A zero at any nontrivial root of unity would imply divisibility by both $\Phi_{47}$ and $X-1$. Thus both blocks are spanned at every nonzero frequency. The orbit sums vanish, so in any unit direction some vector has negative projection, uniformly bounded away from zero by compactness. Moving distance $r$ gives depth at most $12-2\varepsilon r+r^2$ locally.

For full parallel translates over points in $\mathbb R^k$, $1\le k\le4$, require every difference modulo $L$ to lie in that neighborhood of the plane. Squared minimum 16 forces normal distance at least two. The optimum densities give the values of $A_1,A_2,D_3,D_4$. For arbitrary normal points in 4D use the [project's exact-value convention](../../records/METHODS.md#exact-values). A lattice arrangement needs only the classical lattice bound.

At squared minimum $13\le\mu\le16$ the squared density ratio is at most

$$(\mu/16)^{92+k}(4/(\mu-12))^k.$$

The logarithmic derivative can change sign only from negative to positive. The endpoint values are below one at 13 and one at 16. Other phases, partial layers and parent deformations remain open.

## MW92 projections in 86–89D

For $k=92-n$ append the negative sum to $k$ rows $B$. With $H=47BG^{-1}B^T$ and $U=\{0,e_1,\ldots,e_k\}$, the [projection formula](../mw92_dual_20261212/README.md) for a surjective integer map and $\beta<16$ gives

$$\delta^2\ge\frac{(k+1)^2((16-\beta)/4)^n}{47^{14-k}\det H},\qquad \beta=\max_{x,y\in U}47(x-y)^TH^{-1}(x-y).$$

[targets.py](targets.py) tests formal matrices of diagonal 182 with off-diagonal row sum −182 distributed as evenly as possible. Realization is a separate condition.

| $n$ | Formal gain | Inner products tested | Neighbors per starting row |
|---:|---:|---:|---:|
| 86 | 9.587% | −33 to −28 | 3410 |
| 87 | 9.006% | −39 to −34 | 2020 |
| 88 | 6.980% | −48 to −43 | 768 |
| 89 | 4.812% | −63 to −58 | 114 |

[normals.py](normals.py) uses transposes of isometries $A,W,J$ and negation. Rows one and four of the seven-shift 86D construction give disjoint signed orbits of size 51,888 each in metric $47G^{-1}$. Neither starting row has a neighborhood containing a $k$-clique in the stated interval. Symmetry excludes $k+1$ such rows even without the zero-sum condition. Other norm-182 vectors, mixed norms and wider intervals remain outside the test.
