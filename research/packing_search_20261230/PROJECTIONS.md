# Which projections can improve the diameter guarantee?

[Study overview](README.md) · [Original derivation](https://github.com/alexlegeartis/SpherePackings/blob/9eb9ca66d7c6a0ad017e519c9a32eb2ab6613f1c/research/packing_search_20261230/PROJECTIONS.md) · [Research catalog](../CATALOG.md)

Start with an $N$-dimensional lattice of Gram matrix $G$ and guaranteed squared minimum $m$. Project $k+1$ full parallel layers of dimension $n=N-k$ with affinely independent normal coordinates. If their squared diameter is $\beta<m$, subtracting the maximum loss gives squared minimum at least $m-\beta$. The bounds below apply to this guarantee. More layers, dependent labels or actual short-vector data require separate analysis.

Write $D_N=(m/4)^N/\det G$ and let $R_n$ be the [general reference](../../records/chronology.csv) squared center density. The [screen](screen.csv) uses the [lattice table](../../records/lattice-lower.csv) for the parent values and the lower endpoint in 26D for the denominator. Changing the parent density changes the screen.

## Volume

Let $Q$ be the Gram matrix of normal simplex edges at one vertex. Their lattice has index $I$ in the normal projection. Orthogonal volume decomposition gives full layer squared covolume $\det G\,I^2/\det Q$. Thus the guaranteed squared center density is

$$D=(k+1)^2\left(\frac{m-\beta}{4}\right)^n\frac{\det Q}{I^2\det G}.$$

For an $l$-simplex of squared diameter at most $\beta$ the edge Gram matrix $F$ satisfies $\det F\le(l+1)(\beta/2)^l$. Center the vertices at their barycenter as rows of $X$. The trace of $X^TX$ equals the sum of pairwise squared distances divided by $l+1$, at most $l\beta/2$. Apply AM–GM to its eigenvalues and use $\det F=(l+1)\det(X^TX)$.

Take $l=k$ and maximize at $\beta=mk/N$ to get

$$\frac D{R_n}\le\frac{D_N}{R_n}\frac{(k+1)^3}{I^2}\left(\frac{2k}{N}\right)^k\left(\frac nN\right)^n.\tag{1}$$

The screen displays the square root at $I=1$ and tests the squared threshold $(101/100)^2$ exactly. Of 4,560 pairs, 1,005 fail. For $k=1,2,3,4$ the 374 pairs leave 1, 3, 9 and 15 respectively. Eleven survivors have $n\le4$. The other seventeen have density-ratio ceilings below two, so $I>1$ precludes a gain.

## Normal restrictions

At index one choose coordinates $0,e_1,\ldots,e_k$. Let $B$ give the integer coordinate functions in the parent basis. For a scale $p>0$ put

$$H=pBG^{-1}B^T,\qquad Q=pH^{-1}.$$

Append the negative row sum to obtain the barycentric gradients. For any $j$ of the $k+1$ normals let $D_j$ be their scaled Gram determinant. The complementary face has dimension $l=k-j$ with edge Gram matrix $F$. Reordering vertices is unimodular and the complementary minor identity gives $\det Q=p^j\det F/D_j$. Maximize at $u=\beta/m=l/(n+l)$. A gain $D>g^2R_n$ requires

$$D_j<\frac{D_N}{g^2R_n}(k+1)^2(l+1)(2u)^l(4p/m)^j(1-u)^n.\tag{2}$$

Use $(2u)^l=1$ at $l=0$. In MW92 at $g=1.01$ the scaled squared norm in 89D must be below 199.151296 and each pair determinant in 88D below 35881.798.

For the sum over $s$ vertices the two parts of the partition give $k-1$ internal edges orthogonal to that sum. Add a connecting edge of value $\pm1$ to complete a basis. Apply the height formula and Fischer's inequality to the internal determinant. In (2) for $j=1$ replace $k$ by $s(k+1-s)$, a factor $2(k-1)/k$ for a pair.

## Small codimensions

[bounds.py](bounds.py) also checks $g=1$ for selected parents. Enumeration includes formal matrices satisfying necessary conditions even if unrealizable.

* For even unimodular parents of dimensions 8, 24, 48 and 72 take $p=1$. Squared norms are even and at least $m$, products integral. Test pair sums and differences against the minimum.
* For a primitive section perpendicular to a minimum vector $v$, lift each integral form to a parent vector $w$ with $c=(w,v)\in(-m/2,m/2]$. At scale $m$ the squared norm is $m(w,w)-c^2$ and products are congruent to $-c_ic_j$ modulo $m$. Require $\sum c_i=0\bmod m$ and test sums and differences after residue reduction. This covers 23, 47 and 71D sections.
* For the 46D section by the plane with Gram rows $(6,3),(3,6)$, reduce each lift modulo the triangular lattice. The planar component has square at most two, hence each nonzero projected normal has square at least four. The 42D requirement is below 3.58.
* For two layers in 71D and 79D enumerate one squared norm, even in the first case and integral at scale 41 in the second. [layers.py](layers.py) checks the MW80 denominators.

The [matrix log](bounds.txt) leaves four transitions at $k\le4,n\ge5$ for a gain above 1% in these models. They are 90→86, 91→87, 92→88 and 92→89.

## MW92 searches

Close [eight representatives](normals.json) under three [isometries](../packing_outlook_20261230/normals.py) and negation. The resulting 337,836 vectors are a finite search set. Completeness of the dual shells is unknown.

| Scaled square | Size of each of two signed orbits |
|---:|---:|
| 182 | 51,888 |
| 184 | 6,768 |
| 192 | 6,486 |
| 200 | 103,776 |

For 90→86 and 91→87 take the [sections](../lattice_lower_49_96_20261122/section_witnesses.json) and every section in the set with the same normal Gram matrix. In 91D use one row of square 182, in 90D two with product −91. Each of the two first-row representatives has two choices for the second. Check primitivity by Hermite normal form. With $K=47BG^{-1}B^T$ project every row $x$ using squared norm

$$47xG^{-1}x^T-aK^{-1}a^T,\qquad a=47xG^{-1}B^T.$$

For 90→86 the threshold of 140.484684 excludes every nonzero projection. For 91→87 below 151.677918 the 28 lifts give 26 distinct nonzero projections. None of $\binom{26}5=65780$ fives has rank four and zero sum. Primitivity allows lifting any dual normal. Reduce the lift using squared covering radii $182/3$ and $182/4$ respectively. For new orbits it suffices to check lifts of square below 201.151351 and 197.177918 respectively. See [sections.py](sections.py) and its [log](sections.txt).

For 92→88 and 92→89 test all zero-sum fives and fours of rank $k$ in the set. For the additional 92→86 and 92→87 searches impose the following inclusive intervals on **every** off-diagonal product.

| Largest squared norm | 86D | 87D |
|---:|---:|---:|
| 182 | [−55, −14] | [−101, −10] |
| 184 | [−55, −18] | [−101, −10] |
| 192 | [−55, −20] | [−101, −10] |
| 200 | [−55, −28] | [−101, −20] |

The [log](replay.txt) gives maximum squared-density ratio one in all four direct searches. The formula can overestimate candidates of larger index. Existing constructions suffice for equality.

## Completeness within the set

[scan.py](scan.py) fixes a maximum-norm vector $x$ of square $m_x$ at its orbit representative. Remaining vectors are distinct with no opposite pair. Order their products with $x$ increasingly, breaking ties by index. The products sum to $-m_x$.

* For four vectors in total, one remaining product is at most $-m_x/3$. Enumerate that vector and another, then recover the last.
* For five, join $(a,d)$ to $(b,c)$. With $s=a+d$ require $2a\le-m_x-s\le2d$, $3b\le-m_x-a$ and $c\le s-a$.
* For six, join a triple and a pair using $a+b+3c\le-m_x\le4d+e$ and $2a+3c\le-m_x$.
* For seven, join $(a,e,f)$ to $(b,c,d)$. With table limits $L,U$ require $4a+e+f\le-m_x\le a+4e+f$ and $L+b+c+3d\le-m_x\le2b+c+d+2U$. Each negated triple sum is between $-3U$ and $m_x+3U$.

An integer linear function accelerates matching. Each run checks injectivity on individual vectors and verifies sum matches in all 92 coordinates. The `rank-full` count removes repeats within a row. A set can recur at different fixed vertices, so this count does not classify isometry orbits.
