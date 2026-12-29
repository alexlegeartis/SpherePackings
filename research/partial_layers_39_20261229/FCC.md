# Five horizontal blocks

Use the [block convention](README.md) with slopes $(0,1,14,15,22)$. Write $s$ for the syndrome and $h$ for the 22-bit word consisting of $x_2,x_3,x_4,e_1,e_2,e_3,e_4$ in that order from the low bits. The two missing field entries and one bit follow from $s$, so $(s,h)$ is a bijection. Each label represents a full coset modulo $(2E_7)^5$. The reference layer $H$ has $s=0$ and all $2^{22}$ words. Its covolume is $2^{31/2}$.

The vertical sites have coordinates $(a,b,c,d)\in\mathbb Z^4$ and squared length
$$
\frac{2a^2+3(b^2+c^2+d^2+(b+c+d)^2)}4.
$$
This is a line times a face-centered cubic lattice. Its Gram determinant is $27/32$. The reference lift at each site translates $H$ by the corresponding linear combination of four shifts. Each shift is $m/2+p(s)$, where $m$ lists literal binary coordinate masks and $p(x,y,e)$ uses the zero-one coordinates of the parity labels $(x+y,e),(y,0),0,0,0$.

| Masks $m$ | Syndrome $s$ |
|---|---:|
| 82, 82, 82, 82, 82 | 3036 |
| 86, 10, 52, 104, 41 | 434 |
| 19, 19, 19, 19, 19 | 7116 |
| 39, 123, 69, 25, 88 | 1606 |

## Scope

All tests use squared minimum 8. In each of the following families the largest center density is $\sqrt{8192/27}$. A piece at one site consists of one syndrome and the full solution set of at most three affine binary equations on $h$.

1. Choose any pieces at each site with a **common three-dimensional row space at that site**. Equations of lower rank may be refined to that space. The space, selected pieces and a common real horizontal translation can differ from site to site. This test only uses the intralayer distances.
2. Use the reference shifts and repeat the same union of pieces at every site. Every piece can use its own row space. Intersections are allowed.
3. Keep the shifts and repeating motif. Fix $e_1,\ldots,e_4$ in each of 16 slices. Within each slice choose one of the refinements described below and select any of its cells. Slices may use different refinements. This is a selected family of finer partitions.

Every site has at most $2^{22}$ distinct labels by the tests below. The lattice count for each coset of $(2E_7)^5$ has uniform boundary error under translations, so the bound also holds for nonperiodic choices. The reference lift attains it since the radius is $\sqrt2$ and the covolume is $2^{31/2}\sqrt{27/32}$. Nonempty sites already contain a doubled root. Smaller radii or other vertical metrics are outside these tests.

## Forbidden words

For each syndrome $s$ make a set $F_s$ of words that give squared distance less than 8 for some tested vertical displacement. Include zero at the origin. [fcc.py](fcc.py) uses the exact local distance table, adds the doubled shift on each block and retains only vertical displacements that can violate the bound. The box $[-3,3]^4$ suffices by the displayed norm. The single-layer test uses only zero displacement. [fcc.cpp](fcc.cpp) sums the block costs in units of $1/4$. There are 2,620,176 and 16,533,905 forbidden words with syndrome attached, respectively. In either enumeration the only entry for $s=0$ before deduplication is the origin. This checks the reference lift including all nonzero vertical displacements. The minimum within one point label follows from the minimum of $2E_7$.

## Reductions for the first two families

More than $2^{22}$ labels imply two different syndromes at the same $h$ by projection. Write $s$ for their syndrome difference. For two pieces with row spaces $U_1,U_2$ through such points the possible differences of words form the kernel of $U_1\cap U_2$, by the sum-of-kernels identity. If the word difference is changed to $h_0$ under a symmetry, this becomes $h_0+\ker(U_1\cap U_2)$. Extend the intersection to a three-dimensional space $U$ when necessary. Then $F_s+h_0$ misses $\ker U$.

For the first family there are two additional reductions.

* The even radical changes form a four-dimensional subspace of the zero-syndrome words. If the common kernel contains a change flipping $e_i,e_j$, project onto the other three complete labels and $e_j$, totaling 22 bits. Any collision differs in at most two blocks. If both field entries change, separation at least 8 requires two costs of 4 and flipping both gives two costs of 2. If just one field entry changes, an allowed collision requires a cost-6 radical in the other block, removed by the flip. With neither field entry changed, the fixed bit already forces cost at most 6. Thus a collision is impossible. Otherwise the radical part of the kernel is a line of weight four, since the sum of two different weight-four vectors has weight two. Its possible masks on $e_1,\ldots,e_4$ are $7,11,13,14,15$. Every nonzero row of $U$ acts nontrivially on those four bits.
* In the original projection to $h$, a collision changes only the first two field digits and possibly $e_0$. With two nonzero digits both costs are 4. With only one, block 0 must be radical and block 1 must have nonzero field digit. Define $q(x)$ by half the unscaled squared depth of $(x,0)$ modulo two. For $x\ne0$ the depth of $(x,e)$ is 2 if $q(x)+e=1$ and 4 otherwise. The program checks the simultaneous binary linear isometries $(x,e)\mapsto(Tx,e+q(x)+q(Tx))$ for all determinant-one maps over $\mathbb F_8$ in basis $1,X$. They preserve the syndrome kernel, since $T$ commutes with the slopes and the correction is linear in $x$. They fix the radical changes. The images of the 14 pairs with second field digit 1 and first digit in $\mathbb F_8^\times$ or $X\mathbb F_8^\times$ cover all ordered pairs of nonzero field digits. The radical case has two further representatives with second label $(1,e)$ for $e=0,1$. In each representative $h_0=e_1\,2^{18}$. The row space transforms with the kernel. This gives 16 tests.

The second family uses the original projection without symmetry reduction, with $h_0=0$.

## Exhausting the row spaces

Put $F=F_s+h_0$, $n=|F|$ and $p(u)=\sum_{x\in F}(-1)^{u\cdot x}$. A disjoint kernel forces the seven nonconstant Walsh sums on $U$ to sum to $-n$. Choose a smallest one $p(u)=-i$. Then $7i\ge n$. Among the three remaining pairs $v,u+v$ choose a pair with least sum and order it so $p(v)=-j\le p(u+v)$. Thus $6j\ge n-i$, $j\le i$, and $-j\le p(u+v)\le j-(n-i)/3$. For every candidate pair solve $w\cdot x=1$ on all forbidden words annihilated by both $u$ and $v$. Binary elimination gives all solutions. The program keeps one representative modulo $\langle u,v\rangle$ and canonicalizes each span by the first, second and fourth smallest nonzero rows. The Walsh coefficients fit in signed 16 bits by the checked sizes of all sets.

For every surviving $U$, project each $F_l$ onto the three output bits. The set $A$ of missing projected differences includes all seven nonzero values at syndrome zero. A third cell compatible with both members of the pair would have label in $A\cap(A+z)$ for $z=(s,Uh_0)$. Every intersection is empty.

| Test | Spaces after deduplication | Pairs with a space |
|---|---:|---:|
| One layer, normalized pairs | 888,101 | 888,237 |
| Repeated motif, all displacements | 48,487 | 52,203 |

In the second test, if the original intersection were proper in $U$, then at syndrome $s$ at least two projected differences would be missing, including zero. The other one would supply a common neighbor at syndrome zero. Thus both pieces have exactly the space $U$ and fill their cells. Even one point in a third cell would require a common neighbor. This addresses unions with different row spaces.

## Refinement to at most 128 parts

[refine.hpp](refine.hpp) takes all 48,487 spaces from the repeated motif, appends the four radical coordinates and restricts the old rows to the 18 field bits. This yields 33,280 distinct restricted spaces, of which 33,259 have rank three. At fixed radical coordinates let $P$ denote the remaining row map of rank $r$. A cell is now specified by $s$ and $P h_{\rm field}$.

For each space the checker finds a binary linear map $L(s)=g\,\ell(s)$, possibly zero, for which $L(s)$ is represented among the projections of $F_s$ with zero radical bits for every nonzero $s$. For fixed $g$ a missing zero projection forces $\ell(s)=1$ and a missing $g$ forces $\ell(s)=0$. These constraints are solved and checked. Two occupied cells with the same value of $P h_{\rm field}+L(s)$ would have a forbidden difference or be the same cell. There are at most $2^r$ cells per slice, each of size $2^{18-r}$. Adding all 16 independent bounds proves the result. The test covers only this list of refinements.
