# Sections and independently shifted layers in dimensions 39, 41 and 42

Project entry of 2026-12-29. The densities agree with [Dorofeev, Sun and Wang, Theorem 1](https://arxiv.org/html/2607.20359v4). The constructions in their chain are lattices. The last three rows below give **nonlattice** packings with the same number of contacts at **every** center as in their Table 2. The counts are exact within the models defined below. No numerical density or kissing record is claimed.

| Dimension | Centers per primitive cell | Isometry classes | Contacts per center | Center density squared |
|---:|---:|---:|---:|---:|
| 39 | 1 | 118 | 604,352 to 605,104 | $3^{32}/(5\cdot 2^{40})$ |
| 41 | 3 | 35 | 1,324,472 | $3^{34}/2^{42}$ |
| 42 | 3 | 35 | 1,792,386 | $3^{35}/2^{42}$ |
| 42 | 9 | 35 | 1,792,386 | $3^{35}/2^{42}$ |

There are also continuum many inequivalent packings at these 41D and 42D densities if only distance and density are prescribed. Their period groups can have rank 40. The [separate five-block experiment](../../e7_fcc39_20261229/README.md) uses a different starting lattice and gives a lower density in 39D.

## How to build the packings

Use the five [examples](examples/) directly. Each `gram_matrix` is the Gram matrix of a row basis $B$. For instance take the lower triangular factor with $BB^\mathsf{T}=G$. If `translations_times_3` is present, take the union of $(\mathbb Z^n+t/3)B$ over all its rows $t$. Otherwise take $\mathbb Z^n B$. The squared minimum is 6 throughout, so the spheres have radius $\sqrt6/2$. In [42-three.json](examples/42-three.json) the nine displayed centers use a convenient supercell containing three primitive cells.

Python 3.10+, NumPy, SymPy, and a C++17 compiler with OpenMP suffice. No external lattice data are needed. From this directory run

```sh
OMP_NUM_THREADS=8 python3 verify.py
OMP_NUM_THREADS=8 python3 verify.py --motifs --all --export /tmp/packing-classes
```

The second command includes the [multi-translate bound](MOTIFS.md) and writes all 223 explicit witnesses. Omitting `--all` exports the five examples. `--write` regenerates [sections.json](sections.json) and [planes.json](planes.json). The latter stores the label pairs for all 35 planes, orbit sizes and six distinguishing counts. The files [lattice.json](lattice.json), [verify.py](verify.py), [shell.cpp](shell.cpp), [planes.py](planes.py) and [motifs.cpp](motifs.cpp) specify and check the construction.

## The common lattice and its distances

Let $L$ be the 40D lattice with Gram $G$ from `lattice.json`. Its first 39 rows and columns are the Gram from the [P48p-adc3124f archive](../../p48p_k9_actual_39_20261126/). For provenance, take the order-ten generator in `gens.json`, multiply by three and reduce each coordinate to a signed remainder modulo 30 (truncate toward zero). Add 30 times the third signed row of `witness.gz` to obtain $W$. Adjoining $(W/30,\sqrt{3/10})$ to that 39D lattice gives $G$, with $W/30$ in the old basis. All conclusions below are verified from the 40D Gram alone.

Write dual vectors as integer rows $v$ of pairings, hence with coefficients $vG^{-1}$. Both $G$ and $J=3G^{-1}$ are integral and even, and $\det G=6561$. Direct enumeration gives 1,092,000 signed shortest vectors of $L$ at squared norm 6 and 30,240 of $L^*$ at squared norm $10/3$.

Let $C$ be `colour_map`. A color $p\in\mathbb F_3^8$ gives the translate of $L$ by $pC/3$ in basis coordinates. Since $CG=0\bmod 3$ and the first eight columns of $C$ are invertible modulo three, these are exactly $L^*/L$. Set $D(p)$ equal to three times the squared distance to $L$.

| $D$ | 0 | 10 | 12 | 14 | 16 |
|---|---:|---:|---:|---:|---:|
| Number of colors | 1 | 1,920 | 2,240 | 2,160 | 240 |

The scaled norm in any color is fixed modulo six. The complete dual shell through 10 and explicit sums of two vectors from it attain the first possible levels in the table. The verifier checks $D(p)\equiv-p\cdot p\bmod 3$. The colors with $D=16$ are exactly the reductions of doubled $E_8$ roots, denoted by $R$. These are the words $\pm 2e_i\pm 2e_j$ and the sign vectors with an even number of minus signs, reduced modulo three. No sum of two elements of $R$ has $D=10$.

For $D=16$ the number of nearest vectors is 116,235. For $D=12$ it is 495. We check the counts by direct enumeration on five and 35 orbits of opposite pairs, respectively. If $AJA^\mathsf T=J$, the induced action in label coordinates is determined by $C'\equiv(CG/3)AJ\bmod 3$. The three stored isometries suffice for the orbit computations. These counts also follow from the project's earlier [theta series computation](../../exceptional40_actual_dual_distances_20261127/README.md).

## Local rules for 41D and 42D

Place one full translate at each site of a fixed line or triangular lattice perpendicular to $L$. The squared site distance for displacement $v$ is $2Q(v)/3$, with $Q(i)=i^2$ or $Q(i,j)=i^2+ij+j^2$. A displacement between layers has minimum squared length $(2Q+D)/3$. This fixes the center density, since the horizontal covolume is 81 and the site covolume is $\sqrt{2/3}$ or $1/\sqrt3$. All layers have the same point density even with aperiodic choices. In large boxes the boundary error is uniform over the finite set of horizontal translates.

* In 41D take any walk of colors whose steps belong to $R$ and which never immediately reverses. These are precisely the legal walks at squared minimum 6.
* In 42D every edge of $Q=1$ must change color by an element of $R$. Colors must differ for $Q=3,4,7$. These conditions suffice. At $Q=3$ a two-step difference is nonzero and cannot have $D=10$. At $Q=4,7$ every nonzero color suffices.

Contacts with other layers can occur only at $Q=1,3,9$, since $Q=4$ is also a two-step displacement. Each $Q=1$ layer contributes 116,235 contacts, a $Q=3$ layer contributes at most 495, and a $Q=9$ layer at most one. The maxima in these models are thus

$$
1\,092\,000+2(116\,235)+2=1\,324\,472,
\qquad
1\,092\,000+6(116\,235)+6(495)+6=1\,792\,386.
$$

Attainment at every center requires all $Q=9$ pairs to have the same color. This gives period three in each site coordinate. All $Q=3$ pairs must have $D=12$. The following classification imposes precisely these contact conditions as well as minimum 6. The earlier [line](../../exceptional40_actual_dual_distances_20261127/AXIAL41.md) and [plane](../../exceptional40_actual_dual_distances_20261127/PLANAR42.md) bounds address the separate density question with more general sites.

## Explicit nonlattice solutions and completeness

Use a ternary plane $P$ spanned by $b$ (`root`) and $a$ (`isotropic`) from `planes.json`. Its nonzero colors consist of $\pm a$ of depth 12 in our scaled units and the six elements of $\pm b+\langle a\rangle$ of depth 16. For example $b=e_0-e_1$ and $a=e_0+e_1+e_2$ work. Everything below is modulo three.

**41D.** Repeat the triple $0,b,2b+a$. More generally a three-step walk has increments $r,s,-r-s\in R$. Equal increments give a lattice. Otherwise all three increments are different and span one of the planes enumerated in `planes.py`. In each plane they are the three elements of one of the two depth-16 cosets. A cyclic shift, reversal, horizontal sign and horizontal translation give all orderings and both signs.

**42D.** Put $r=i-j$ and $k=i$. Use the color
$$
p(i,j)=r b + (s_r k + t_r)a,\qquad s_r\in\{1,-1\},\quad t_r\in\mathbb F_3 .
$$
Across different $r$ the difference has $D=16$. Within the same $r$ the three sites of the residue cell have differences of $D=12$. The two exported representatives use $s=(1,1,1),t=(0,0,1)$ and $s=(1,1,-1),t=(0,0,0)$ respectively.

To see completeness, the three groups of sites at each $r$ have all within-group pairs at $Q=3$ and all cross-group pairs at $Q=1$, using suitable lifts. Translate one color of the first group to zero. Call the other groups $B,C'$. These consist of roots in the above doubled coordinates reduced modulo three. In ordinary unit conventions the unreduced roots have squared norm 2. Two distinct roots in the same group have dot product $-1$ by the quadratic residue rule. Each group therefore sums to zero over the reals. A root of $B$ has dot product 1 or $-2$ with each member of $C'$. The sum of the three products is zero, forcing exactly one opposite root. Thus $C'=-B$. Repeating the argument with a color $b\in B$ at zero identifies the first group as $2b-C'=B-b$. The three roots of $B$ sum to zero modulo three and form an affine line, so the displayed form follows. All permutations of three elements are affine over $\mathbb F_3$.

The $6^3=216$ permutations split into three types. A site shift is the vertical component of a period exactly when its color change is constant on all sites. There are 18 affine assignments with one center per primitive cell, 36 with three and 162 with nine. Within each type all assignments for the same plane are isometric. The verifier enumerates the orbits under
$$
(r,k)\mapsto(\epsilon r+u, f k+m r+v),\qquad
\epsilon,f=\pm1 ,
$$
followed by horizontal sign $\epsilon$ and a constant color translation. The twelve linear maps are the reductions of the triangular lattice symmetries. Indeed the twelve symmetries act faithfully modulo three since the six unit directions are distinct there, and preserving $Q\bmod 3=r^2$ leaves exactly these twelve maps.

## Why the planes really differ

The horizontal space can be recovered without labels. Let $\Lambda$ be the **full** period lattice of one of these periodic packings. A vector of $\Lambda^*$ with nonzero horizontal projection has squared norm at least $10/3$ because $L\subset\Lambda$. All vertical site dual vectors belong to $\Lambda^*$ since periods project to site shifts. The vertical dual is spanned by vectors of squared norm $3/2$ or 2. Thus the span of the vectors of $\Lambda^*$ strictly below $10/3$ is precisely the vertical space. Intersecting its orthogonal complement with $\Lambda$ recovers $L$. The span of all differences of layer colors recovers $P$.

Enumerating the planes generated by the nonconstant root triples above gives 1,120. The stored isometries put them into 35 orbits. For a lower count, take each of the first six 39D section classes below. Count the normal lines $u$ in that class for which $pCu^\mathsf T$ vanishes modulo three for every $p\in P$. This says that the corresponding dual vectors pair integrally with all layer differences. The six counts distinguish the 35 orbits. The plane and the number of centers per primitive cell together now give exactly **35** nonlattice classes in 41D and **70** in 42D for this full-contact problem.

## A visible difference in the contact shell

For a center at site $x$, reflection in that center takes the entire layer at $x+v$ onto the layer at $x-v$ if and only if $p(x+v)+p(x-v)=2p(x)$ in the color group. Otherwise the reflected translate and the target are disjoint. Thus every contact from that direction either has a partner or lacks one. Horizontal contacts always have partners. In a lattice all contacts have partners.

For the three-center examples in 41D and 42D the reflection test fails for every $Q=1$ neighbor and succeeds for every other contributing layer. Exactly **232,470** and **697,410** contacts, respectively, lack their opposite at each center. For the nine-center example in 42D one center has no unpaired contacts, six have 464,940 each and two have 697,410 each. Run `python3 antipodes.py` on the examples or pass the directory of all exported files as its argument. It uses the above multiplicities and tests the shifts in the JSON files directly.

## Density without the contact constraint

In dimension 41 give each site $i$ either $e_{2r}$ or $e_{2r+1}$ independently, with $r=i\bmod 3$ and zero-based subscripts. In dimension 42 take $r=i-j$ and $k=i$ reduced modulo three. For $r=0,1$ use either sign of $e_{3r+k}$. For $r=2,k=0$ use either sign of $e_6$. For $r=2,k=1,2$ use $e_7,-e_7$ respectively. This gives seven independent binary choices per nine sites, repeated with fresh choices throughout the plane. The local test checks all pairs of options in range.

A fixed additive color change under a period must be zero. Otherwise iterating the period would give a nonconstant three-term progression among signed coordinate vectors, impossible over $\mathbb F_3$. Switching just one default choice thus leaves only the horizontal periods. There are continuum many choices and at most countably many members of any isometry class among them. Indeed one can specify an isometry out of a fixed packing by the images of an affine frame, and the union of all candidate centers is countable.

## The 39D sections

For each of the 15,120 unoriented shortest dual lines $u$, take the section $x u^\mathsf T=0$ in integer coordinates of $L$. These primitive sections have Gram determinant $6561\cdot10/3=21870$. Counting the shortest vectors in the hyperplane verifies minimum 6 for every representative. The stored dual isometries give 26 orbits of size 72 and 92 of size 144. The section orthogonal to the last dual basis vector is the starting 39D example with 604,644 contacts. There are 81 distinct contact counts overall.

For an intrinsic distinction, the dual of the section is the projection of $L^*$, since integer functionals on a primitive section extend to $L$. Two lifts differ by an integer multiple of $u$. Choose a lift $v$ with $d=vJu^\mathsf T$ in $[-5,5]$. Then
$$
30\|\pi v\|^2=10 vJv^\mathsf T-d^2.
$$
Every nonzero projected vector through numerator 84 must lift to the shell of scaled norm 10, since scaled norm 12 gives at least 95. At numerator 75 take the unique lift with $d=5$ for each signed projected vector. At numerator 84 the lift with $|d|=4$ is unique. Use the two shell counts, the primal kissing number and the histogram of six times the inner products between all ordered signed pairs on the first projected shell. The latter entries are $2vJw^\mathsf T-5$. These invariants distinguish all 118 orbits independently of their embedding. See [MOTIFS.md](MOTIFS.md) for the sharp comparison against adding complete dual translates to **each** section.

## Exact enumeration details

The driver checks the determinants of all basis changes, positivity and rational $LDL^\mathsf T$ identities. For a reduced form $B$ and squared cap $M$, Cauchy gives $|x_i|\le\lfloor\sqrt{M(B^{-1})_{ii}}\rfloor$. With scale $s=16384$ each lower triangular coefficient is truncated toward zero after scaling. For term $i$, the absolute rounding error in the scaled linear expression is at most the sum of the later coordinate bounds. Subtract this error from the absolute approximate value, clip at zero, square, and multiply by $\lfloor sD_{ii}\rfloor$. The result underestimates the exact term times $s^3$. Enumeration runs outward on both monotone rays, then uses the original integer form at every surviving leaf. For a translated coset, enumerate three times its coordinates with fixed residues modulo three, retaining both signs when applicable. The driver checks integer ranges and all returned lengths.
