# A 200-translate packing in dimension 14

This variant has the same center density $25/(384\sqrt3)$ as
[the triangular Hamming–Witt construction](../../constructions/dim14/README.md).
Its full translation group has **200 center orbits**, and every center
has between **1464 and 1544** contacts. The earlier packing has contact
range [1358 to 1620](../../constructions/dim14/verify_contacts.py), so
these are different packings even up to similarity.

The reference [MIT data](https://dspace.mit.edu/handle/1721.1/153311)
use 2400 translates for entry 'dimension_14.2'. Here the period change reduces that count by a
factor of twelve. A lower bound of 200 for a broad equality class is
proved below.

The previous construction indeed has 2400 center orbits under translations.
The projected period must preserve the weight-144 color. Its three old
offsets at normal indices $n$ modulo three are $0,e_0,e_1$. If $n$ changes
nontrivially modulo three, a horizontal period would have to realize a
three-cycle of distinct binary cosets, impossible since an integer shift
modulo two has order at most two. Thus both normal indices change by
multiples of three. The old 144-word code is preserved only by zero
and the all-ones vector modulo two, both of zero syndrome. Its integer
layers therefore require both normal indices to change by even amounts
as well. The resulting 36-site normal cell and complement symmetry give
$4800/2=2400$.

## Construction at radius one

Use a normal triangular grid with norm $q(m,n)=m^2+mn+n^2$. In the
horizontal 12 coordinates let $e_j$ be unit vectors numbered from zero.
Use the horizontal period $2\mathbb Z^{12}$ and write
$$
 u=e_0+e_3,\qquad v=e_0+e_2,\qquad g(m,n)=mu+nv .
$$
Let $C$ be code 154 (counting from one) in the
[Östergård–Baicheva–Kolev list](https://users.aalto.fi/~pat/72.html)
of $(12,144,4)$ codes. Its complete definition by 72 words and their
complements is included in **compact14.py**. Let $H_s$ be the set
of words whose XOR syndrome on parity-check columns $16+j$ equals $s$.
In particular $u,v$ have syndromes 3 and 2. At $(m,n)$ place the
indicated row translated by **the same linear function** $g(m,n)$.

| $m-n\bmod 3$ | Row before translation |
|---|---|
| 0 | $\tfrac12\mathbf1+C$ |
| 1 | $H_0$ |
| 2 | $H_{31}$ |

Every individual code has distance four or more. At normal squared
distance one, mixed pairs have horizontal squared distance at least
three by half-integrality. Between the two integer colors, the syndromes
differ by one of $31\oplus3,31\oplus2,31\oplus1$, the missing odd
columns 28, 29, 30. Thus at least three bits differ. At normal squared
distance three, the color is unchanged and the horizontal shift modulo
two is one of $u,v,u+v$. Each has weight two modulo two and nonzero
syndrome. Hence neither type of row intersects its shift. All other
nonzero normal distances are at least two.

The all-ones vector preserves every horizontal row. The displayed
glide makes every translation of the color-preserving triangular
sublattice lift to a period. Use the horizontal basis
$2e_0,\ldots,2e_{10},\mathbf1$ and the two additional vectors
$$
 (e_2+e_3,1,1),\qquad (e_0+e_2,2,-1).
$$
They lift $(1,1)$ and $(2,-1)$ modulo even horizontal vectors.
Consequently the cell has volume $2^{11}\cdot3\sqrt3/2$ and contains
$(144+128+128)/2=200$ centers. The kernel of $C$ under XOR consists
of zero and the all-ones word, as is checked directly. The normal
component of any period must preserve the distinct weight-144 color.
This proves primitivity of the cell without using catalogue completeness.

## Data and verification

[compact14.toml](compact14.toml) gives a Gram matrix and coefficients
of the 200 representatives in its row basis. For integral Gram entries
the file scales all physical vectors by $\sqrt2$, so the squared minimum
is **8**, the Gram determinant is **463856467968** and the squared
center density is $2^{14}200^2/463856467968=625/442368$.
The representatives come from the normal sites $(0,0),(1,0),(-1,0)$,
choosing the word of each complementary pair with top bit zero.

Run `python3 compact14.py` with Python 3.11 or later. This parses the
TOML, decodes all 200 representatives back to horizontal words and normal
sites, checks the determinant and counts all distances up to contact in
the unscaled physical coordinates. For the finite enumeration,
$q(i,j)\ge 3\max(i^2,j^2)/4$ reduces the offsets to $[-2,2]^2$.
Each same-grid Hamming difference of weight $d$ contributes $2^d$
nearest translates, and a mixed-grid pair contributes one. The 24 axial
self-contacts in each row are counted separately.

| Contacts | Center orbits |
|---:|---:|
| 1464 | 128 |
| 1480 | 24 |
| 1544 | 48 |

The mean is 1485.12. To regenerate the data use the option `--write`.

## Why fewer than 200 translates cannot attain equality in the layer model

Consider any periodic equality packing in the [14D planar theorem](GLIDES.md).
One may make its saturated completion periodic. Indeed the projection
of the periods is a rank-two lattice because it spans the plane and
sends an occupied site to a one-separated set. Add zero-weight sites in
a fundamental domain periodically until saturation. One may use a larger
period cell for the Delaunay triangulation.

In the area proof a deficient triangle would create a strictly positive
surplus after transfers at its neighbor. An obtuse triangle with exact
equality would also give this strict surplus, by the same calculation
with $R=B$. Either is impossible on summing over a period. For nonobtuse
triangles the sine chord estimate is strict away from $\pi/3$, and
triangles of total weight greater than 400 have strict surplus as well.
Hence every triangle is unit equilateral with weight sum 400. No zero
sites were added.

Across an edge the two opposite weights therefore coincide. The three
color classes of the triangular lattice have constant weights, since
opposite-vertex differences generate the index-three color sublattice.
At least one weight is 144. Otherwise every pair sums to more than 256,
forcing three mutually all-half glides by the heavy-pair bound. This is
impossible. The three weights cannot all be equal since 400 is not a
multiple of three. Any normal translation preserving the weights thus
preserves the coloring, by the cyclic color action of translations.

The horizontal period subgroup is integral since it must preserve a
translated binary layer, and its image modulo two stabilizes a 144-word
code. Here we use the published classification as an external input.
Across the 1041 representatives, 1024 have trivial translation kernel
and 17 have kernel of order two. Kernel order is unchanged by coordinate
permutations and binary translations. This gives horizontal volume at
least $2^{11}$ and at least three normal sites per projected period,
hence at least **200** representatives. This last lower bound concerns
the specified layer model only.

To replay the kernel calculation, pass `--catalog /path/to/144_4.txt`
with the [authors' data](https://users.aalto.fi/~pat/opt/144_4.txt).
SHA-256 of the copy checked here is
`b298e78df174e59a44b735435a12e845e505c718d0aba6c72c0a7d731604a836`.
The construction, its density, contact counts and primitivity all replay
without this optional file.
