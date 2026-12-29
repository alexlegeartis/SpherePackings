# A 72-translate 13D variant with at least 1002 contacts at every center

At the same center density $9/256$ as the
[usual Julin realization](../julin13_rigidity_20261126/README.md), the
minimum number of contacts rises from **874 to 1002**. The maximum drops
from 1130 to 1066. These are counts in the two specified infinite
packings. Maximizing the *minimum* degree in such a packing is a
different objective from the kissing number problem.

Use the same 144-word binary code $C$ as in the
[compact 14D construction](COMPACT14.md). Place
$$
   (C+2\mathbb Z^{12}+j\mathbf1/2)\times\{j\}
   \qquad (j\in\mathbb Z).
$$
The minimum distance in a layer is two. On adjacent levels the horizontal
squared separation is three and the height contributes one. More distant
levels are separated by height alone. The 13D period basis consists of
the horizontal $2e_0,\ldots,2e_{10},\mathbf1$ and the glide
$(\mathbf1/2,1)$. The cell has volume 2048 and contains one representative
per complementary pair of words, giving $72/2048=9/256$. The translation
kernel of $C$ has order two and the levels have spacing one, so the
basis gives the full period group.

Let $k$ count the words at Hamming distance four from a fixed word.
Its number of contacts is
$$
 24+16k+2\cdot144+2=314+16k .
$$
There are 24 axial horizontal self-contacts, 16 closest translates per
word at distance four, one per word at each adjacent height, and two
direct vertical contacts by complement invariance. The distribution
on the 72 representatives is 24 of degree 1002 and 48 of degree 1066.

[compact13.toml](compact13.toml) gives the Gram matrix at squared
minimum four and the 72 coefficient vectors. Run **python3 compact13.py**
to check both the file and the two contact counts. It also checks the
translation stabilizer of the earlier 14D example.

## Restricted optimality of the minimum degree

For a periodic equality packing in the [13D line model](GLIDES.md)
every gap is exactly one and every weight is 144, by averaging over
a normal period. Each neighboring pair consequently has all-half glide
modulo one. Irrespective of the choice of the other codes, a given word
gets 288 contacts at the adjacent heights, and at most two contacts at
distance two in height.

Using the [published list](https://users.aalto.fi/~pat/72.html) of
$(12,144,4)$ codes, the minimum $k$ within one code has the following
distribution over the 1041 entries.

| Minimum $k$ | Codes |
|---:|---:|
| 35 | 887 |
| 41 | 107 |
| 42 | 44 |
| 43 | 3 |

Thus each layer contains a word with degree at most $314+16\cdot43=1002$.
The construction realizes this upper bound on the minimum degree.
This last optimality statement uses completeness of the classification.
The optional catalogue check is documented in [COMPACT14.md](COMPACT14.md).
