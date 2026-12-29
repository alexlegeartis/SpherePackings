# Equal-density variants and limits of layered sphere packings in 11–16D

The search produced three variants matching the center densities in
[Henry Cohn's MIT archive](https://dspace.mit.edu/handle/1721.1/153311).
**No larger unrestricted center density was found.** No entry of the
density tables changes. All contact counts refer to neighbors at the
minimum distance in the infinite packing.

## Constructions

| Dimension | Center density | Center orbits under translations | Contact range in MIT data | Contact range here | Construction |
|---:|---|---:|---:|---:|---|
| 11 | $577/16384$ | 577 in the displayed cell | 20–558 | **41–566** | [Locked chain](LOCKED11.md) |
| 13 | $9/256$ | 72 | 874–1130 | **1002–1066** | [Complementary layers](COMPACT13.md) · [TOML](compact13.toml) |
| 14 | $25/(384\sqrt3)$ | **200** | 1358–1620 | **1464–1544** | [Common glide](COMPACT14.md) · [TOML](compact14.toml) |

In 11D each of the eight formerly loose sites in the cell has acquired
contacts above and below. Any finite set of centers is jammed when all
others are fixed. The coordinates are algebraic, specified by a
three-step recursion and isolating intervals in [locked11.py](locked11.py).

In 13D the minimum contact count 1002 is optimal among periodic equality
cases in the line model below. In 14D the common glide reduces the
primitive cell from 2400 to 200 centers. This is the least possible
number for periodic equality cases of the planar layer theorem below.
Both optimality statements use the published binary-code classification.
The three constructions are checked directly without its completeness.

## What a density improvement would have to change

* [11D Witt slabs](SLABS.md). Fix 35 words on each even level and
  36 on each odd level as specified there. Extra centers may move
  individually in real space with no periodicity requirement. A run
  of eight is optimal. A seven-row run has room for at most 7.8 extra
  centers per horizontal cell on average, below the 7.875 needed to
  match the eight-row rate. To improve within this approach one must
  change some part of the prescribed rows or their geometry.
* [12 horizontal coordinates, real shifts](GLIDES.md). Sharp results
  for a line in 13D and a plane in 14D with separated normal points,
  and for the unit-edge FCC and $D_4$ grids in 15D and 16D. For the
  line and plane a gain with one translated binary code per level
  would require a pair of normal points less than one unit apart with
  combined weight at most 188 and smaller weight at most 93.
* [Four shifts in a single layer](MASKS.md). A 13D proposal with
  three four-coordinate blocks and a pointwise choice of four masks
  allows at most 288 centers per cubic cell of side two.
* [11 horizontal coordinates, half-grid shifts](TRIANGLES.md).
  Arbitrary subsets of coordinates may be shifted on each layer.
  The unit triangular lift in 13D and the FCC lift in 14D both fall
  strictly short. The bounds are 172 per triangle and 216 per tetrahedron.

All these upper bounds are conditional on the stated models. They do
not settle optimal sphere packing in any of these dimensions.

## Reproduction

Run with Python 3.11 or later, standard library only.

~~~sh
python3 -B verify.py
~~~

This includes [an independent Gram enumeration](gram_check.py) of the
two exported TOML files. It completes squares using rationals, clears
denominators and enumerates all short vectors, including lattice
self-translates. It does not import either construction. Squared minima
in the files are four in 13D and eight in 14D.

For the optional classification and historical comparisons, use
[144_4.txt from the authors](https://users.aalto.fi/~pat/72.html)
and the [MIT recordpackings.toml](https://dspace.mit.edu/handle/1721.1/153311).

~~~sh
python3 -B verify.py --catalog /path/to/144_4.txt --reference /path/to/recordpackings.toml
~~~

The MIT copy used for the contact comparisons has SHA-256
`619d45d4458e4cb67a137f5e4d6505a51e8d38f93578f7a67473f69cda039e35`.
The three entries are 11.2, 13.1 and 14.2. The elementary binary-code
capacities used in the proofs are taken from
[Brouwer's table](https://aeb.win.tue.nl/codes/binary-1.html).
