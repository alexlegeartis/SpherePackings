# Transverse changes to the 11D Witt packing

**Result.** With the 66 specified Witt residues retained, horizontal symmetry breaking cannot beat center density $577/16384$. A triangular or rectangular supercell, an irregular set of replacements, and individual motions of infinitely many sites are all covered whenever those fixed centers remain. The bound is attained even by a packing with no nonzero translational period.

The normalization is minimum distance two. The comparison is [Cohn's construction dated November 27, 2026](https://dspace.mit.edu/handle/1721.1/153311), entry `dimension_11.2`. No higher unrestricted density is claimed.

## What is fixed

At each even height keep 30 Witt hexads, at each odd height 36 Witt pentads. Both use full cosets of $2\mathbb Z^{10}$. One can choose the global bit complement independently at every integer height. All other centers can have arbitrary real positions and heights. There is no requirement that these additions be periodic in any direction.

[Proof](proof.md) gives the precise frame and hypotheses. It explains the two-coordinate inequality, the sharing of a midpoint between columns and the finite count for runs of one through seven even levels. The proof uses exact finite checks. The more general question with changes to the 66 prescribed residues is open here.

## Equality constructions

[Construction and generator instructions](construction.md) · [2308-site TOML](double.toml) · [Generator](construction.py)

* Alternating the matching on one group of four coordinates gives a primitive cell with periods $4,2,\ldots,2,32$, 2308 sites and contact counts from 20 to 557.
* Two independent choices of pairings on different transverse slices allow all ten horizontal periods to be doubled, or all translations except zero to be eliminated. There is a deterministic rule for the latter.
* The 16 off-plane positions per 1154 nominal sites can each move independently through any height offset of magnitude at most $1/40000$. This also realizes every index-two horizontal sublattice by a parity rule.

## Reproduce

Run from this directory with Python 3.11 or later. No third-party packages, network access or other repository files are required.

~~~sh
python3 -B verify.py
~~~

| File | Checked assertion |
|---|---|
| [frame.py](frame.py), [poles.py](poles.py), [vertices.py](vertices.py) | Both relative Witt signs, localization, 401 vertices for the outer inequality, 32 for the free norm bound |
| [axial.py](axial.py) | Real displacement bounds via outward rounding and rational intervals |
| [columns.py](columns.py) | All local charge inequalities for short runs |
| [construction.py](construction.py) | Nine uniform pairing tests and exact vertical slack |
| [double.py](double.py) | Direct rectangular-torus verification of distances, contacts, density and primitivity of the TOML cell |

Running `python3 -B double.py --write` regenerates the coordinates. Ordinary verification leaves the files unchanged.
