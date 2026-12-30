# Half-integral shifts and vacancies in dimension 39

[Study overview](README.md) · [Original derivation](https://github.com/alexlegeartis/SpherePackings/blob/9eb9ca66d7c6a0ad017e519c9a32eb2ab6613f1c/research/packing_alternatives_20261230/ROOTS.md) · [Research catalog](../CATALOG.md)

## A local restriction on shifts

Keep the [kernel H](../mixed_neighbors39_20261229/README.md), vertical A₁₁ geometry and scales fixed. Allow shifts in $P=(\tfrac12 E_7)^4/H$, of size $2^{28+13}$.

If at least nine of the twelve sites $a+e_i$ are occupied, their doubled labels in $P$ coincide. After one translation the only fractional parts are zero and $(r/2,r/2,r/2,r/2)$, with simple-root mask 82 for $r$.

The vertical squared distance is 2. Join labels at horizontal squared distance at least 6. The [enumeration](roots.cpp) represents each shift by four seven-bit masks and an integral syndrome. In the field component use the basis $1,2$ over $\mathbb F_8$. Eight integral isometries induce a group of order 504 on masks. Normalize a pair with different doubles by translating one label to zero and reducing the other mask under these actions. Check all surviving syndromes.

For masks $b,c$, syndromes $p,q$ and conversion $\phi$ to simple-root coordinates the difference syndrome is

$$p\oplus q\oplus S(c)\oplus S\left(\phi^{-1}(\phi(b)\mathbin{\&}\phi(c))\right).$$

This accounts for carries using $u-v=(u\oplus v)+2(u\mathbin{\&}v)-2v$. The [log](roots.txt) reports 540,816 normalized masks, 47 surviving representatives, 277,932 labels at depth at least 6 and 4,560 pair tests. No tested pair with distinct doubles extends beyond eight. Only two qualifying masks have zero double, yielding the two fractional parts above.

Root moves connect a full level. Each move belongs to a complete twelve-site simplex, so the restriction propagates over that level. In particular an additive assignment on all of $A_{11}$ kills $2A_{11}$. Extending the period to $4A_{11}$ cannot exploit order-four labels in this case. Different levels may require different translations. With vacancies the result is local.

## Grouping sites

For the original 16 masks, [122 pairs of linear maps](maps.txt) specify checksums and syndrome contributions from parity words. The [Python check](cells.py) verifies group sizes and internal distances. The [clique check](cells.cpp) uses triples of level, checksum and mask. Two groups are adjacent if some syndrome difference meets all pairwise distance requirements. Allowing independent choices on different edges relaxes the constraints. Translation fixes one vertex at zero.

For 4, 8 and 16 groups per level, the [clique bounds](cells.txt) are respectively 2, 2 and 8. All 122 cases give at most 1,024 sites. This leaves other maps and arbitrary colorings open.
