# MW92 normals and the loss on projection

[Study overview](README.md) · [Original derivation](https://github.com/alexlegeartis/SpherePackings/blob/9eb9ca66d7c6a0ad017e519c9a32eb2ab6613f1c/research/packing_alternatives_20261230/MW.md) · [Research catalog](../CATALOG.md)

## Orbit set

Use the [MW92 parent](../mw92_sections_20261115/PROOF.md) with Gram matrix $G$, squared minimum 16 and determinant $47^{14}$. The search enlarged eight orbits to 300 by sums of three initial normals and then pairs from the expanding set. The cutoff on squared norm was 222. This is a finite list, with no completeness claim for all short normals.

All normal products use $47G^{-1}$. The [verifier](mw.py) checks the [initial eight](../packing_search_20261230/normals.json) among the [300 representatives](orbits.json). It constructs 155,664 words **up to sign**, including the identity. Right multiplication by each generator permutes the words with signs. These identities are checked on 92 independent integer rows with exact determinant verification, so they hold on every row.

Integer keys accelerate lookups. Coincidences within each orbit are checked coordinate by coordinate up to sign. Each orbit meets only its own representative key. For single-precision passes the absolute integer partial sums stay below $2^{24}$. The [log](mw.txt) counts 67,377,132 signed normals. The 292 additional orbits have squared norms from 204 to 222.

## 89D and 88D

Use the [simplex projection test](../packing_search_20261230/PROJECTIONS.md) with gain threshold one. For codimension $k$, scaled normal Gram matrix $H$ and squared normal diameter $\beta$, the squared center density guaranteed by the minimum $16-\beta$ is

$$\frac{(k+1)^2}{47^{14-k}\det H}\left(\frac{16-\beta}{4}\right)^{92-k}.$$

* In 89D each normal would need squared norm below 203.154237. This excludes every added orbit.
* In 88D the positive determinant must be at most 36,603. In a five-tuple using a new normal, fix a longest normal up to symmetry. Filter potential partners by the necessary pair condition with that representative. The [four-row search](../packing_search_20261230/join.cpp) matches their sum to its negative and verifies all 92 coordinates. Testing pairs only with the representative can admit extra cases.

The rank test leaves 176 cases, possibly repeated under different anchors. Their best ratio is approximately 0.9729756505. Combined with the preceding eight-orbit calculation, this excludes an improvement by the stated diameter guarantee in 88–89D.

## 87D and 86D

The [band search](bands.py) takes one normal from twenty new orbits of squared norm 204, 206 or 208. The rest come from six old orbits of squared norm 182, 184 or 192. Inner products lie in $[-101,-15]$ for six-tuples in 87D and $[-55,-22]$ for seven-tuples in 86D. The [results](bands.txt) give 24 full-rank six-tuples with best ratio 0.9844952855 and no full-rank seven-tuples. Other bands and orbit compositions remain open.

## Actual distances

For each retained full-rank set in 87–88D the check uses 12,972 parent vectors of squared norm 16. For every edge it finds vectors with $\widehat Bx^T=e_i-e_j$, in either orientation. Taking the last vertex as origin also gives preimages of the integral basis. The contacts witness the projection loss on those edges. This check covers the filtered tuples only. It makes no claim for discarded tuples, shifted layers or other numbers of layers.
