# Four levels do not suffice in dimension 39

[Study overview](README.md) · [Original derivation](https://github.com/alexlegeartis/SpherePackings/blob/9eb9ca66d7c6a0ad017e519c9a32eb2ab6613f1c/research/packing_alternatives_20261230/LEVELS.md) · [Research catalog](../CATALOG.md)

Fix the [A₁₁ model](../mixed_neighbors39_20261229/A11.md), scales and horizontal kernel $H$ with slopes $(1,14,15,22)$. All $2^{17}$ labels are available. With arbitrary omissions and independent labels, any four levels contain at most **5,746** occupied sites. All twelve together contain at most **6,977**.

## Distance and target

Level $k$ has 2,048 words $b$ of the same parity as $k$, with $(k+12,\bar b)\sim(k,b)$. Reduce differences to $0\le k\le6$, taking $w=|b|\le6$ at $k=6$. Write $d$ for twice the minimum squared horizontal distance. The radical translation invariance of the horizontal table permits XOR. The test is

$$6d+12(w+2\max(k-w,0))-k^2\ge96.$$

The center density $2^{39/2}M/(2^{26}\sqrt{12})$ first exceeds $3^{16}/(2^{20}\sqrt5)$ at $M=5757$. A gain above 1% takes 5,814 sites.

## Opposite neighborhoods

Project the coordinate vectors to the zero-sum plane. At a vertical center count occupied indices on the positive and negative sides of these directions, with sizes $x\ge y$, overlap $a$ and $n=x+y$. Let $P_j$ count unordered pairs on the same side with mask difference of weight $j$. Let $D_3$ count opposite pairs on a common index with mask difference of weight three. We retain

$$(n,P_0,P_3,P_4,xy-a,D_3,a-D_3).$$

On a side $d\ge12$ allows weights 0, 3 and 4. Opposite distinct indices require $d=13$ and weight 3, while equal indices need only $d\ge9$. The function `opposite_profiles` in [levels.py](levels.py) uses the [clique checks](../mixed_neighbors39_20261229/neighbors.py).

* For $y=0$ at most two masks occur. Different triples relative to one mask give weight two, and a triple and a quadruple give weight one. Each mask occurs at most eight times. At separation three each group has at most six indices and together at most eight. Otherwise a five-clique would need more than two common columns.
* For $y>0$ remove the index of one opposite site. The remaining sites have one mask and form a clique of size at most six on the 72-vertex graph. Thus $x\le7$, with $a=y$ if $x=7$. For $y=1$ the matched index may have a different mask, at weight 3 or 4 from the common mask and weight other than 3 from the opposite site. At $x=y=2$ allow all formal pair distributions.
* For $x\ge3,y\ge2$ two indices of the smaller side have a common opposite neighbor. This forces a single mask on that side and then on the other. The connected graph across distinct indices puts all syndromes on one coset of $L_\alpha$.
* For $y\ge3$ the line test excludes $x=7$, forces $a=y$ at $x=6$ and $a\ge y-2$ at $x=5$. The qualifier matters. Of 8,064 sixes through zero, 2,016 have two columns with no exceptions. At $x=6,y\le2$ disjoint indices are allowed.

All 154 resulting vectors have $n\le12$. For two levels at gap two, sum over the intermediate level and divide by twelve to get at most 2,048 sites. At gap one a forbidden perfect matching gives the same bound.

For all levels, each site occurs 24 times. After normalization the coefficients on ordered pairs divide those of $P_j,xy-a,(D_3,a-D_3)$ by 12, 24 and 4 respectively, for types $(0,2),(2,2),(2,0)$. For a single pair of levels at gap two double the cross terms. For a single level use

$$11n\ge2(P_0+2P_3+P_4),\qquad 14n\ge4(P_0+P_3)+P_4.$$

## Integer verification

[Weights](weights.json) come from numerical LP. Run `python -B levels.py` for the integer checks, including cosine enclosures. Rebuild the 113 horizontal character classes by the [Walsh transform](../mixed_neighbors39_20261229/unrestricted.py). Average the sign products on subsets of $i$ bits to obtain

$$K_i(w)=\binom{12}{i}^{-1}\sum_j(-1)^j\binom wj\binom{12-w}{i-j}.$$

Cyclic families use a further factor $\cos(\pi r k/12)$ with $r\equiv i\bmod 2$. For levels 0,3 or 0,3,7 use independent level signs with the first fixed positive. Complement the word when reducing gap seven for the distance test only. Each character product sums over ordered pairs to an average of squared moduli.

Add a nonnegative integer combination of these functions and the certified local functions to $C=9\,999\,990\,000$. Nonpositivity on allowed off-diagonal pairs and diagonal $B$ give $CM^2\le BM$ before vacancy corrections.

| Field | Levels up to translation and reflection | Profiles | Upper bound |
|---|---|---:|---:|
| `gap3` | 0,3 | 1055 | 3698 |
| `mixed` | 0,3,7 | 2280 | 5433 |
| `step4` | 0,4,8 | 1213 | 4554 |
| `step3` | 0,3,6,9 | 1433 | 5677 |
| `special` | 0,2,5,9 | 3410 | 5649 |
| `all` | unrestricted | 3701 | 6977 |

For `all` check the 154 profiles and 2,145 cases of the [12-cycle](../mixed_neighbors39_20261229/A11.md). For `step3` take every third vertex, enumerate omissions and masks with the first occupied vertex and mask at zero, and divide the coefficient of type $(k,k)$ by $\binom{12}k$ after permutation averaging.

In a regular graph of degree $d$ on $T$ sites at least $d(2M-T)$ ordered edges join occupied sites, since at most $d(T-M)$ end in vacancies. For `step3` type $(3,3)$ has $T=8192,d=440$. Weight $z$ changes the right side to $(B-880z)M+8192\cdot440z$.

For `special` group the levels into $A=\{0,2\}$ and $B=\{5,9\}$ with counts $a,b$. Use multipliers $(u,su,v,s(-1)^iv)$ with $s=\pm1$ and $(u,v)$ in $\{(1,0),(0,1),(1,1),(1,-1)\}$. Complementation gives $K_i(12-w)=(-1)^iK_i(w)$. Apply vacancy corrections on 4,096 vertices within each group and 8,192 across groups, with degree $\binom{12}w$. Use the opposite-neighborhood form on $A$, add $t(2048-a)$ for $t\ge0$, and bound both linear coefficients by their maximum. Check $CM^2\le DM+E$ in integers.

## Subsets and counts

For all 4,096 subsets combine disjoint bounds and average bounds after deleting one level. A level incident with two gaps of size one or two can be counted twice by combining the two pair bounds, the remaining levels and the set without that level, then dividing by two.

For $m$ words of one parity let $f_d(m)$ lower-bound their cube neighborhood. Start with $f_1(0)=0,f_1(1)=1$. Split on the last bit and minimize over feasible half sizes.

$$f_d(m)=\min_{p+q=m}\{\max(f_{d-1}(p),q)+\max(f_{d-1}(q),p)\}.$$

An adjacent level has at most $2048-f_{12}(m)$ sites. Combine both directions with the bounds omitting one or both levels. For each subset $S$ of the chosen levels require

$$5814-U(S^c)\le\sum_{i\in S}m_i\le U(S).$$

The `population` routine checks monotonicity of $f_{12}$, tightens integer intervals and bisects unresolved intervals. All 495 four-level sets fail even the strict improvement test. At 5,814 the survivors are 16 of 38 five-level types and 40 of 50 six-level types, or 336 of 792 and 782 of 924 placements. The [log](levels.txt) gives the largest five-level ceilings.

| Levels | Ceiling | Formal populations |
|---|---:|---|
| 0,1,3,6,9 | 6473 | 727, 796, 1252, 1650, 2048 |
| 0,1,2,5,8 | 6308 | 1024, 562, 1024, 1650, 2048 |
| 0,1,2,5,9 | 6303 | 873, 654, 876, 1852, 2048 |

Realizing these counts by compatible words and labels remains open.
