# Four or eight even levels per run at center density $577/16384$

The construction below attains [Cohn's 11D density](https://dspace.mit.edu/handle/1721.1/153311).
Its building blocks are the Witt frame and the four displacements on one side of the midpoint in Cohn's construction.
The new choice concerns which levels carry the matching and where a chain ends.
The [odd-layer theorem](witt.md) shows that the resulting rule for **run lengths and matching sizes** is necessary for periodic equality under its hypotheses. It leaves continuous freedom in the positions.

## Recipe

Take any two-sided sequence $e_i\in\{4,5\}$ in which two 4s never occur at indices differing by two.
Consecutive 4s are allowed. Put

\[
 l_i=[e_{i-1}=5],\qquad r_i=[e_{i+1}=5],\qquad m_i=4(l_i+r_i).
\]

Thus a run occupies $m_i=4$ or $8$ even levels. Consecutive runs start $2m_i$ apart in height. Add the horizontal all-ones vector to alternate runs. Use horizontal periods $2\mathbb Z^{10}$ throughout.

The description of one run uses a starting height of zero, $m=m_i$, $l=l_i$ and $r=r_i$. Write $u=\mathbf1$ and let $a,b$ be the first two coordinate vectors. Horizontal positions are taken modulo two. The sets $Q,O$ have 30 and 36 words respectively, as defined in the [Witt frame](witt.md).

* Place $Q$ at heights $0,2,\ldots,2m-2$ and $O$ at $1,3,\ldots,2m-1$.
* At every even level add the five matching words with consecutive coordinate pairs $(1,2), (3,4),\ldots,(9,10)$. When $e_i=4$ omit $a+b$ on each of these levels and add $b$ on the $m-1$ internal odd levels $1,3,\ldots,2m-3$.
* If $l=1$, place the following four sites with horizontal positions $u+ta$ and heights $z$. If $r=1$, include their reflections in the height $m-1$, with heights $2m-2-z$. Use each prescription independently.
* Include a single site at $u-b$ and height $8l-1$. With just one group of four this site sits on a boundary of the run. With two groups it sits halfway between them.

| $1000z$ | $1000t$ |
|---:|---:|
| −585 | 1 |
| 1406 | −195 |
| 3361 | 230 |
| 5292 | −293 |

The omitted pair frees an axis for a point at the neighboring chain's end. The internal odd sites recover all but one of the removed sites in that run. Thus a run contains $72m_i+[e_i=5]$ representatives. In any interval of consecutive whole runs, $\sum_i m_i=8\sum_i[e_i=5]+O(1)$, with zero discrepancy over a period. The center density is
\[
  \frac{72+1/8}{2^{11}}=\frac{577}{16384}.
\]
This works for aperiodic sequences too. For example, take all 5s apart from isolated 4s at indices $\pm 3^k$ for $k\ge2$. Even heights carry 34 or 35 sites per horizontal cell, odd heights carry at least 36 and nonintegral heights at most one. A translation period with nonzero axial component would induce an even integer period of the 34/35 sequence, which has unbounded gaps between its finite groups of 34s.

## Verification and example

[switches.py](switches.py) checks all six allowed triples and all nine allowed consecutive pairs of triples. A triple fixes a run, up to translation. Points lie in the closed interval $[-1,2m-1]$, so nonadjacent runs are already separated by height. The checker uses integer units of $1/1000$, minimizes over all horizontal translates, and requires squared distance at least $4$ in the original units. The shortest horizontal periods have length two.

| Cyclic word | Even levels in successive runs | Axial period | Horizontal component | Sites | Contact range | Sum of degrees |
|---|---|---:|---|---:|---:|---:|
| $5$ | 8 | 16 | $\mathbf1$ | 577 | 20–558 | 292534 |
| $5,4,4,5$ | 4,4,4,4 | 32 | $0$ | 1154 | 20–557 | 584788 |

The verifier separately checks both periodic cells, including the two wraps. Each site has 20 neighbors in its own horizontal coset. A second coset at distance two contributes $2^j$ contacts if $j$ horizontal components are at distance one modulo two. The difference in maximum contact number proves that these particular packings are noncongruent. The 1154-site cell is primitive. Its level counts modulo 32 admit no nonzero vertical shift, as verified in the checker. A level with a single site per horizontal cell then forces every horizontal period to belong to the displayed lattice.

[The 1154 coordinates](four.toml) use the basis $2e_1,\ldots,2e_{10},32e_{11}$ and an overall translation putting the first listed site at zero. Running `python3 -B switches.py` verifies the file against the constructed cell. The optional `--write` flag regenerates it.
