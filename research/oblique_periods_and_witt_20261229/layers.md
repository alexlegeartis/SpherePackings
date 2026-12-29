# Arbitrary real translations of binary layers

The packing minimum is two. In dimension $n+1$ each horizontal level is
\[
             t+C+2\mathbb Z^n,\qquad
             C\subseteq\{0,1\}^n,\quad t\in\mathbb R^n.
\]
Use nonempty codes of minimum Hamming distance at least four. These hypotheses keep the horizontal periods fixed.

| $n$ | Rate $B$ per horizontal cell per unit height | Minimum gap for independent layers | Upper center density $B/2^n$ |
|---:|---:|---:|---:|
| 9 | 20 | $1/2$ | $5/128$ |
| 10 | 36 | $5/9$ | $9/256$ |

**Independent layers.** Subject to the gap in the table, heights, codes and translations can vary independently without any vertical periodicity. The bounds are sharp. [layers.py](layers.py) realizes the two rates by splitting Best's 40 words and the shortened 72-word Witt construction on their last bit and repeating with period two.

**Single oblique period.** If the whole packing consists of one such level and its translates by all integer multiples of a vector $(v,h)$, the upper bounds hold for every $h>0$ and every $v\in\mathbb R^n$. This part uses [glide.cpp](glide.cpp). Sharpness of the independent-layer estimates does not imply sharpness for a single repeated code.

## Two levels

Write $A(d,s)$ for the maximum size of a binary length-$d$ code of minimum distance $s$. The external inputs from [Brouwer's tables](https://aeb.win.tue.nl/codes/binary-1.html) are
\[
   A(d,4)=2,4,8,16,20,40,72\qquad (d=5,\ldots,11).
\]
Puncturing and extending by parity give $A(d-1,3)=A(d,4)$.

Consider two levels at gap $h$ with total size $N$. We prove $N\le2Bh$ in the independent-layer ranges. Summing over consecutive levels bounds the rate, with only a bounded endpoint error. This gives an upper-density bound by horizontal periodicity.

Absorb integer parts of the relative shift by changing binary labels. Reflections and a common permutation put the remaining shift in the simplex $1/2\ge t_1\ge\cdots\ge t_n\ge0$. If a cross pair differs on $S$, the nearest squared horizontal distance is
\[
     g_S(t)=\sum_{i=1}^n(t_i-[i\in S])^2,\qquad g_S(t)\ge D=4-h^2.
\]
Each mismatch adds $1-2t_i\ge0$, increasing weakly with the index. Put $a=\{1,n-1,n\}$. If $g_a<D$ then all cross pairs differ on at least three coordinates after deleting coordinate one. Within a level, puncturing also leaves minimum distance at least three. Thus the union is injective after puncturing and $N\le A(n,4)$, enough at every gap under consideration.

Otherwise $g_a\ge D$. If the last $k$ bits (the suffix) of a cross pair differ in at most $r$ positions, then $g_{T(k,r)}\ge D$ for
\[
     T(k,r)=\{1,\ldots,n-k\}\cup\{n-r+1,\ldots,n\}.
\]
The following are exact maxima of $\min(g_a,g_T)$ on the shift simplex, with the indicated replacement for $a$ on the last line.

| $n$ | Second support $T$ | Maximum |
|---:|---|---:|
| 9 | $T(3,1)$ | $83/25$ |
| 9 | $T(4,0)$ | $3$ |
| 10 | $T(3,1)$ | $32/9$ |
| 10 | $T(5,1)$ | $27/8$ |
| 10 | $T(5,0)$ | $3$ |
| 10 | $\{3,4,5,9\}$ | $19/6$ |
| 10 | $T(5,0)$ with first support $\{9,10\}$ | $11/4$ |

For any two supports the difference of the quadratics is affine. Cut the simplex by its zero hyperplane. On either piece the smaller quadratic is convex. Test the original vertices (initial strings of halves) and each crossing of a simplex edge with the hyperplane. This is the rational calculation in `joint`.

We also need three small vertex-boundary estimates. In the $d$-cube let $F_d(s)$ lower bound the size of the closed one-neighborhood of a set of size $s$. Start with $F_0=(0,1)$. Splitting into two halves gives the valid recursion
\[
 F_d(s)=\min_{i+j=s}\left(\max(F_{d-1}(i),j)+
                                  \max(F_{d-1}(j),i)\right)
\]
where each part fits in a half. For two nonempty subsets at cross distance at least two, apply this to the smaller set. The combined size is at most 5 in dimension 3 and 12 in dimension 4. In dimension 5 it is at most 24 when each side has size at least two.

### Nine horizontal coordinates

* $1/2\le h<4/5$. Here $D>83/25$, so the two suffix sets of length three have cross distance at least two. There are at most five labels in all and each holds at most $A(6,4)=4$ words. This gives $N\le20$.
* $4/5\le h<1$. Here $D>3$. The two suffix sets of length four are disjoint, giving $N\le16A(5,4)=32$.
* $h\ge1$. The individual code bounds give $N\le40$.

Each bound is at most $40h$.

### Ten horizontal coordinates

* $5/9\le h<2/3$. Here $D>32/9$. The three-bit suffixes give $N\le5A(7,4)=40$.
* $2/3\le h<7/9$. Here $D>27/8$. The five-bit suffixes have cross distance at least two. If one side has just one label then $N\le2+40$. Otherwise $N\le24A(5,4)=48$.
* $7/9\le h<8/9$. Here $D>19/6$. The five-bit suffix sets are disjoint, and the argument below gives $N\le56$.
* $8/9\le h<1$. Disjoint suffixes give $N\le32A(5,4)=64$.
* $1\le h<10/9$. If all cross distances in bits are at least three, append a bit indicating the level to obtain $N\le A(11,4)=72$. Otherwise $g_{\{9,10\}}\ge D>11/4$. The last row of the maxima table again forces disjoint five-bit suffixes.
* $h\ge10/9$. Always $N\le80$.

These bounds give $N\le72h$. To justify the 56 bound, call a suffix **double** when it holds two words. If a double and a label of the other level differ only at a single coordinate from 6 through 9, some cross pair differs in at most three prefix positions. Indeed the double's two prefixes have distance at least four in five positions. Their two distances to a fixed prefix sum to at most six. The resulting score is bounded by $g_{\{3,4,5,9\}}$, which is impossible by the joint maximum.

Split the suffix cube into halves according to bit 10. Write $U,V$ for occupied labels in a half and $U',V'$ for its doubles. If the same half contains both kinds of doubles, the 4-cube bounds give $|U'|+|V|\le12$ and $|V'|+|U|\le12$. This gives at most 24 words there and 32 in the other half. If a level has no doubles anywhere, it either uses at most 16 labels, giving $N\le16+40$, or costs more than 16 out of the 64 possible slots. In the remaining case the doubles of each side lie in different halves. Each level contributes at most $A(9,4)=20$ in its double-containing half. All other words are at single labels and each costs a slot. Hence $N\le40+(64-N)$.

## Arbitrarily small pitch of a repeated code

Write $m=|C|$. At pitches below the independent-layer threshold, enlarge the pitch to the threshold. No distance decreases. The pair result then gives $m\le10$ or $m\le20$ respectively. To improve the rate would require $h<m/B$. Increasing the pitch to $m/B$ would make every distance between different levels strictly larger than two. In particular, for all $z\in C\oplus C$ including zero,
\[
  \sum_i \operatorname{dist}(kv_i+z_i,2\mathbb Z)^2+
         (km/B)^2 > 4,\qquad 1\le k,\quad km<2B.
\]
Only these necessary inequalities are used.

Reflect and permute the coordinates to get $0\le v_1\le\cdots\le v_n\le1$. The checker covers this entire region by closed boxes with endpoints in units $1/2880$. A box represents **all real values** inside. In each coordinate the maximum squared distance over an interval occurs at an endpoint or an odd integer. The pitch and all endpoint computations are integral after scaling. A failing zero mask rejects the box. For the other masks retain only weights at least four passing all the upper-bound tests. Call the resulting set $S$.

After translating one codeword to zero, the others form a clique of size $m-1$ on $S$ under the adjacency $i\oplus j\in S$. The checker uses a greedy coloring. Vertices in the first $q-1$ colors alone cannot contain a $q$-clique. Branch on the remaining vertices in reverse order, deleting each after its branch. Exceeding the recursion budget counts as inconclusive and always leads to subdivision.

The optional fast exclusions use integer nonnegative weights $w_a$ on binary characters. Let $F(z)=\sum_a w_a(-1)^{a\cdot z}$. Then
\[
  \sum_{x,y\in C} F(x\oplus y)
      =\sum_a w_a\left(\sum_{x\in C}(-1)^{a\cdot x}\right)^2\ge0.
\]
Thus some $z\in S$ must satisfy $F(0)+(m-1)F(z)\ge0$ for $m>1$. The checker verifies nonnegativity and computes every transform itself. The choice of weights affects only speed.

For subdivision take a widest interval and its group of consecutive identical intervals. Try every possible number of those ordered coordinates in the lower half, including zero and all. Children include the split face. An unresolved box too small to split raises an error. A full successful replay gives the following totals, counting the roots.

| Dimension | Sizes | Boxes visited | Subdivided | Rejected by character tests |
|---:|---:|---:|---:|---:|
| 10 | 1–10 | 42534 | 13827 | 114 |
| 11 | 1–20 | 1992100 | 792397 | 23014 |

## A different change of angles

There is also a short obstruction when **all** periods are allowed to change angles while retaining length two. For binary fractional positions $c/2$ in that period basis, any pair differing in $d$ coordinates has $2^d$ lifts with independently chosen signs on those half-periods. The mean squared length is $d$. Thus $d\ge4$, and for $d=4$ all those lengths equal four. Taking the signed average against each product of two signs forces orthogonality of every pair of active periods. If any two periods are oblique, puncture those two coordinates. The remaining distance is at least three. This bounds the number of sites by 20 in 10D and 40 in 11D. A smaller cell with fewer sites would require a separate volume argument.

For the analogous [five triangular planes](../low_dimensional_search_20261229/layers.md) in 10D take each diagonal Gram block equal to $\left(\begin{smallmatrix}4&-2\\-2&4\end{smallmatrix}\right)$ and each symbol a multiple of $(1,2)/3$ modulo the plane lattice. In a differing coordinate the three nearest displacements have mean zero, squared norm $4/3$ and affinely span the plane. Average over independent choices of lifts to obtain $d\ge3$. At $d=3$ every choice gives squared norm four, so taking mixed differences forces every cross Gram block on those active planes to vanish. If even one pair of planes is oblique, puncturing that pair leaves a length-three ternary code of distance at least two, with at most nine words by deleting one more coordinate. This rules out tilting a full 18-site ternary motif with its diagonal blocks fixed.
