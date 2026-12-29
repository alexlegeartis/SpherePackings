# Equality with transverse switches

Use the [four-level itinerary](../oblique_periods_and_witt_20261229/switches.md) $5,4,4,5$. An index $(k,n)\in\mathbb Z^{10}\times\mathbb Z$ refers to a nominal cell translated by $(2k,32n)$. Each index gives 1154 centers, specified in integer units of $1/40000$ by [construction.py](construction.py). Some representatives cross cell boundaries. They belong to the index that generated them.

Here is a self-contained description, using zero-based coordinates and the Witt sets of the [proof](proof.md). The four runs start at heights $0,8,16,24$ relative to the cell. Add the horizontal all-ones vector modulo two to the binary words of runs 1 and 3. Use $u=\mathbf1$ and let $a,b$ be the first two coordinate vectors.

* In a run of type $e$ put $Q$ at relative heights $0,2,4,6$ and $O$ at $1,3,5,7$. At each even level include two matching pairs within each group $A=(2,3,4,5)$ and $B=(6,7,8,9)$. Each pair is the indicator of its two positions.
* In type 5 add $a+b$ at the four even heights. In type 4 add $b$ at the three odd heights $1,3,5$.
* In runs 0 and 1 use $u-b$ at height 7, and use $u+ta$ at heights $z$, with
\[
  (1000z,1000t)=(-585,1), (1406,-195), (3361,230), (5292,-293).
\]
  Apply the sign change to the binary base word before the offset. In runs 2 and 3 reflect these five heights by $z\mapsto6-z$.

## Independent matching choices

For either group choose any of the three perfect matchings of its four positions. The choice at one even plane may depend arbitrarily on the six entries of $k$ outside that group. Choices for the other group and at other planes are independent.

To verify separation, compare two modified sites. In different even planes height suffices. Pairs in different groups in the same plane have disjoint supports. For two pairs in one group, distinct outside indices force a gap of at least two in an unchanged coordinate. With identical outside indices the matching is the same. Finally the distance from a modified site to any unchanged site is bounded by the test using its own uniform matching choice. The checker verifies all nine uniform choices against every relevant translate of the rectangular cell.

In [double.toml](double.toml) the matching on $A$ alternates with the parity of $k_0$. The periods are $4e_0,2e_1,\ldots,2e_9,32e_{10}$. Its 2308 sites give center density
\[
          \frac{2308}{4\cdot2^9\cdot32}=\frac{577}{16384}.
\]
[double.py](double.py) reads the exported TOML, verifies its Gram matrix, and computes all torus distances directly from the fractional coordinates. For contact counts, each tied coordinate at half a period doubles the multiplicity. There are also 18 contacts with the other lifts of the same site. The degree range is 20–557 and the sum of degrees is 1169448. The level populations rule out a vertical shift modulo 32. A two-site level leaves just one candidate for an extra horizontal period, and testing the entire set excludes it. Thus the cell is primitive.

## A packing with no nonzero translational period

Let $f(r)$ be the parity of the number of ones in the binary expansion of $|r|$. For each of $G=A,B$ choose between the first two matchings by
\[
             f(n)+\sum_{j\notin G} f(k_j)\pmod 2.
\]
Use no height shifts. Every integer plane has at least 34 centers per transverse volume $2^{10}$. Every nonintegral occupied plane has one. The integer-plane densities have least period 32 as checked by the generator. A period of the packing must therefore shift height by $32s$. A nonintegral plane consists of a single coset of $2\mathbb Z^{10}$, requiring a horizontal shift $2t$ for integer $t$.

The matching on each slice can be read from its occupied binary pair positions. Invariance of the rule on all outside indices, varying one index at a time, requires $f(r+h)-f(r)$ to be constant modulo two for $h=s$ and every $h=t_j$. Both groups together see all coordinates. This would give period $2h$ of $f$. No positive integer $p$ is a period. For $2^m>p$, the value $f(2^m-p)$ is the parity of $m$ minus the number of ones in $p-1$, whereas $f(2^m)=1$. Varying $m$ gives a contradiction. Thus $t=0$ and $s=0$.

## Individual real height choices

For each of the 16 off-plane sites per cell, independently, any vertical displacement in $[-1/40000,1/40000]$ preserves the minimum. The nine separation checks give a minimum squared-distance excess of $113/500000$ above four for distinct types involving these sites. Copies of the same type at a common height already have horizontal separation at least two, and other copies differ by a full vertical period. For a pair of different types whose old vertical gap is at most $2+2/40000$ the worst decrease in squared distance is at most
\[
           8/40000+4/40000^2 < 113/500000 .
\]
Larger vertical gaps stay at least two. This includes simultaneous independent choices at all cells and is compatible with every matching rule above.

With the fixed matchings and no other variation, toggling these heights by $0$ or $1/40000$ according to $m\cdot k\bmod 2$ realizes every index-two horizontal sublattice of $2\mathbb Z^{10}$, as $m$ ranges over the 1023 nonzero binary masks.

## Using the generator

~~~python
from construction import cell, D, fixed, doubled, aperiodic, parity_shift

k = (0,) * 10
block = 0
points = cell(k, block, choose=aperiodic)
# Each tuple gives all 11 coordinates after division by D = 40000.
points_with_all_horizontal_periods_doubled = cell(k, block, choose=doubled)
points_with_one_parity_condition = cell(k, block, choose=fixed, shift=parity_shift(17))
~~~

In the `doubled` rule the even-plane index $j=0,\ldots,9$ selects the parity of $k_j$ on each group not containing $j$. All remaining planes use the original pairs. Each coordinate is tested by at least one group, so the horizontal periods are precisely $4\mathbb Z^{10}$. In all examples the representative displacements are uniformly bounded. Counting nominal cells gives the same center density even without any period.
