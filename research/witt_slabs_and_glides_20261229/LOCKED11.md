# A finitely jammed 11D packing at center density 577/16384

There is a choice of the nine extra sites of [Cohn's 577-point
construction](https://dspace.mit.edu/handle/1721.1/153311) for which
**no finite set of centers can move continuously with the remaining
centers fixed**. The cell volume and the count have not changed. The
contact range changes from 20–558 for the rational reference offsets in
the [Witt frame](SLABS.md) to **41–566**. The minimum degree increases
even though the center density is the same.

This finite-support property does not imply jamming for periodic motions.
In particular, translating a full row is an infinite-support motion.

## Coordinates

Keep the first 568 representatives of the witness in **slabs11.py**.
They are the 35-word and 36-word rows at heights 0 through 15. Use
horizontal periods $2e_i$ in ten dimensions and the period
$(\mathbf1,16)$. All horizontal positions of the nine extra sites are
measured from $\mathbf1$.

Start with $b_0=\sqrt2-1,\ t_0=0$. For $i=1,2,3$ define
$$
 b_i=\frac{2r_i^2}{1+r_i^2},\qquad
 t_i=\frac{(1-r_i)^2}{1+r_i^2}.
$$
Choose $r_i$ in the indicated interval to satisfy
$$
 (2+b_i-b_{i-1})^2+(t_i+t_{i-1})^2=4 .
$$

| $i$ | Interval for $r_i$ | Approximate height | Approximate offset along $e_0$ |
|---|---|---:|---:|
| 0 | – | −0.585786438 | 0 |
| 1 | (0.50353239, 0.50353240) | 1.404524603 | −0.196626456 |
| 2 | (0.46670920, 0.46670940) | 3.357717878 | 0.233531686 |
| 3 | (0.40764900, 0.40765200) | 5.284997296 | −0.300878313 |

Use heights $2i-1+b_i$ and offsets $(-1)^it_i e_0$. Reflect these four
points in height 7, keeping the horizontal positions. Add the midpoint
at height 7 with offset $-e_1$.

The table's rounded heights and offsets are for orientation only. The
equations and intervals specify the points. The end point has a contact
with the preceding matching because the axial and transverse distances
are both $\sqrt2$. Each subsequent point is in contact with its predecessor
by definition, and touches the even row just above it because
$(1-b_i)^2+(1-t_i)^2=1$ and the remaining horizontal cost to its nearest
words is three. The reflected contacts have the reversed orientation.

## Exact check

Run **python3 locked11.py**. It first verifies the rational comparison
offsets. For the new points, it bounds the square root with integer
square root and the three circle parameters by rational intervals.
At the two ends of each interval the defining expression is strictly
below and strictly above four, respectively, for the entire preceding
enclosure. This proves existence by continuity. The expression is
strictly increasing there. Indeed $t=1-\sqrt{2b-b^2}$ has
$|dt/db|\le3/\sqrt7$ on $[1/4,1/2]$, while $2+b-b_{\rm prev}>3/2$
and $t+t_{\rm prev}<2/3$.

The script considers every pair of representatives and axial glide index
$-1,0,1$. Larger indices separate by height since the whole interval has
length below 16. The horizontal distance is minimized modulo two in each
coordinate. Only coordinate zero can have an uncertain fractional part.
Every comparison is either decided by interval arithmetic or identified
as one of the three exact contact equations above. Each horizontal
component at distance one doubles the contact multiplicity. There are
also 20 contacts per point from the horizontal periods.

For the nine added points in height order the degrees are
$$
 41,\ 118,\ 118,\ 117,\ 500,\ 117,\ 118,\ 118,\ 41 .
$$
For the rational offsets the eight off-center degrees are 20 with no
contact at a different height. Each such center can make a sufficiently
small vertical motion by itself.

## Finite jamming

The checker verifies a contact strictly above and another strictly below
**every** center. For an infinitesimal motion preserving nonoverlap to
first order, the velocity component along a horizontal axis is
nondecreasing along each bi-infinite chain of contacts spaced two apart
on that axis. With finite support it must vanish. This holds for every
horizontal component.

Along a contact with increasing height, the remaining vertical velocity
is therefore nondecreasing. From each center a strictly ascending and a
strictly descending contact path leave any finite support. Its vertical
velocity lies between zero and zero. Thus there is no nonzero feasible
first-order motion of finite support.

For a fixed finite set of movable centers, arbitrarily small nontrivial
feasible displacements would yield such a motion by normalizing the
displacement vectors and taking a convergent subsequence. The linear
inequalities follow from the squared distances at the original contacts.
This proves isolation for every finite choice of movable centers.
