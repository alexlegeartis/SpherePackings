# Nonlinear replacements for the Barnes–Wall code in 53–64D

30 December 2026 · [Original research log](https://github.com/alexlegeartis/SpherePackings/blob/9eb9ca66d7c6a0ad017e519c9a32eb2ab6613f1c/research/bw_nonlinear_20261230/README.md) · [Research catalog](../CATALOG.md) · [Current bounds](../../BOUNDS.md)

For one code shared by all twelve dimensions the maximum size lies between **1,024 and 1,184**. The first target for a gain above 1% is 1,035. No density improvement was found. In each dimension the original lattice is optimal among intermediate lattices for the fixed period, parent section, scale and squared minimum at least sixteen.

Within the common 27-bit space $W$, a gain of one label requires replacing at least 214 original labels. A code of size 1,035 must lose at least 216 relative to every translate of $S$. Even one affine block of 256 labels directed inside $S$ limits the entire code to 1,024. The exhaustive tests below also exclude unions of cosets of seven-dimensional subspaces of $S$ in $W$, and of six-dimensional subspaces of $S$ in the smaller space $U$. The six-dimensional search throughout $W$ was sampled.

## Reproduction

Use Python 3.10+, G++ with C++17 and OpenMP, several GB of RAM and `OMP_NUM_THREADS` to set the thread count. Builds use a temporary directory.

~~~bash
python3 -B verify.py
python3 -B verify.py --search
python3 -B verify.py --candidate labels.json
~~~

The first command checks geometry, inputs, replacement bounds and exhaustive searches. The second adds sampled experiments. The [log](replay.txt) includes the earlier section check. The third accepts a JSON array of physical labels from zero to $2^{27}-1$, checks every difference and reports the density ratio. For example, `[0,1584128]` passes with $q=1$ and `[0,1]` fails.

## The common label space

Use the [section normalization](../packing_outlook_20261230/CHAIN.md) with six-bit masks $I,x$,

$$b_I(x)=2^{-\lfloor |I|/2\rfloor}[x\subseteq I],\qquad \|b\|^2=8\sum_x b(x)^2.$$

For $b=\sum_I c_I b_I\in B$, record $c_I\bmod2$ for even $|I|$ in increasing mask order. Bit zero denotes the empty set. Write $K$ for the zero fiber and $S$ for the [original ten-dimensional code](../bw64_layers_20261212/section-55.json). The space $W$ imposes zeros at masks 54,57,58,60,63. The [integer check](../packing_outlook_20261230/chain.py) realizes all 27 unit labels in every section. A compatible $C\subseteq W$ thus gives $|C|$ full cosets of the section of $K$ and density ratio $|C|/1024$ in each dimension. Extensions to 65–67D need a separate check.

In 53D these are exactly the available labels. The equation $b(0)=0$ forces $c_{63}$ even by expanding $8b(0)$. Thus $z=4b$ is integral and $z\bmod2$ is a Boolean polynomial of degree at most two with coefficient of $x_ix_j$ given by mask $63\mathbin{\mathrm{xor}}(2^i+2^j)$. The first ten coordinates vanish. Values at 0,1,2,4,8 remove the constant and four linear terms. Values at 3,5,6,9 remove the quadratic terms with complementary masks 60,58,57,54.

## Exact difference table

[geometry.cpp](geometry.cpp) enumerates short vectors in 64D and checks for witnesses already in 53D. A difference is compatible when its class has no vector of square below sixteen. The independently defined $F$ below has $F(0)=75735$. The quadratic form $q$ pairs complementary label bits.

| $F(v)$ | $q(v)$ | Nonzero differences in $W$ | Compatible |
|---:|---:|---:|:---|
| −41 | 0 | 64,921,472 | Yes |
| −297 | 1 | 25,804,800 | Yes |
| 215 | 1 | 41,271,296 | No |
| 2007 | 0 | 2,209,960 | No |
| 10199 | 0 | 10,199 | No |

Exactly 43,491,455 nonzero differences have short witnesses. The earlier sufficient condition requiring $q=0$ omitted the entire second compatible type.

### Short vectors

Set $h_x=(-1)^{|x|}z_x$. Since $\|b\|^2=\sum h_x^2/2$ is even, enumerate $0<\sum h_x^2\le28$. In 53D require $h_0=\cdots=h_9=0$ and $h_{10}=h_{11}$. Möbius inversion gives

$$(-1)^{|I|}\sum_{x\supseteq I}h_x=2^{2-\lfloor |I|/2\rfloor}c_I.$$

For the empty set require sum $4v_0\bmod8$, for singletons zero modulo four, for pairs $2v_I\bmod4$, for triples zero modulo two and for quadruples $v_I\bmod2$. Five-element sets have no further constraint and the full coefficient is automatically even.

The odd support $P$ is determined by eleven quadratic bits and an arbitrary affine part. Enumerate all 128 affine additions.

* If $P$ is empty, the possibilities are a single $\pm4$ or four or six entries $\pm2$ with index XOR zero. An even number of twos is necessary and two distinct indices cannot have zero XOR. The budget then excludes mixtures with a four. For four or six positions both values of $v_0$ occur by sign changes. Positions from twelve onward suffice for 53D witnesses.
* Otherwise the only weights at most 28 are 16, 24 and 28. Start with $\pm1$ on $P$ and $\pm2$ on disjoint $E$ of size at most $\lfloor(28-|P|)/4\rfloor$. At weight sixteen changing $h_x$ to $-3h_x$ costs eight and changes only $v_0$. An independent sign on $E$ already frees this bit. With $E$ empty use any unlinked odd coordinate. For linked $E=\{10,11\}$ the budget precludes another change.
* Use the 22-bit columns $p(x)=(1,x_i,x_ix_j)_{i<j}$. Let $t$ be half the integral sum of the columns on $P$, reduced modulo two, and $a$ the label bits in the fifteen pair positions only. The columns on negative odd entries must XOR to $t\oplus a\oplus\bigoplus_{x\in E}p(x)$. Combine linked columns 10 and 11. Group $E$ by residual after elimination. If necessary enumerate the kernel to determine $\sum h_x\bmod8$.

Compare all $2^{11}2^{16}$ combinations, checking the absence of a nonzero short vector separately at label zero.

## Character bound

For each of $2^{15}$ alternating six-by-six binary matrices form its principal Pfaffians $p_I$, including $p_\varnothing=1$. For each even subset $J$ take $u_I=p_{I\triangle J}$ when its first one is at $J$. [spectral.hpp](spectral.hpp) uses this multiset with 32-bit reversal to define

$$F(v)=\sum_u(-1)^{u\cdot\operatorname{rev}(v)}.$$

The verifier counts 75,735 terms, 23 trivial on $W$, and computes the table by integer Walsh transform. For a compatible code of size $M$ let $P_1$ count ordered pairs with $q(x+y)=1$. Sum the squares of the character sums to get

$$23M^2\le\sum_{x,y\in C}F(x+y)=75776M-41M^2-256P_1.$$

Thus $M\le1184$ and $4P_1\le M(1184-M)$. At 1,035 and 1,088 labels the average numbers of second-type partners are at most 37.25 and 24 respectively.

## All labels in each section

Let $W_n$ be the image of $B\cap V$ in the label space of the section $V$, and $c$ the number of characters trivial on $W_n$.

| $n$ | $\dim W_n$ | $c$ | $\lfloor75776/(41+c)\rfloor$ |
|---|---:|---:|---:|
| 53–55 | 27 | 23 | 1184 |
| 56–58 | 28 | 15 | 1353 |
| 59 | 29 | 7 | 1578 |
| 60–62 | 30 | 3 | 1722 |
| 63 | 31 | 1 | 1804 |
| 64 | 32 | 0 | 1848 |

For every lattice $K\cap V\subseteq L'\subseteq B\cap V$ of squared minimum at least sixteen, the index $[L':K\cap V]$ is a power of two. Each bound is below 2,048, hence the maximum index is 1,024, attained by $S$.

### Transport to 64D

[symmetry.cpp](symmetry.cpp) uses two [lattice isometries](../bw64_layers_20261212/README.md#short-vector-tests) per pair $D$. Translate indices by symmetric difference with $D$, or add bits at $I\supseteq D$ into $I\setminus D$. Each of the thirty transposes permutes the character masks with multiplicity, preserving $F$.

Move a zero bit to the full set by pair translations. For the all-ones label first create a zero by the second operation. Conjugate the second operation by a pair translation sharing exactly one index with its pair. The resulting maps preserve index sizes. They have four orbits on the $2^{15}$ configurations of quadruple bits, each meeting $W$ when the full bit is zero. Each difference can therefore be treated separately in $W$.

### Witnesses in sections

In 55D the first eight $z$ entries vanish and $z_8+z_9=0$. As in 53D this kills bits 63,60,58,57. Parity agreement at 8 and 9 with zeros at 0 and 1 kills bit 54. Thus $W_{53}=W_{54}=W_{55}=W$.

For 56–63D the first equation forces $z_0=0$ and integrality. The parities on the first eight entries form a quadratic polynomial on three variables of zero constant. Their support has even weight and index XOR

$$\sigma=4v_{60}\oplus2v_{58}\oplus v_{57}.$$

Linear terms contribute zero. Reduce the even rows of [chain.py](../packing_outlook_20261230/chain.py) modulo four. The allowed $\sigma$ are 0–7 in 63D, 0–3 in 60–62D, 0 and 2 in 59D, and zero in 56–58D. For $\sigma=0,\ldots,7$ the masks 0,192,160,96,136,72,40,24 give integral solutions on these positions.

Eight linear additions per quadratic part verify extendibility. For $x\ge8$ the columns $p(x)$ span all 22 dimensions, since a nonzero quadratic of degree at most two in six variables has weight at least sixteen. Adjust $h_x$ by multiples of two to meet the congruences modulo four, then by four on one free position to correct $v_0$.

For short witnesses use the [support enumeration](supports.hpp) with prescribed initial mask. For a nonzero mask both nonzero $z$ entries have the same sign, hence the signs of $h$ agree or differ according to the parity of the weight of $\sigma$. For all $2^{31}$ labels with full bit zero the witness test agrees with $v\ne0$ and $F(v)>0$, using the recorded path into $W$ to evaluate $F$.

## Replacement bounds

In [internal coordinates](spectral.hpp) write $(a,r,t,b)$ with bit lengths $(10,5,2,10)$ in increasing order. The first group gives $S$, the second the radical, and $t$ corresponds to 23350 and 177561. Both conversion directions are checked. Then

$$q(a,r,t,b)=a\cdot b+t_0t_1.$$

Set $U=\{b=0,t_0=0\}$. The [earlier graph](../packing_outlook_20261230/graph.json) agrees with the full table and has 1,919 forbidden nonzero differences. [subspaces.cpp](subspaces.cpp) checks that outside the union $b=0,t\ne3$ a label is compatible with at most 731 old labels. All exclusions below keep more than 731, so only those two branches are needed.

Delete $d$ old labels and select $m=d+e$ new ones $Y$ for gain $e$. For $x\in Y$ its nonempty incompatibility set $A_x$ in $S$ lies among deletions. Put $v_x=1_{A_x}/|A_x|$, $w_{xy}=\lceil10^6\langle v_x,v_y\rangle\rceil$ and $s_x=\sum_{y\in Y}w_{xy}$. For $d>0$ Cauchy gives $\sum s_x/m\ge10^6m/d$. Nonemptiness excludes $d=0$. For distinct compatible $x,y$,

$$s_x+s_y\le(m-2)T+B_{xy},$$

$$B_{xy}=w_{xx}+w_{yy}+2w_{xy}+\sum_z\max(0,w_{xz}+w_{yz}-T),$$

where $z$ runs over other new candidates compatible with both. For each $x$ average the largest $m-1$ values of $B_{xy}$ and round upward. With $B_m$ the maximum of these averages, averaging ordered pairs requires

$$2\cdot10^6m\le d((m-2)T+B_m).$$

[overlap.cpp](overlap.cpp) checks integers using 95 representatives modulo $S$ for both branches and 63 for $U$. Positive excess needs one term above $T/2$. These are the first deletion counts left open.

| Space | $T$ | 1025 labels | 1035 labels | 1088 labels |
|---|---:|---:|---:|---:|
| $W$ | 7960 | 214 | 216 | 224 |
| $U$ | 7400 | 222 | 225 | 234 |

Translation preserves compatibility. A 1,035-label candidate therefore meets any translate of $S$ in at most 808 labels.

## Exhaustive subspace searches

Let $H\subset S$ have dimension $r$. Translate a full coset to zero. Compatibility with every element of $H$ is constant on $x+H$ even if only one element of that coset is selected.

For fixed $(r',t,b)$ on the remaining coordinates, form $f(a)=[F(a,r',t,b)=-297]$. On an affine subspace of codimension $d$ the sum is at most the zero Walsh coefficient plus the largest $2^d-1$ absolute nonzero-frequency coefficients, divided by $2^d$. For $b=0,t=3$ this gives $760/8=95<128$ in dimension seven. For $b\ne0$ it gives $960/16=60<64$ in dimension six. The restriction of $q$ to $x+H$ is affine. If it takes value one for $r\ge7$, the ones contain a seven-dimensional flat for $b=0$ or at least a six-dimensional flat otherwise. Both contradict the bounds.

[subspaces.cpp](subspaces.cpp) enumerates reduced echelon matrices $A$ of rank $10-r$ with kernel $H$. For the preceding restriction $b$ belongs to the row space of $A$. Encode cosets by $Aa$ and $(r',t,b)$.

| Space | $r$ | Directions | Condition | Maximum |
|---|---:|---:|---|---:|
| $W$ | 8 | 174,251 | Contains one translate of $H$ | 1024 |
| $W$ | 7 | 6,347,715 | Union of full cosets | 1024 |
| $U$ | 6 | 53,743,987 | Union of full cosets | 1024 |

For $r=8$ there are at most six extra cosets beyond the three remaining old ones. The `cover` routine forms three groups each containing one old coset and chooses mutually incompatible representatives in each group. Translating them simultaneously by $H$ partitions each group into 256 incompatible sets. Together with $H$ this gives $4\cdot256=1024$ even without invariance. The other rows use a graph of compatible cosets, requiring the whole difference coset to pass. Exact recursion excludes the $2^{10-r}$-clique needed outside zero.

### All 32 bits in 64D

[full.cpp](full.cpp) tests five cosets with $r=8$ inside $S$ and arbitrary 32-bit representatives. For $M=1280$ the character inequality gives $P_1/M\le91$. Distinct polar functionals on $H$ would force at least four unordered pairs of cosets with half their differences of type two, averaging at least $4\cdot256/5$ partners. Equal functionals give constant $q$ on each difference coset. Even one pair at value one gives $2\cdot256/5>91$. Thus only $q=0$ differences need testing.

Split the transform into 32 parts of 27 bits. The counts for nonzero differences are

| $F$ | −41 | −297 | 215 | 2007 | 10199 |
|---|---:|---:|---:|---:|---:|
| Count | 2,103,615,360 | 906,608,640 | 1,240,842,240 | 43,825,320 | 75,735 |

Enumerate the annihilator of $H$ in $S^*$ by its three nonzero words in increasing order. Across 174,251 directions there are 16,457,599 nonzero candidate cosets, at most 142 per direction. No compatible four extend the zero coset.

## Sampled searches

* [moves.cpp](moves.cpp) removes conflicts and greedily refills $U$. For caps of 860, 768, 600, 512 and 256 labels per translate of $S$, 100 runs of 8,000 moves each gave best sizes 868, 782, 628, 550 and 512.
* [mixed.cpp](mixed.cpp) fixes a seven-dimensional $H\subset S$ and a compatible pair at $q=1$. In 1,000 runs of 3,000 moves the best size was 968. All final pairs were checked.
* [five.cpp](five.cpp) tested 131,072 five-dimensional kernels of $[I_5\mid A]$ inside $S$ in $U$. No 33 cosets including zero passed the clique search with coloring.
* [fresh.cpp](fresh.cpp) sampled six compatible independent generators in $W$, requiring the first 0, 2, 4 or 5 from $S$ in four series of 50,000 trials. Each chosen space was checked exhaustively for seventeen cosets. Among 358,912,762 additional candidates with repeats there was no full coset at $q=1$ and no compatible set of seventeen.

For seventeen cosets of size 64 the average second-type count is at most 24. A nonzero polar form on $H$ makes at least a quarter of every translate have $q=1$, by partition into planes with odd sum of values. If the polar form vanishes but $q$ is nonzero on $H$, each point has 32 such partners within its coset. Distinct polar functionals on $H$ force at least sixteen unordered coset pairs with half their differences of the second type, averaging $16\cdot64/17>24$. Thus after translation $H$ is totally singular and representatives lie in $H^\perp$. This justifies the restriction for each sampled space.

Incomplete blocks in different directions remain open, including a seven-dimensional block without invariance. A 64D-only search can use five more bits. For unions of classes with direction in $S$ even there the direction must have dimension at most seven for an improvement.
