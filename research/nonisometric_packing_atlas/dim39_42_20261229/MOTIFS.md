# Can several translates improve any of the 118 sections?

Take any section $S$ in [the atlas](README.md) and any set of $m>1$ distinct translates from $S^*/S$. Optimize the common radius **after** taking the union. For every one of the 118 cases the best center density is exactly

$$
9(8/9)^{39/2}\,\delta(S)=0.905249558575881\ldots\,\delta(S).
$$

Nine translates at squared minimum $16/3$ attain the bound. The singleton therefore wins in each case. Arbitrary real offsets and subsets of individual translates are outside this calculation. This extends the project's [earlier result for a single embedding](../../p48p_k9_actual_39_20261126/README.md).

Run `python3 verify.py --motifs`. The proof uses the same complete 40D dual shell as the classification. It does not need a large stored distance table.

## The finite groups

Write $u$ for the primitive normal, $v$ for a dual vector of $L$, and $d=vJu^\mathsf T$. The projection onto $u^\perp$ maps $L^*$ onto $S^*$. Put $t(v)=(vJ)_{1,\ldots,8}\bmod 3$. This is a label for $L^*/L$ because the first eight columns of the color matrix are invertible. The map
$$
\pi v\longmapsto
\big(t(v)\bmod\langle t(u)\rangle,\ d\bmod 10\big)
$$
identifies $S^*/S$ with $\mathbb F_3^7\times\mathbb Z/10$. Adding $u$ to the lift changes $d$ by ten. Adding an element of $S$ changes neither coordinate. Conversely, if $d=10k$ and $t(v)=j t(u)$, then $v-ju$ is primal and $d-10j$ is divisible by three. Hence $j=k\bmod 3$, so $v-ku$ is primal and orthogonal to $u$. This proves injectivity, and the order is $3^7\cdot 10=21870$. To encode the first coordinate, subtract the multiple of $t(u)$ that clears its first nonzero position and omit that position.

## Witnesses and pruning

For each nonzero class $x$ take an upper witness $U(x)$ for 30 times its squared depth. First try all single signed dual vectors of scaled norm ten, giving $100-d^2$. For classes still missing, use differences of two such vectors with the prescribed difference of labels. A pair $v,w$ yields
$$
200-20vJw^\mathsf T-(d_v-d_w)^2.
$$
One may restrict the search to $|d_v-d_w|\le 5$ and stop as soon as the witness is at most 160. Only an upper bound is needed. The program checks that all classes have witnesses through 171, and uses the smaller witness on a pair of opposite classes.

Set $B(x)=180-U(x)$. For any motif let $b$ be the **largest** $B$ of its nonzero differences. Its squared density ratio to the singleton is at most $m^2((180-b)/180)^{39}$. Therefore it suffices to bound its size by
$$
M_b=\left\lfloor\sqrt{81\cdot 160^{39}/(180-b)^{39}}\right\rfloor.
$$
At each attained threshold $b$ the program searches the difference graph with edges $B(x-y)\le b$ between distinct vertices. Translate one vertex to zero. A larger motif would require a clique of size $M_b$ among its neighbors. Greedy independent color classes bound every prefix of the branch order. Reverse branching intersects the remaining vertices with the chosen vertex's neighbors, or prunes the prefix when the color bound is too small. The search has no early termination budget. Integer square roots determine every target.

## Equality

If $U(x)=160$, any shorter squared norm in that class would have numerator 100 or 40 since $S$ is even and $x$ is dual. Normalize a lift to $|d|\le 5$. Numerator 40 is impossible by the dual minimum. Numerator 100 requires $d=0$ and scaled norm 10 by $10vJv^\mathsf T-d^2=100$ and evenness. All such vectors were considered first. Thus a witness of 160 is exact. The separate positive clique test finds nine vertices with all pair differences at this value in every section.
