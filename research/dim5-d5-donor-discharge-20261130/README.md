# Exact two-cell compensation beside a completely plugged \(D_5\) root star

30 November 2026. Unrestricted packings of balls in five dimensions throughout. This is a local positive discharge, not a new global density upper bound. Root units: center distance at least \(\sqrt{2}\), center ball radius \(1/\sqrt{2}\), and ordinary \(D_5\) cell volume 2.

## Statement and legal motif

Let \(e_1,\ldots,e_5\) be an orthonormal basis. Suppose the centers contain \(o=0\), the forty roots \(\mathcal R=\{\pm e_i\pm e_j:i<j\}\), and all thirty-two diagonal plugs \(p=(4/5)(\pm1)^5\). Add the following 12-point collar at \(r=e_1+e_2\):
\[
\mathcal C_r=\{\,r+e_i\pm e_j:i\in\{1,2\},\ j\in\{3,4,5\}\,\}.
\]
This gives 85 distinct sites. The certificate checks all 3,570 pairwise squared distances with integer coordinates scaled by five. The smallest squared distance is \(2\). In any packing containing these sites, with no constraint on other centers, one has
\[
V(o)=\frac{89}{45},\qquad
V(r)\ge\frac{324412832955207257}{155355913767600000}>2.08819,
\]
and consequently
\[
V(o)+V(r)\ge 4+\frac{1138739086747473}{17261768196400000}>4.06596.
\]
This lower bound remains strictly above \(4.005\) if each of the 85 centers is matched within Euclidean distance \(1/2000\) (in one common orthonormal frame after translation) to the reference sites. The matched \(o,r\) are the two cells in this perturbative assertion; the remaining centers can still be arbitrary. Saturation is allowed but not needed. The 12 collar sites are not proved present in an arbitrary completely plugged patch.

## Polarity via separation

In coordinates centered at \(c\), take known contact directions \(w\) with \(\|w\|^2=2\), and set \(P_W=\{x:w\cdot x\le1\ \forall w\}\). For any other center \(z\), write \(q_z=2z/\|z\|^2\). Separations \(\|z-w\|^2\ge2\) imply \(w\cdot q_z\le1\), so \(q_z\in P_W\). Thus \(P_W\cap P_W^\circ\) is a protected subset of the actual cell; its first factor respects the contact bisectors and second factor the arbitrary other sites. Here \(P^\circ=\{x:q\cdot x\le1\ \forall q\in P\}\). This fact neither assumes nor asserts a lattice extension.

At the anchor, \(P_W=\{|x_i|+|x_j|\le1\}\) has volume \(2\), with support function \(h(y)=\max(\|y\|_\infty,\|y\|_1/2)\). This follows by sorting absolute coordinates, or from the signed axes and the \(32\) half-sign vertices. In each of the \(32\) orthants, split into the cube \(x_i\le1/2\) of volume \(1/32\) and the five parts where one coordinate is \(1/2+t>1/2\) and all others are bounded by \(1/2-t\); each such part has volume \(1/160\). The protected subset is \(P_W\cap\{\|x\|_1\le2\}\). The \(32\) matching plug bisectors all lie on the latter boundary, so the actual anchor cell is exactly this set. In each orthant the removed part in the cube has volume \(1/3840\) (the sum of five deficits is less than \(1/2\)); each protruding part has volume \(\int_0^{1/6}(1/2-3t)^4/24\,dt=1/11520\). The loss is \(32(1/3840+5/11520)=1/45\).

At the donor \(r\), use \(33\) contacts. The anchor and the twelve common contacts among the root star give \(-e_1-e_2\) and \(-e_i\pm e_j\) for \(i=1,2,\ j=3,4,5\); the collar gives \(+e_i\pm e_j\). The eight tangent plugs have first coordinates \(-1/5,-1/5\) relative to \(r\), and last three coordinates independently equal to \(\pm4/5\). Write \(x=(a,b,u_1,u_2,u_3)\), \(A=\max(|a|,|b|)\). Then the exact contact polytope is
\[
P=\{-a-b\le1,\quad |u_j|\le1-A,\quad \sum_{j=1}^3|u_j|\le J=(5+a+b)/4\}.
\]
It is full-dimensional, bounded, and \(\|x\|\le\sqrt3<2\): \(A\in[0,1]\) and \(\|x\|^2\le2A^2+3(1-A)^2\le3\). This radius observation is only for the stability argument; it is not used as a loose cap estimate for volume.

## Transparent exact polar and volume receipt

Sort \(a\ge b\) by swapping the first two coordinates, and sort nonnegative absolute last coordinates \(t\ge s\ge u\ge0\) by their signed permutations. This gives multiplicity \(2\cdot3!\cdot2^3=96\), up to null boundaries. Divide by sign of \(a+b\). For \(a+b\ge0\), \(c=1-A=1-a\); for \(a+b\le0\), \(c=1+b\). The two base polygons are given by \(a\ge b\), \(-a-b\le1\), the stated sign, and \(c\ge0\). Split each polygon at the four lines \(J=kc,\ k=0,1,2,3\). For fixed \(a,b\), extremal vertical points on the positive cube cut by \(\sum|u_j|\le J\) have \(k\) coordinates equal to \(c\), possibly one residual \(\min(c,J-kc)\), and the rest zero (or just \(k\) full coordinates). Take these values sorted, at each feasible base line intersection. Completeness for support follows because after each subdivision these candidates are affine in \(a,b\), and rearrangement matches the sorted first two and last three coordinates of the support direction. There are seven base breakpoints in each sector, and \(27\) distinct candidate support row orbits before discards.

For a candidate \(q\) its row can be dropped if its dot with every listed candidate is at most 1, since by the same sorting argument that is its true maximum over \(P\). The ten rows left, written \((\ell_1,\ldots,\ell_5;d)\) for \(\ell\cdot x\le d\), are
\[
\begin{array}{rrrrr|r}
0&0&4&1&0&4\\
1&1&0&0&0&1\\
3&3&7&7&0&10\\
1&1&1&1&1&2\\
1&-1&0&0&0&1\\
3&-3&5&5&0&8\\
7&-7&0&0&0&12\\
7&-7&5&0&0&12\\
7&-7&5&5&0&12\\
7&-7&5&5&5&12 .
\end{array}
\]
The first two axial rows \(a+b\le1\) and \(a-b\le1\) reintroduce the usual diamond \(|a|+|b|\le1\) in the protected subset, even though the corresponding three axial neighbors were not assumed present. The last four rows are harmless to keep together; the last dominates its preceding three in the sorted chamber.

For each sector, enumerate all feasible intersections of five independent boundary planes; every vertex must appear. Exact homogeneous integer coordinates are obtained from cofactors. Triangulate by choosing the first vertex and recursively coning over each facet not containing it. Every facet of each face is its intersection with one original boundary plane; test for affine dimension one below the face and deduplicate. Each simplex contributes its absolute rational determinant divided by \(5!\), so no numerical polytope routine or rounded coordinate occurs. The results before multiplication by \(96\) are:

| Sector | Vertices | Nonoverlapping simplices | Volume |
|---|---:|---:|---:|
| \(a+b\ge0\) | 41 | 114 | \(27022123622763131/2339477289676800000\) |
| \(a+b\le0\) | 32 | 77 | \(1315711087/128972390400\) |

Portable replay: run `node verify.mjs` from this directory. It checks all pair separations, both exact halfspace volumes, and the perturbation arithmetic. An independent uncut calibration compares the \(15\)-collar Voronoi polytope with no polar rows to the direct clipped-cube integral. With \(|a|+|b|\le1\), its cross section is \(8/6\sum_{k=0}^3(-1)^k\binom3k(J-kc)_+^3\). Integrate on the four sign sectors of the triangle \(0\le B\le A,\ A+B\le1\) and multiply by 2 for the swapped order. For signs \(\sigma,\tau\), the affine heights at its vertices multiplied by 8 are \(10-8k,10-4k+\sigma+\tau,10+2\sigma\); integrate divided differences of \(x_+^5\). This gives \(105941/50400\), as independently obtained by pulling triangulation with no polar rows. An explicit continuation exhibiting exactly this uncut donor cell is
\[
\{z\in D_5:5\|z\|^2+6\ge8\|z\|_1\}\ \cup\ (4/5)\{\pm1\}^5.
\]
The displayed eligibility is precisely separation from all plugs (it drops 80 norm-4 four-support and 160 norm-8 signed sites of shape \((2,1,1,1,1)\)). This example is not needed for the two-cell lower bound or its perturbation.

## Open perturbation

Let each reference contact direction \(w\) have actual match \(w'\) in the recentered relative coordinates with error at most \(\rho\). For any actual noncontact center \(z\) (meaning not a member of this designated contact list), \(q=2z/\|z\|^2\) has \(\|q\|\le\sqrt2\), and
\[
q\cdot w'\le 1+(\|w'\|^2-2)/\|z\|^2,\qquad
q\cdot w\le1+2\sqrt2\,\rho+\rho^2/2.
\]
For a designated contact match itself and \(x\in P_W\), \(2w'\cdot x/\|w'\|^2\le1+\rho\|x\|\) since \(\|w'\|^2\ge2\). Both nominal protected polytopes lie inside radius 2, so with \(c=1+3\rho+\rho^2/2\) the homothetic copy \(c^{-1}(P_W\cap P_W^\circ)\) is inside the actual cell, by these two bounds. There is no condition on contacts of unlisted points. A common tolerance \(\varepsilon=1/2000\) across the 85 reference sites gives \(\rho\le2\varepsilon\) in both recentered frames, hence \(c\le2006001/2000000\) and \(c^5<10151/10000\). The certified donor core volume is \(>261/125\), so the actual two-cell sum is strictly greater than
\[
\frac{89/45+261/125}{10151/10000}=\frac{365920}{91359}>4.005.
\]

## Scope and sources

The previous exact isolated motif and its contact-clearance lemma are in [the root-star note](../dim5-d5-local-voronoi-20261130/README.md). The new result is the protected-positive donor and the open, coupled two-cell estimate. It does not imply a generic \(\text{defective donor}\Longrightarrow V>2\), which is false even at strict-same-density uniform configurations: [Cohn and Rajagopal, *Variations on Five-Dimensional Sphere Packings*](https://link.springer.com/article/10.1007/s00454-026-00841-x), Sections 2, 4.1 and Theorem 4.3, give non-\(D_5\) transitive \(L_5,Q_5,R_5\) examples, so each of their cells has volume exactly 2. Their Section 4 discusses four-color fiber packings, not unrestricted optimality. The external reference density (construction, not proved optimal unrestricted) is \(\pi^2/(15\sqrt2)=0.4652576\ldots\) and the live in-house unrestricted upper row remains \(<0.509953498\), `verifications/dim5/refinement_spherical_lens`. No upgrade is claimed. A subsequent general discharge specifically needs either to force a collar-type alternative or to show enough simultaneous positive partner mass across uncollared cases, without overcharging any cell.


### Optional explicit continuation check

For the continuation stated above, all 28 aligned D5 contacts at the donor are present: the 24 signed cross contacts, the anchor, the opposite axial contact (site \(2e_1+2e_2\)), and the other two axial contacts (sites \(2e_1,2e_2\)). The raw donor polytope has \(|a|+|b|\le1\), external caps \(c=1-\max(|a|,|b|)\), and external sum bound \(J\le3/2\). Its circumradius is at most \(\sqrt{5/4}\). For \(A=\max(|a|,|b|)\ge1/2\), its squared norm is bounded by \(A^2+4(1-A)^2\), convex and at most \(5/4\) at the two endpoints. For \(A\le1/2\), use \(J\le5/4+A/2\) and maximize three external squares by filling individual caps. On \([0,3/10]\) the norm majorant is \(2A^2+(1-A)^2+(1/4+3A/2)^2\); on \([3/10,1/2]\) it is \(2A^2+2(1-A)^2+(-3/4+5A/2)^2\). The three endpoint bounds are \(17/16,29/25,5/4\).

Only relative \(D_5\) squared lengths 2 and 4 could therefore cut the raw contact polytope. Every retained norm-2 row was included. For norm 4, axes obey \(|x_i|\le1\). A four-support row with both of the first coordinates splits into two cross pairs, each at most 1; a row with only one of those coordinates has scalar product \(\le A+\min(3/2,3(1-A))\le2\). All noncontact plug displacements have squared norm at least \(26/5>5\); they too are redundant. Thus the raw volume really is the donor's Voronoi volume in that example (not a proxy). Finally \(\sum z_i^2\equiv\sum |z_i|\pmod2\) gives even squared length and even \(\ell^1\) for \(D_5\). At norm squared \(0,2,4,6,8,10\) direct shape inspection or Cauchy-Schwarz leaves exactly the removed types stated above, and at \(S\ge12\) one has \(5S+6\ge8\sqrt{5S}\).

Repository comparator rechecked on live `main`; the unrestricted certificate is `verifications/dim5/refinement_spherical_lens/README.md`. The previous local-isolation distinct result is immutable commit `c8ebf321316d8ca12d1b9a2dc11df76ee06f4e68`.


## Disjoint selection: a donor cannot be spent twice, also at the stated tolerance

The exact and perturbed pair inequalities are useful for discharging because one actual donor cannot serve two distinct anchors of this class. In fact a second competing near anchor need not have a collar; it need only have the 73-site matched plugged-star pattern, with the shared donor designated as one of its 40 root sites.

In coordinates recentered at the first actual donor, designate the 33 known matches to its ideal contact directions. Put \(\rho=1/1000\); all their relative coordinate errors are at most \(\rho\). Every other center \(z\) with \(\sqrt2\le d=\|z\|\le\sqrt2+\rho\) has \(x=q_z/c\in P\), with \(c=1+3\rho+\rho^2/2<1.004\). Since \(\sqrt2<1.415\),
\[
\|x\|^2\ge4/[c^2 d^2]> 197/100.
\]
Write \(A=\max(|a|,|b|)\), \(B=\min(|a|,|b|)\). For \(A\le1/2\) the cube-filling estimate using \(J\le5/4+A/2\) from the uncut calculation above gives \(\|x\|^2\le5/4\), without any need for the diamond constraint. Therefore \(A>1/2\); the elementary bound \(2A^2+3(1-A)^2\) gives \((1-A)(5A-1)<3/100\), first \(A>0.98\), then \(A>0.992\). Each external coordinate is then less than \(0.008\) in absolute value, and \(B^2>1.97-1-3(0.008)^2>(0.984)^2\). Both first coordinates cannot be negative by \(-a-b\le1\). Thus \(x\) is within \(0.023\) of one of the three aligned axial roots \((1,1,0,0,0),(1,-1,0,0,0),(-1,1,0,0,0)\); explicitly the squared error is bounded by \((0.008)^2+(0.016)^2+3(0.008)^2\). As \(z\) and \(x\) lie on the same ray,
\[
\|z-x\|=d-\frac{2}{cd}\le2\rho+\sqrt2(c-1)<0.008.
\]
Hence every additional near contact is within \(0.031\) of one of those three axial roots. At most one distinct actual site can be assigned to each axial root. There are therefore at most \(36\) actual sites within \(\sqrt2+\rho\) of the donor. In particular the same donor cannot also be an anchor with the near root-star geometry, which would require at least \(40\) such centers. At zero tolerance the stronger direct statement is that the only possible further exact tangencies are those three axial sites: if \(A\le1/2\), the same \(5/4\) bound applies, and otherwise \(2A^2+3(1-A)^2<2\) except at \(A=1\), where both first magnitudes must be 1.

Suppose there were a distinct second near plugged anchor, with the donor designated as its root neighbor, and let \(U\) be its relative orientation. Its root star supplies 13 inherited near-contact vectors at the donor, namely the \(U\)-rotates of \(-e_1-e_2,-e_i\pm e_j\) with \(i=1,2,\ j=3,4,5\), with individual relative errors at most \(\rho\). Their ideal Gram entries are integral. At most one of these actual centers is among the first donor's eight plug matches. Indeed distinct first ideal plug directions have inner products in \(\{18/25,-14/25,-46/25\}\), at distance at least \(4/25\) from an integer. The two approximations from ideal to actual have total error at most \(2(2\sqrt2\rho+\rho^2)<0.006\) on the two Gram entries. Therefore at least 12 inherited directions match old integer \(D_5\) roots to error \(<0.031+\rho=0.032\) from their ideal \(U\)-rotates: these are either first designated nonplug contacts or the three new axial possibilities. They are distinct, and their two ideal Gram matrices have integral entries differing by \(<2\sqrt2(0.032)<1/2\), so their Grams agree exactly.

Any 12 of these 13 inherited ideal directions generate \(D_5\) over \(\mathbb Z\). The differences \(e_j-e_i\) along the bipartite graph \(K_{2,3}\) with at most one missing edge generate \(A_4=\{z\in\mathbb Z^5:\sum z_i=0\}\); some surviving equal-sign root has coordinate sum \(\pm2\). Hence the orthogonal alignment \(T\) given by the exact Gram match carries the second reference \(D_5\) to the first \(D_5\) (containment and equal covolume), and is a signed permutation: the shortest-root halfspace polytope is invariant, and its vertices of length 1 are exactly the signed axes. The inherited frame operator on all thirteen directions is \(\bigl(\begin{smallmatrix}7&1\\1&7\end{smallmatrix}\bigr)\oplus4I_3\). Removing a vector of squared norm 2 leaves least frame eigenvalue at least 2. Taking 12 matched rows gives
\[
\|U-T\|_{\mathrm{op}}\le\sqrt{12/2}\,(0.032)<0.08.
\]
(The Frobenius bound follows by summing squared mapped-vector errors against this lower frame operator.)

The second actual anchor is itself among those 13 inherited contacts and cannot be a first plug match: any first plug direction has a coordinate at distance at least \(1/5\) from integers, but an aligned old root in the second frame would be within \(0.08\sqrt2+2\rho<1/5\) of it. Therefore the actual anchor displacement between the two anchors is within \(0.031+\rho=0.032\) of an old lattice displacement \(w\), the sum of an old contact root and \(e_1+e_2\). The vector \(w\) is nonzero, since actual distinct anchors are separated by at least \(\sqrt2\). By the explicit old contact list and three axial positions, \(w\) has at most three nonzero coordinates, all of magnitude 1 or 2. Because \(T\) permutes all ideal plug signs, choose one plug in each motif whose nearest aligned signs coordinatewise give nominal distance between \(0.4\) and \(\sqrt{27}/5<1.04\). The lower endpoint uses a nonzero coordinate of \(w\); the upper uses at most three nonzero coordinates, each with nearest displacement at most \(0.6\). The errors on their actual difference total less than \(0.032+2\rho+0.08(9/5)=0.178\), accounting once each for anchor displacement, two individual plug matches, and rotation of the second plug. These are then distinct actual centers at distance \(<1.218<\sqrt2\), a contradiction.

Thus choose any one qualifying donor per (exact or near) anchored 85-site witness. All such pairs are mutually disjoint and have total Voronoi volume strictly larger than \(4\), with the same explicit cutoff \(1/2000\), regardless of other centers. This is a discharging theorem on the whole indicated class, not a claim that every deficient 5D cell lies in the class or that unpaired cells have \(V\ge2\).


## A saturated case outside the collar theorem

The extra collar condition cannot be inferred from full plugging, even at this near tolerance. Start with the same exact 73-site plugged star and include \(z'=(101/100)z\) for all \(240\) signed-permutation images \(z\) of \((2,1,1,0,0)\). Each unscaled \(z\) lies in \(D_5\) distinct from every anchor root and is at squared distance at least \(14/5\) from any plug. Moving \(z\) radially outward increases every squared distance from the original 73 sites, since \(\|z\|=\sqrt6\) exceeds the largest norm \(\sqrt{16/5}\) there. The scaled images themselves have mutual distances at least \((101/100)\sqrt2\). A saturated extension exists; each included scaled image permanently excludes all actual centers in the radius-\(1/100\) ball around its old reference \(z\): the scaled image is outside that ball at distance \(\sqrt6/100\) and is within \((1+\sqrt6)/100<\sqrt2\) of every point in the ball.

Consider a hypothetical \(\varepsilon=1/2000\) pair witness with the original anchor as its actual anchor. Its 40 near contacts must be exactly the original roots, since the plugs are beyond \(\sqrt2+1/1000\) and every other allowed center is at radius at least 2 from a fully plugged exact star (as proved in the preceding isolation note). Their pairwise integral ideal Gram matrices agree, being entrywise within \(2\sqrt2/1000\). The matched frame is a signed permutation \(T\) of the original \(D_5\), and its reference orientation \(U\) obeys \(\|U-T\|_{\mathrm{op}}\le\sqrt{40/16}/1000<0.0016\) because the forty-root frame operator is \(16I\). An actual collar site in this witness would then be within \(0.001+0.0016\sqrt6<0.01\) of an aligned signed image of \((2,1,1,0,0)\), which is forbidden by the scaled image. This is an explicit genuine uncovered saturated case, not a claim that any cell there has volume below 2.
