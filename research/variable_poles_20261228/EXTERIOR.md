# Retaining the sign of the angle error in 5D, 6D and 7D

All three arguments use **unit balls** and unrestricted packing density.
Write $V_n$ for unit ball volume. The exterior fraction is the proportion
of space outside the union of balls of squared radius $R$ about the same
sites. We improve its lower bound for saturated periodic packings.

| Dimension | $R$ | Previous exterior in millionths | New exterior in millionths | Strict density upper bound |
| ---: | ---: | ---: | ---: | ---: |
| 5 | 1.69 | 8 | 8.55 | 0.5041593560254094 |
| 6 | 1.67 | 80 | 81.3 | 0.4001728223184940 |
| 7 | 1.62 | 915 | 925 | 0.3161419217797720 |

We use the flag decomposition, the transition payments and the exterior
integrals of Urban's [5–6D proof][a19], [7D proof][a05] and
[independent audit][audit]. The changes are in the bound at a short
vertex. [exterior.py](exterior.py) computes the resulting costs and
checks the interval covers. Section 5 identifies the external crop inputs.

## 1. Angular charge

Weight complete Voronoi flags by volume in one period. Write $b,c,q$ for
the squared pivot radii at a polygon, edge and vertex and $a_j=2j/(j+1)$.
A short vertex has $q<H<2$. The nearest sites there form a simplex
with internal circumcenter. For the two omitted sites $i,j$ write $g_i,g_j$
for the norms of the barycentric gradients. The turn $\theta$ at the
polygon equals the dihedral angle. Put $z=\cos\theta$.
Use [the direct cosine bound][a19]

$$
 z\le Z(q,b)=\frac{q-b}{4-q-b}.
$$

In 5D and 6D let $F$ sum the squared-distance excesses above four over
the edges of the hinge, the simplex of the remaining $n-1$ sites.
Put $M=\mu+\nu F,\ N=(K-1)(\mu+\eta F)$, with $\eta=\nu$ in 5D and
$\eta=-\mu/8$ in 6D. In 7D take $M=1,\ N=K-1$ and multiply the charge
by $\mu h(b)$ where $h(b)=(1-7(b-a_5))_+$.

The charge uses $\psi=\max(M(\theta-\pi/2),N(2\pi/5-\theta))$.
It is divided by the sum of doubled incidence areas at the corner
and added to the target in millionths. At each short vertex the extra
mean charge is therefore $\sum_{i<j}g_i g_j\sin\theta\,\psi$ with the
additional factor inside the sum in 7D. This follows by the flag volume
identity in [the audit][audit]. For an all-short polygon the turns total
$2\pi$. Sum the first branch for up to four corners and the second for
five or more. At mixed polygons the long incidences cover any deficits
by the same transition rules as before. Thus the overall mean assigned
is at least the target. We need an upper bound on this assignment by
the actual exterior volume, after grouping by vertex.

## 2. A one-sided remainder

Put $k=0.309<\cos(2\pi/5)$, $\gamma=(K-1)\pi/(10K)$ and
$s=\gamma^2/(3(1-\gamma^2))$. On the first branch $N/M\le K-1$
implies $\theta\ge\pi/2-\gamma$. The error in replacing
$\sin\theta(\theta-\pi/2)$ by $-z$ is
$E(z)=z-\sqrt{1-z^2}\arcsin z$. It vanishes at zero and has derivative
$z\arcsin z/\sqrt{1-z^2}\ge0$. For $z\le0$ the replacement is already
an upper bound. On $[0,\gamma]$ the derivative is at most
$z^2/(1-\gamma^2)$, so $E(z)\le sz$. On the second branch integration
of sine gives $\sin\theta(2\pi/5-\theta)\le z-k$. We obtain

$$
 \sin\theta\,\psi\le -Mz+
 \max\{sM,\ M+N-Nk/Z(q,b)\}\,z_+ .
$$

This places the entire error on **positive cosines**. The signed sum
$\sum g_i g_j z$ retains its exact value $D_g/2$ where
$D_g=\sum g_i^2$, even with very unequal barycentric gradients.

For $q\in[x,y]$ let $t=1-q/2$, $t_y=1-y/2$, $t_x=1-x/2$,
$u=(1-(n-1)t_y)/2$. For the barycentric weights $\lambda_i$ and the
inverse matrix $B$ of [the short simplex][a19], the column maximum
argument there gives

$$
 \frac{t B_{ij}}{\lambda_i\lambda_j}
 \le\frac{v-1}{t v(2v-1)},\qquad
 v=\min(\lambda_i,\lambda_j)/t\in[1,u/t_y].
$$

The unconstrained maximum occurs at $1+1/\sqrt2$. Retaining the upper
limit on $v$ gives the valid multipliers

$$
 \rho=\min\left(1,\begin{cases}
 u(2u-t_y)/(u-t_y)&u\le1.7t_y,\\
 5.828t_y&\text{otherwise}.
 \end{cases}\right)
$$

Here $5.828<3+2\sqrt2$. Thus $\rho B_{ij}\le\lambda_i\lambda_j/t$ and
the positive sum is at most $\rho D_g/2+(1-\rho)n/(4(n+1)t_y)$.

## 3. Five and six dimensions

Use the following parameters in [the angular and transfer tests][a19].
Charges, including the long correction $P_L$, are in millionths.

| $n$ | $\mu$ | $\nu$ | $K$ | $H$ | $J$ | $P_L$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 5 | 7.5 | 11.4 | 5.26 | 1.84 | 1.84 | 0 |
| 6 | 55.05 | 14.2 | 3.79 | 1.891 | 1.94 | 211 |

Write $h=n-1$, $b_0=a_{n-2}$, $U(q)=4-4/q$, $b_*=U(U(y))$,
$F_*=h^2(b_*-b_0)$, $r=h^2(y-b_0)$ and $v=2h^2(2-y)$.
Since $b\ge b_0+F/h^2$ and $0\le F\le F_*<r$, the positive coefficient
is bounded by

$$
 \max(sM(F),\Phi(F)),\qquad
 \Phi(F)=M(F)+N(F)-kN(F)(1+v/(r-F)).
$$

The function $\Phi$ is concave since $N(r)>0$. Use the larger endpoint
of a tangent to $\Phi$ on $[0,F_*]$ and $sM(F_*)$ to form a common
upper bound $P_*$. The location of this tangent affects only tightness.

For an edge of excess $d\in[l,r']$ the hinge centroid bound in
[Section 3 of the 5–6D argument][a19] gives

$$
 F\le F_1=F_*-\frac{(l-2h(b_*-b_0))_+^2}{4b_*-4-l}.
$$

For $0<l\le F_*$ and $\Phi'(l)<0$ the code checks the denominators and
takes

$$
 w=\min\left(-\Phi'(l),\frac{P_*-\Phi(l)}l,
                    \frac{P_*-s\mu}{F_1}-s\nu\right)\ge0 .
$$

Use zero otherwise. The first two constraints bound the tangent by
$P_*-wF$ for $F\ge l$. The last bounds the **other branch** $sM(F)$
by the same line. Averaging over edges with weights $d/F$ changes the cap
to $P_*-\sum wd$ for the hinge. At $F=0$ the cap alone suffices.

The edge estimate now uses the full signed trace. For endpoint weight
sum $m$ the graph Laplacian bound of [the same argument][a19] gives

$$
 L(m,d)=\frac{(h-1+m)^2}{hy}-\frac{m(1-m)}{2t_y}
     +\frac{m(m(4-d)/8-t_x)_+}{2t_x(2u-t_y)}
 \le 2\sum_{i<j\ \text{avoiding the edge}}g_i g_j z .
$$

The analogous positive sum is at least $\max(0,L)/2$. On each of 160
edge intervals the code bounds $L/m$ below by $R_*$, using $d=r'$,
the endpoint weight range there, and the [convex minimum calculation][num].
Take $T_*$ the minimum of $\nu R_*+w\max(0,R_*)$. The identity
$\sum dm=4(1-(n+1)t)$ and Section 2 bound the extra mean charge by

$$
 \max_{t'\in\{t_x,t_y\}}[-2T_*(1-(n+1)t')]
 +\frac{P_*(1-\rho)n}{4(n+1)t_y}
 +\max_{D\in\{D_-,D_+\}}\frac{(\rho P_*-\mu)D}{2},
$$

where $D_-=n^2/((n+1)y)$ and
$D_+=(u/(t_y(1/(n+1)+u-t_y))-1/((n+1)t_x))/2$.

**feasible_short** certifies the conditional comparison on every short
interval. It uses the [fourth-radius multiplier][four], the strip integral
and a common nonnegative multiple of
$W_n(q,c)=(\sqrt{q/(q-c)}-n)/(n+1)$, which has nonnegative conditional
mean. The accepted multiplier must meet every inequality over the
partition in $c$. **transitions** uses the harmonic and arcsine payment
bounds, integrated against the strip or triangle minorant. See the
[interval coverage and numerical proofs][num] for these unchanged
inequalities, also for the uniform long tests at $H$ and $J$.

## 4. Seven dimensions

Keep $I=1.855,H=1.878,J=1.98,K=1.85$ and use $\mu=419$.
Write $B=a_5$, $A=a_7$, $z_0=(K-1)k/K$,
$M(q,b)=K(1-z_0/Z(q,b))$ and $M(q)=M(q,B)$. The needed inequality is

$$
 1-h(b)+h(b)\max(s,M(q,b))\le M(q).
$$

It is immediate if $M(q)\ge1$. Otherwise $q<q_1=1.83$, by monotonicity
and the checked endpoint. For the $s$ branch the left side is at most
$s+7(U(U(q))-B)\le s+(112/9)(q-A)$. The latter line lies below $M(q)$
by concavity and the two checked endpoint values. If $M(q,b)>s$ use
[the hinge comparison][hinge]. In detail, for $u=b-B$,

$$
 (1-M(q,b))(q-b)\le 2z_0(2-q)/(1-z_0),\qquad
 7(q_1-B)< K(1-z_0).
$$

The first follows from $M(q,b)>0$ and $K(1-z_0)>1$. Together they give
$7u(1-M(q,b))\le M(q)-M(q,b)$, as required. Negative cosines are
already bounded by $-z$ since $h\le1$.

The extra mean charge is at most

$$
 \frac{7\mu}{16}\left((\rho M(y)-1)\frac7y+
                    \frac{(1-\rho)M(y)}{2-y}\right).
$$

The checker requires $\rho M(y)<1$ when applying the lower trace bound.
It passes this new function and the new constants to the pinned
[7D box routines][boxes]. These check the conditional mean comparisons
on $[A,I]$ and $[I,H]$, the long comparisons on $[H,J]$ and the tail
with transitions. The [two transition payments][a05] depend on the
original function $\psi$ and remain valid with the new multiplier.

## 5. External inputs and the density calculation

For 5D and 6D use the lower bounds on mean crop volume per site from
[the full 5D calculation][five] and [the refined 6D calculation][six],
based on [Kevin Li's certificates][li]. They are respectively above
$10.44063537770182$ and $12.91265262609051$. [crops.py](crops.py)
also checks these roundings using the Li matrix entries and gains of
$5663.5306414621$ and $4360.481278$ millionths.
For a crop lower bound $C_n$ and exterior fraction $p$ the density is
at most $(1-p)V_n/C_n$.

For 7D use [the localized calculation][seven] and
[the full 1358.44 millionths saving][counts] with
[Hesse's assembly][hesse]. Put $R=1.62$ and

$$
 L=10.6613798993+\frac12\binom{2000}3
 (R-1-4/(12-2.355^2))^5+\frac{2435455380809}{125000000000000}.
$$

After period averaging, the density $D$ satisfies

$$
 D\left(R^{7/2}-\frac{L-0.00135844}{V_7}\right)
 +D^2\frac{(4\pi/7)^{7/2}}{V_7^2}\frac{16803837047543}{200000000000000}
 \le1-p .
$$

The verifier encloses the positive root using Arb. Saturating a large
periodic box with a guard strip and passing to the limit gives the same
bounds for the unrestricted supremum. The [external log](crops.log)
records the additional seven sp2 checks. The geometric lemmas and
Hesse's original local and Fourier certificates remain inputs. This
replay does not constitute a formal verification of the full argument.

[a19]: https://github.com/JUrban/sp2/blob/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/sprint/a19/README.md
[a05]: https://github.com/JUrban/sp2/blob/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/sprint/a05/README.md
[audit]: https://github.com/JUrban/sp2/blob/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/sprint/a39/README.md
[num]: https://github.com/JUrban/sp2/blob/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/sprint/a39/numerics.md
[four]: https://github.com/JUrban/sp2/blob/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/sprint/a19/fourth.md
[hinge]: https://github.com/JUrban/sp2/blob/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/sprint/a05/weighted.md
[boxes]: https://github.com/JUrban/sp2/blob/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/sprint/a39/seven.py
[five]: https://github.com/JUrban/sp2/blob/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/sprint/a32/FINAL.md
[six]: https://github.com/JUrban/sp2/blob/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/sprint/a44/d6/refined/README.md
[seven]: https://github.com/JUrban/sp2/blob/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/sprint/a45/d7/LOCALIZED.md
[counts]: https://github.com/JUrban/sp2/blob/fcd7f658e7b1b15bf1811608e59fe8775300dc1a/sprint/a32/local.md
[li]: https://github.com/Felpix-Studios/sphere-packing/tree/7c17998e895690854512d486e44a824a00c4ee59/preprints/D5-D7
[hesse]: https://github.com/janahesse580-star/sphere-packing-7d/blob/cdcbd96729f96af0f2a95ff294624ad380a4825d/paper/assembly.tex
