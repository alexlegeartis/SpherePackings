# Exact check of Kummer’s eight translates in dimension 26

This replays Mario Kummer’s [23 December 2026 preprint](https://doi.org/10.5281/zenodo.25582916) ([PDF](https://zenodo.org/records/25582916/files/Sphere_Packing_26.pdf), Zenodo MD5 **0a73b4e51ec3b1aa2deb5a9bdb239beb**). The matrices and defining equations are Kummer’s. The finite distance check below supplies the details behind the computer algebra calculation in §2.

With NumPy, SymPy and assertions enabled, run `python3 research/kummer26_20261225/verify.py` from the repository root. It proves
$$
  0.578481961128931346848716 < \delta = 2/h
  < 0.578481961128931346848717.
$$
The occupied fraction is $\pi^{13}\delta/13!$, at least **2.697477615603716753412e−4**. The extra digits describe the [same packing listed by Cohn](https://cohn.mit.edu/sphere-packing/). No improvement in dimension 26 is claimed.

## Algebraic parameters

The script takes the first 24 columns of page 2 in the horizontal coordinates as $H$. The function `doubled_coordinates` returns the eight columns of page 3 in binary order, then the last two columns of page 2. Each coordinate is stored as its doubled integer coefficients on $(1,c,d,z,A,B,h)$.

Put $b=hB$. Substituting the paper’s expressions into two contact conditions gives
$$
 f=A^2+8z^2-16z+8d^2=0,\qquad
 g=b^2-12 h^2(d-d^2)=0.
$$
Their two resultants reproduce both printed polynomials. The linear subresultant expresses $c$ as a rational function of $d$. The checker isolates the first positive root for $d$, verifies both equations there by polynomial remainders and checks that all denominators are coprime to the defining polynomial. Thus $c$ is a root of the other resultant. Rational interval arithmetic and a real-root count identify it as the first positive one. Only $B,h$ involve square roots, which cancel from squared distances.

## All translates

The two tail coordinates of the final period generators are $(4,0)$ and $(-4,2h)$. The eight representatives have tails $(-2i+(k-j)A,ih-(j+k)B)$ for binary $i,j,k$. For any difference plus integer multiples $s,t$ of the two generators, $|t|\ge2$ forces the final coordinate to have magnitude at least $3h-2B>\sqrt{32}$. Otherwise $|s|\ge4$ forces the penultimate magnitude to be at least $16-4-2-2A>\sqrt{32}$. This leaves 28 unordered pairs and one common within-translate case with $|s|\le3$, $|t|\le1$.

The lattice $H\mathbb Z^{24}$ contains $4D_{24}$ by an integral change of basis checked in the script. Its covolume is $2^{38}$, so it has $2^{49-38}=2048$ classes modulo $4D_{24}$. Adding columns and reducing modulo 8 gives that many representatives distinct even modulo 4. For each representative, round the horizontal offset to multiples of 4. If the sum of the rounded coefficients is odd, changing a coordinate with the largest absolute residual to its next nearest multiple restores even parity at minimum cost. Indeed the separate penalties are nonnegative and at least one odd change is needed. The sole omitted origin in the within-translate case is replaced by the nonzero minimum of $4D_{24}$, namely 32 in squared length.

On a grid of denominator $D=2\cdot10^7$ each coordinate error is at most $50/D$, checked from the integer coefficients. A tail coordinate of grid magnitude above 6 is safe. The computed distance to any remaining class differs from the exact one by at most $50\sqrt{26}/D$. Thus any squared distance at most 32 has grid square at most $32+4000/D$. For these cases grid ties that could affect rounding or parity repair are verified symbolically. Of 301,056 class checks, the possible contacts give just seven quadratic forms. Substitution and polynomial division prove all seven equal 32.

The period covolume is $2^{38}\cdot4\cdot 2h=2^{41}h$. With eight centers and radius $\sqrt8$, this gives $8(\sqrt8)^{26}/(2^{41}h)=2/h$. The centers include zero and fail closure under doubling. Twice the second center has last coordinate $-2B$, forcing the fourth representative and no final generator. Its penultimate discrepancy is $2A$, which is not a multiple of four.

## Deformation test

A numerical linearization allowed the seven independent shifts and the two final period generators to move, keeping the horizontal lattice fixed. It found no first-order decrease of period area. Allowing a common horizontal displacement and opposite slips in the middle two colors of each four-color layer also gave no denser configuration. These are search observations and give no optimality theorem.
