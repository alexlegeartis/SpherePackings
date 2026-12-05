# Stronger MW64 lattice packings in dimensions 65 and 66

Both lattices have exact squared minimum 16. The gain is over the preceding
**lattice** row in each dimension. The denser unrestricted periodic packings
in the two dimensions are unchanged.

| Dimension | Exact center density | Occupied density, rounded down | Gain over the preceding lattice |
|---:|---:|---:|---:|
| 65 | \(2^{27}\sqrt{2/7}\) | \(6.84483523057015506354\times10^{-13}\) | \(\sqrt{376/343}-1\), about 4.70% |
| 66 | \(2^{30}/(7\sqrt3)\) | \(2.59717560235044043295\times10^{-13}\) | \(33/343\), about 9.62% |

These are best in the repository's lattice table against the named
comparators, not claims of mathematical optimality or exhaustive priority.

## Construction

Use the [MW64 jet-parity lattice](../mw64_jet_parity_20261204/README.md)
\(\Lambda\) of covolume \(2^{38}\), inside \(K=\ker F\) of the narrow
Mordell–Weil lattice \(M\) on \(y^2+y=x^3+t^{33}\) over
\(\mathbb F_{1024}\). Here \(F=z_1^4+155z_0\) in the published field
encoding. The quadratic form \(q(X)=\|X\|^2/2\bmod 2\) is anisotropic on the
two-dimensional quotient \(K/\Lambda\). In particular, squared lengths
in a nonzero fine class are 14, 18, 22, and so on, never 16.

Use the same literal \(v,w=Jv\) and \(U_0\) as in the
[previous fine-tag tilt](../mw64_jet_parity_20261204/TILT_66.md).
The two fine classes of \(v,w\) form a basis of \(K/\Lambda\). The vectors
\(n_1=U_0/4\) and \(n_2=Jn_1\) are in \(\Lambda^*\) with Gram
\[
 A=\begin{pmatrix}2&-1\\-1&2\end{pmatrix},
 \qquad
 (\langle n_i,(v,w)_j\rangle)_{i,j}
 =\begin{pmatrix}-1&1/2\\1/2&-1\end{pmatrix}.
\]
All these data are recomputed by the verifier from the pinned parent.

For \(z=(i,j)\in\mathbb Z^2\), place the full horizontal fiber
\[
 \Lambda+iv+jw+\tfrac12(i n_1+j n_2)
\]
above the vertical point of integral coordinates \(z\) in a basis of
Gram \((7/4)A\). This is one lattice, since the horizontal shift is
additive, and the formula with the parent's literal curve points
specifies the lattice without a floating-point choice. Restricting to
\(j=0\) gives the primitive 65D sublattice.

## The height-14 pairing certificate

The useful new fact is that for **every** \(X\in K\) of squared norm 14,
\[
 \langle U_0/4,X\rangle\in\mathbb Z
 \quad\Longrightarrow\quad
 |\langle U_0/4,X\rangle|\le2.
\]
The replay includes the complete finite enumeration below. It finds
absolute numerators \(0,2,4,6,8,10\) before dividing by 4, with frequencies
\(87{,}024,265{,}744,57{,}856,26{,}952,1{,}552,168\), respectively.
The nonintegral value \(10/4\) is not used in the distance proof.

A height-14 point in the narrow group either has an \(x\)-pole of order
14 at infinity, or has order 12 there and one double pole at a finite
field point. The first case has \(z_0=0\), \(z_1\ne0\) and so is not in
\(K\). Move the single finite pole to zero by \(t\mapsto t+\beta\).
The compensating change of \(y\) has degree at most 16 and does not
change either jet. Explicitly it adds
\(C+\sum_{j=0}^4(\beta^{32}t)^{2^j}\), with \(C^2+C=\beta^{33}\).
Solutions exist because \(\beta^{33}\in\mathbb F_{32}\) has zero absolute
trace in \(\mathbb F_{1024}\). The replay verifies the polynomial identity
for every \(\beta\).

At pole zero the coefficient of \(t^{-1}\) in \(x\) vanishes, by
comparing the coefficient of \(t^{-5}\) in the original equation.
Write \(x=A_0^2+B\) with \(A_0=\sum_{i=-1}^6 a_it^i\) Laurent and \(B\)
odd polynomial. For clarity \(A_0\) is unrelated to the vertical Gram
\(A\). Modulo Artin–Schreier terms, the right side is
\[
 A_0^3+A_0B+A_0^4B+B^3+t^{33}.
\]
This follows by replacing \(A_0^6\) by \(A_0^3\) and \(A_0^2B^2\) by
\(A_0B\). If the degree of \(B\) is 11, the highest odd term is at
degree 35. If it is at most 7, the term at 33 survives. Thus the degree
is 9. Write \(l=a_6\), \(c=a_5\). The CM rotations and the 11th-root
scalings of \(t\) preserve the zero jet tag and multiply \(l\) by all
33rd roots of unity. Hence the 31 powers of the primitive field
generator used in the replay suffice. The jet condition fixes
\(c^4=155 l^7\). The equations at degrees 33, 31, 29, 27, 25 and 21 give
\[
 b_9=l^{-4},\quad b_7=0,\quad b_5=c^4l^{-8},\quad b_3=l^{-16},
 \quad b_1=(c^4b_5+a_4^4b_9)l^{-4},
 \quad a_3=c^3l^{-2}+l^{-5}.
\]
The degree \(-3\) gives \(a_{-1}^3+a_{-1}^4b_1=0\), so
\(a_{-1}=1/b_1\), with no solution if \(b_1=0\).
For each of the 1,024 choices of \(a_4\), the degree 17 fixes \(a_2\)
linearly in \(a_2^4\). The degree 13 fixes \(a_1\) by an equation in
\((a_1/l^2)^4+(a_1/l^2)\), and the reduced degree 9 fixes \(a_0\)
by one in \(a_0^4+a_0\). The replay tests every root of these equations
and all odd reduced coefficients and the constant trace. It then
recovers a literal rational point and substitutes it into the original
curve equation.

There are 208 unsigned representatives and 6,864 distinct \(x\)
coordinates after restoring the 33 scalings. For the pairing, transport
the normal instead of the point so the pole is always zero. The 1,024
translated normals have 64 distinct \(x\) coordinates and the replay
checks that the duplicates differ only by sign. There are thus 439,296
exact chord-height checks. Only absolute pairings matter. CM preserves
\(K\) and the height, and \(I+J+J^2=0\), so the same integral pairing
bound holds for the six signed roots \(n_1,n_2,n_1+n_2\) and their
negatives.

## Minimum, covolume, and comparison

Set \(Q=zAz^{\mathsf T}\), \(n(z)=i n_1+j n_2\), and take
\(X\in\Lambda+iv+jw\). The squared length of the full vector is
\[
 h+2Q+\langle X,n(z)\rangle,\qquad h=\|X\|^2.
\]
The \(Q/4\) contributed by the horizontal tilt completes the
\(7Q/4\) from the vertical Gram.

- For \(z=0\) this is the parent lattice, which attains squared minimum
  16.
- For \(Q=2\), the mixed Gram makes \(\langle X,n(z)\rangle\) integral
  because \(\langle iv+jw,n(z)\rangle=-1\). If \(h=14\) the new
  pairing bound gives \(14+4-2=16\). Otherwise \(h\ge18\), and Cauchy
  gives \(h+4-\sqrt{2h}\ge16\) because
  \((h-12)^2-2h=(h-18)(h-8)\).
- For \(Q=6\) the fine class is nonzero and \(h\ge14\).
  The lower bound \(h+12-\sqrt{6h}\) exceeds 16, since
  \((h-4)^2-6h=h(h-14)+16>0\).
- For \(Q=8\) both coefficients are even, giving \(X\in\Lambda\).
  The shift \(n(z)/2\) has squared length 2, so the closest
  lattice point to it is zero by the minimum length 4. The total is
  at least \(2+14=16\).
- All larger \(Q\) are at least 10 and the vertical square alone
  is greater than 16.

The 66D Gram determinant is \(2^{76}\cdot 3(7/4)^2\); the
65D section has determinant \(2^{76}\cdot 7/2\). The parent shortest
vector survives in both. The exact predecessors are the
[65D section](../mw64_jet_parity_20261204/SECTION_65.md) and
[66D tilt](../mw64_jet_parity_20261204/TILT_66.md) at the opening
2c69998 snapshot. The checker verifies the exact squared-density
comparisons, including the strict inequalities against the stronger
[unrestricted periodic rows](../mw64_jet_parity_20261204/LAYERS_65_66.md).
The derived historical lattice comparators are from
[Nebe's 72D lattice](https://arxiv.org/abs/1008.2862).

Run the replay with Node.js 18 or newer, from the repository root.
It uses only the standard library, pins the previous verifier by Git
blob ID, and encloses occupied density using rational bounds on \(\pi\).

    node research/mw64_height14_tilt_20261205/verify.cjs

[Exact replay output](results.json).
