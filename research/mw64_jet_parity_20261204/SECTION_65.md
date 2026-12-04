# A denser 65D lattice: primitive section of the MW64 fine-tag tilt

This lattice has squared minimum **16** and center density **\(2^{26}\,7/\sqrt{47}\)**, a factor \(7/\sqrt{47}\) above the preceding [65D lattice](LAYERS_65_66.md#65d), or **2.105494%**. The [unrestricted 65D packing](LAYERS_65_66.md#65d) has center density \(2^{26}\sqrt{2}\), which is still higher. This is a lower bound, not a claim of lattice optimality.

In the [certified 66D graph lattice](TILT_66.md), keep the horizontal lattice \(\Lambda\) and restrict the two vertical coordinates \((i,j)\) to \(j=0\). The coefficient map to \(j\) is onto \(\mathbb Z\), so this is a primitive rank-65 section, not a projection. In the notation of the parent proof its points are
\[
  \left(X+i(w+U_0/14),\ \frac{2\sqrt{47}}7\,i\right),\qquad X\in\Lambda,\quad i\in\mathbb Z.
\]
Every nonzero point is still at squared distance at least 16 from the origin. A shortest horizontal vector of \(\Lambda\) is retained, so equality holds.

The vertical Gram entry is \(188/49\). The triangular basis therefore gives squared covolume \(2^{76}(188/49)=47\cdot2^{78}/49\). Using radius 2 gives the center density above. With the unit-ball volume \(2^{33}\pi^{32}/65!!\), the occupied density is strictly between **6.53756674459306678361e-13** and **6.53756674459306678362e-13**.

The adjacent checker runs with Node.js. It pins the parent verifier byte for byte, replays its exact certificate, checks the section determinant independently via the primitive dual normal, and verifies the density interval with rational bounds on \(\pi\).
