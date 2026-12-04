# Coupled norm-two D4 + A2 banks: stronger 58D and 59D lattice bounds

The 58D/59D lattice and unrestricted rows at main 97fade936dc4a957f0de34cee48b1507881a2ae0 are the orthogonal norm-two dual-bank sections of the 64D MW64 jet-parity lattice Λ at normal determinants 12 and 8. The compact bank below improves both categories again: in 58D the normal determinant is 147/16, giving centre density 2^22/(7√3), exactly +1/7 (14.285714%); in 59D the normal determinant is 7, giving centre density 2^21/√7, a factor √(8/7) (6.904497%). No other row is changed by this refinement.

Use n=u/4 where u is the literal height-32 polynomial point in the standalone companion. Its actual curve equation is replayed. Each of the six transformed polynomials u_g is checked on the curve as well. The companion verifies that every <u_g,x> is divisible by 4 on the integral basis of the odd-index sublattice Λ0=Λ∩span_Z(P0,…,P63), recovered using the twelve exact mod-two jet-and-radical equations on the old literal list. Each u_g is itself an actual integral MW64 point, and I=[Λ:Λ0] is odd, so for x∈Λ the genuine integer <u_g,x> is divisible by 4 because <u_g,I x> is divisible by 4. This certifies literal dual membership without any saturation search. Even on Λ0, the simultaneous integer pairing image is all of Z^6 (exact row index 1). Thus the normal bank and all prefixes are primitive.

The six normal directions are obtained from indices (t scale e, cube rotation k, x shift r) (0,0,0),(0,1,0),(0,0,1),(0,0,236),(4,0,0),(4,1,0). The t scale is θ^(93e) in GF(2)[θ]/(θ^10+θ³+1), and X is multiplied by θ^(341k). For c=r in GF4 the y-coordinate receives c²X+d, where X is after cube rotation and d²+d=c³ is the least-mask root. Chord/gcd heights give the exact normal Gram multiplied by four:
```
 8 -4  0  0  0  0
-4  8  4  4  0  0
 0  4  8  0  2 -2
 0  4  0  8  0  2
 0  0  2  0  8 -4
 0  0 -2  2 -4  8
```
This is D4 with a coupled A2 block whose Schur complement is 7/8 times its ordinary A2 Gram.

A literal height-16 polynomial point Q is also included. Its first two jets vanish and q=0, so it is in Λ. Its difference heights to all six selected points u_g are exactly 48=32+16, hence Q is orthogonal to the entire rank-six bank. It is also orthogonal to the two additional published orthogonal A2 normals from the t→t+1 transform. Thus the same literal Q verifies exact squared-minimum equality 16 in every 58–63D section from both norm-two banks.

Standalone replay: `verify_dual_norm2_coupled.cjs`.
