"""Small independent checks for parity, taper factors and the sign verifier."""
from math import isqrt
from pathlib import Path
import sys
import unittest

from flint import fmpq as Q, fmpq_mat as Matrix, fmpz_mpoly_ctx
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "natural_upper_20261230"))
import harmonic as h


class TestSigns(unittest.TestCase):
    def test_controls(self):
        x, y, z = fmpz_mpoly_ctx.get(("x", "y", "z")).gens()
        p = (3*x-1)**2 + (3*y-1)**2 + (2*z-1)**2
        # A nonnegative polynomial can have negative initial control values.
        self.assertLess(h.controls(p).min(), 0)
        self.assertGreater(h.signs(10**36*(p*50+1), "example"), 1)
        with self.assertRaises(ValueError):
            h.signs(10**36*(p*50-1), "example")

    def test_rounding(self):
        # The half average is rounded towards minus infinity, including at the
        # largest magnitudes used by the fixed precision pass.
        for dtype in (object, np.int64):
            data = np.array([-(2**59), 2**59-1], dtype=dtype).reshape((1, 2, 1))
            left, right = h.halves(data, 1)
            self.assertEqual(left[0, 1, 0], -1)
            self.assertEqual(right[0, 0, 0], -1)

    def test_angular(self):
        # Evaluate the normalized Gegenbauer recurrence directly at the
        # actual dot product, without constructing monomial coefficients.
        n = 49
        R = Q(11, 8)
        powers = [4, 6, 9]
        for lattice, count in [(False, 6), (False, 7), (True, 4)]:
            blocks = [Matrix([[5+j, 1, -2], [1, 6, j], [-2, j, 11]]) for j in range(count)]
            coeff = h.angular(n, blocks, lattice)
            step = 1+int(lattice)
            degree = step*(count-1)

            def kernel(v, w, dot):
                # scale degree j by (sqrt(v w))^j in the recurrence
                poly = [Q(1), dot]
                for j in range(1, degree):
                    poly.append(((2*j+n-2)*dot*poly[-1]-j*v*w*poly[-2])/(j+n-2))

                def row(s):
                    return Matrix([[((R-s)/(R-1))**i for i in powers]])

                result = Q(0)
                for i, block in enumerate(blocks):
                    j = i*step
                    harmonic = poly[j] / (v*w)**(j//2)
                    result += (row(v)*block*row(w).transpose())[0, 0]*harmonic
                return result

            for mode in ("triangle", "positive", "negative"):
                if lattice and mode == "negative":
                    continue
                P = h.inequality(R, powers, coeff, mode, lattice)
                scale = None
                for x, y, z in [(Q(1), Q(1), Q(1)), (Q(2, 3), Q(3, 5), Q(3, 4)),
                                (Q(1, 4), Q(2, 3), Q(1, 6))]:
                    v = R-(R-1)*x
                    w = R-(R-1)*x*y
                    if mode == "triangle":
                        u = R-(R-1)*x*y*z
                        total = sum(kernel(a, b, (a+b-c)/2)
                                    for a, b, c in [(v, w, u), (v, u, w), (w, u, v)])
                        den = 4*v*w*u
                    elif mode == "positive":
                        total = kernel(v, w, (v+w-R)*z/2)
                        den = 4*v*w
                    else:
                        d = 10**7
                        u = Q(isqrt(11*d*d//8)+1, d)
                        a, b = 1+(u-1)*x, 1+(u-1)*y
                        v, w = a*a, b*b
                        total = kernel(v, w, -z*a*b)
                        den = Q(1)
                    taper = ((R-v)*(R-w)/(R-1)**2)**powers[0]
                    target = -total*den**(degree//2)/taper
                    actual = sum(Q(t)*x**int(i)*y**int(j)*z**int(k)
                                 for (i, j, k), t in P.to_dict().items())
                    if scale is None:
                        scale = actual/target
                        self.assertGreater(scale, 0)
                    self.assertEqual(actual, scale*target)


if __name__ == "__main__":
    unittest.main()
