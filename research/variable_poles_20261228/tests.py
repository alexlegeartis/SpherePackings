"""Small exact regression tests for the new parts of the certificates."""

import json
import unittest

import verify as v
from flint import fmpq as Q
from flint import fmpq_poly as Poly
from variable_poles_20261228 import control, exterior, triangles


def load(n):
    return json.loads((v.HERE / "proofs" / f"d{n}.json").read_bytes())


class Tests(unittest.TestCase):
    def test_triangle_identity(self):
        # Evaluate the unexpanded expression, using actual lengths, without
        # any polynomial transformation or common-denominator simplifications.
        p = Poly([2, Q(3, 5), -1])
        f = Poly([1, 0, Q(2, 7), -3])
        z = Poly([Q(5, 11), 0, 3])
        for k in (0, 1, 4):
            for d in (3, 6):
                poly, den = triangles.expansion(p, f, k, d, z)
                for u, vv in [(Q(1), Q(1)), (Q(1), Q(12, 11)), (Q(13, 12), Q(11, 10))]:
                    sides = [Q(1), u, vv]
                    total = Q(0)
                    for i in range(3):
                        a, b, c = sides[i:] + sides[:i]
                        t = (b * b + c * c - a * a) / (2 * b * c)
                        r, s = 1 - b ** (-2 * k), 1 - c ** (-2 * k)
                        total += a ** (2 * k) * (
                            p(t) - (r + s) * f(t) / 2 + r * s * z(t)
                        )
                    val = sum(
                        Q(x) * u**i * vv**j for (i, j), x in poly.to_dict().items()
                    )
                    self.assertEqual(
                        val, den * 2 * (u * vv) ** (2 * k) * (2 * u * vv) ** d * total
                    )

    def test_bernstein_signs(self):
        for split in (False, True):
            for k in (0, 3):
                triangles.certify(Poly([-1]), Poly([]), k, Q(11, 10), split)
                with self.assertRaises(AssertionError):
                    triangles.certify(Poly([1]), Poly([]), k, Q(11, 10), split)

    def test_variable_diagonal(self):
        star = next(s for s in load(9)["stars"] if "square" in s)
        h = v.gram_input(9, star)
        N, H, L, _, _, Z = v.pole(h, star)
        b, _, G, _ = v.moments.radial_diagonal(h)
        M = Q(star["mass"])
        A = 1 + sum(map(Q, star["a"]))
        S = list(map(Q, star["slope"]))
        for q in (Q(1), Q(9, 10), Q(1, 2), Q(0)):
            r = 1 - q
            x = [q * Q(a) + r * Q(c) for a, c in zip(star["root"], star["zero"])]
            norm = x[0] ** 2 / b + v.dot(x[1:], [v.dot(g, x[1:]) for g in G])
            diag = norm / Q(star["beta"]) + q * (A - 2 * r * sum(S) + r * r * Z(1))
            self.assertEqual(
                2 * M * (1 - r * S[0]) - diag, 2 * M - N + r * (H + r * (r * Z(1) - L))
            )

    def test_invalid_harmonic_matrix(self):
        star = next(s for s in load(10)["stars"] if "square" in s)
        h = v.gram_input(10, star)
        star["square"][0] = "0"
        star["slope"][0] = "1/1000000"
        with self.assertRaises(AssertionError):
            v.pole(h, star)

    def test_gram_digest(self):
        star = load(26)["stars"][0]
        star["sha256"] = "0" * 64
        with self.assertRaises(AssertionError):
            v.gram_input(26, star)

    def test_dual_tail_and_control(self):
        self.assertEqual(control.tail(26, Q(0), 1), Q(1, 25))
        self.assertEqual(control.tail(26, Q(1), 54), 1)
        v.control26(load(26))

    def test_inverse_factor(self):
        t = Q(1, 8)
        for u in (t * Q(7, 5), t * Q(17, 10), 2 * t):
            rho = exterior.inverse_factor(t, u)
            for i in range(101):
                w = 1 + (u / t - 1) * i / 100
                self.assertLessEqual(rho * (w - 1), t * w * (2 * w - 1))

    def test_strict_comparison(self):
        row = v.shells.read(v.HERE / "results.json")[0]
        row["upper"] = row["urban"]
        with self.assertRaises(AssertionError):
            v.compare(row)


if __name__ == "__main__":
    unittest.main()
