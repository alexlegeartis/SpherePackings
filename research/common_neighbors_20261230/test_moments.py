"""Small independent checks on the proof identities, conventions and rejection paths."""

import unittest
from itertools import product
from math import isqrt

from flint import fmpq as Q

import certificate as cert
import limit
import moments as m
from replay import HERE, data, source


def example():
    return data(HERE / "lattice/trial/n71.json")


class Tests(unittest.TestCase):
    def test_spectral_and_rounding(self):
        tab = example()["profile"]["tab"]
        for idx in [280, 300, 355, 418]:
            h = Q(idx, 400)
            entry = m.spectral(71, h, *tab[str(idx)])
            self.assertEqual(int(entry[0].floor()), m.edge.count(72, h, *tab[str(idx)]))
            for tetra in [False, True]:
                B, C, M = m.coefficients(entry, 8, tetra)
                vals, cost = m.row(entry, idx, 8, tetra, 152)
                self.assertGreaterEqual(Q(cost, m.J0), M)
                for i, u in enumerate(vals):
                    x = Q(i, idx)
                    delta = Q(u, m.S) - 1 - C * x
                    self.assertTrue(delta <= 0 or delta**2 <= B**2 * x)
        with self.assertRaises(AssertionError):
            m.spectral(71, Q(3, 4), 0, [1])

    def test_variance(self):
        tab = example()["profile"]["tab"]
        for idx in [280, 300, 400]:
            M, alpha, k, gamma = m.spectral(71, Q(idx, 400), *tab[str(idx)])
            A = int(alpha.floor())
            b = isqrt(71)
            B, C, D = m.coefficients((M, alpha, k, gamma), b, True)
            theta = min(Q(1), gamma / (A + b * b) * min(Q(1), 2 * (1 + b) / (2 + k)))
            for i, j in product(range(13), repeat=2):
                x, y = Q(i, 12), Q(j, 12)
                L = (1 + b * x) * (1 + b * y) * A / (A + b * b)
                delta = (x - y) ** 2 / 2
                self.assertGreaterEqual(
                    gamma * delta / (1 + k * delta), theta * A * delta / L
                )
                self.assertEqual(
                    1 + A * x * y, L + (A * x - b) * (A * y - b) / (A + b * b)
                )
                self.assertEqual(
                    (1 + B * x + C * x * x) * M / D,
                    (A * (1 + b * x) ** 2 + theta * (A * x - b) ** 2) / (A + b * b),
                )

    def test_cover(self):
        # Exhaust the feasible integer populations of three layers for small costs.
        S = m.S
        rows = [([S], 5), ([S, 3 * S // 2], 7), ([S, 5 * S // 4, 9 * S // 4], 11)]
        for weights in [[7, 6, 2], [9, 0, 7], [30, 1, 1], [0, 2, 2]]:
            cap = m.cover(rows, weights)
            for x, y, z in product(range(12), repeat=3):
                if x <= 5 and 3 * x + 2 * y <= 14 and 9 * x + 5 * y + 4 * z <= 44:
                    self.assertLessEqual(
                        sum(a * b for a, b in zip(weights, [x, y, z])), cap
                    )

    def test_lattice_completion(self):
        # A2 in integer coordinates, min squared length 1. Six neighbors give three lines.
        def norm(i, j):
            return i * i + i * j + j * j

        def opposite(x):
            return (-x[0], -x[1])

        def line(x):
            return max(x, opposite(x))

        def sub(x, y):
            return (x[0] - y[0], x[1] - y[1])

        shell = {x for x in product(range(-2, 3), repeat=2) if norm(*x) == 1}
        lines = set(map(line, shell))
        self.assertEqual(len(lines), 3)
        for t in lines:
            common = {x for x in shell if sub(t, x) in shell}
            self.assertEqual(len(common), 2)
            for x in common:
                self.assertEqual({x, sub(t, x)}, common)
                self.assertEqual({line(x), line(sub(t, x)), t}, lines)
        # Compare the direct even expansion to the expansion padded with zero odd blocks.
        rec = example()
        _, _, full = cert.matrices(rec, True)
        _, _, short = cert.matrices(rec, False)
        self.assertEqual(
            m.edge.harmonic.angular(71, short, True),
            m.edge.harmonic.angular(71, full, False),
        )

    def test_refuse_tampering(self):
        rec = example()
        geom = cert.matrices(rec, True)
        rec["profile"]["caps"][0][2] = "1/1000000"
        with self.assertRaises(AssertionError):
            cert.surcharge(71, rec, geom, 2)
        rec = example()
        rec["plane"]["A"][0][0][0] = "-1"
        with self.assertRaises(AssertionError):
            cert.matrices(rec, True)
        rec, _ = source(73)
        bad = data(HERE / "dual/moment/n73.json")
        bad["nodes"][0] = [0, "0"]
        with self.assertRaises(AssertionError):
            limit.system(73, Q(rec["s0"]), bad["nodes"], Q(bad["floor"]))
        bad = data(HERE / "dual/moment/n73.json")
        bad["floor"] = str(Q(bad["floor"]) * 2)
        geom = cert.matrices(rec, False)
        prof = rec["profile"]
        prof["caps"] = m.bounds(73, geom[0], geom[1][0], prof, 1)
        extra = cert.surcharge(73, rec, geom, 1)
        with self.assertRaises(AssertionError):
            limit.dual(73, Q(rec["s0"]), bad, geom, extra)


if __name__ == "__main__":
    unittest.main()
