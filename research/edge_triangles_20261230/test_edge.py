"""Small algebraic identities and rejection tests independent of the optimizer."""

import json
import unittest
from copy import deepcopy

from flint import fmpq as Q
from flint import fmpq_mat as Matrix

import control
import edge


def read(key):
    return json.loads((edge.HERE / key).read_bytes())


class EdgeTests(unittest.TestCase):
    def test_sphere(self):
        # A regular simplex gives equality in this degree-one bound.
        self.assertEqual(edge.count(4, Q(2, 5), 0, [1]), 5)
        with self.assertRaises(AssertionError):
            edge.count(4, Q(3, 5), 0, [1])

    def test_layer_bound(self):
        for p, a, k in [(3, 0, 0), (3, 12, 0), (4, 0, 8), (2, 1, 3)]:
            w = edge.layers(p, a, k, 19)
            for i in range(31):
                for j in range(31):
                    r, s = Q(i, 30), Q(j, 30)
                    u = 1 - (r + s) / 2
                    f = (r * s) ** p * u**a * (r - s) ** (2 * k)
                    self.assertLessEqual(f, w[int(u * 19)])

    def test_cyclic_charge(self):
        # Compare with the raw cyclic sum evaluated independently at rational sides.
        n = 7
        R = Q(7, 5)
        powers = [3, 5]
        for degree in (4, 5):
            blocks = [Matrix([[20, 1], [1, 22]])] + [
                Matrix([[Q(1, j), 0], [0, 1]]) for j in range(1, degree + 1)
            ]
            coeff = edge.harmonic.angular(n, blocks, False)
            b = edge.prices(
                [[0, 2, 2, 1, 0, "0", "7/13"], [3, 0, 1, 2, 2, "2/7", "11/5"]]
            )
            old, new = edge.adjusted(n, R, powers, blocks, coeff, b)
            for x, y, z in [
                (Q(1), Q(1), Q(1)),
                (Q(1), Q(3, 4), Q(5, 6)),
                (Q(2, 3), Q(1, 3), Q(1, 2)),
            ]:

                def value(poly, x=x, y=y, z=z):
                    return sum(
                        Q(t) * x ** int(i) * y ** int(j) * z ** int(k)
                        for (i, j, k), t in poly.to_dict().items()
                    )

                r = [x, x * y, x * y * z]
                sides = [R - (R - 1) * v for v in r]
                total = edge.positive_triangle(n, R, powers, blocks, sides)
                allowance = Q(0)
                for i in range(3):
                    v, w, h = r[i:] + r[:i]
                    allowance += (v * w) ** powers[0] * sum(
                        poly(h) * (1 - (v + w) / 2) ** a * (v - w) ** (2 * k)
                        for (a, k), poly in b.items()
                    )
                self.assertLess(value(old), 0)
                self.assertEqual(
                    value(new) * total,
                    value(old)
                    * edge.lcm(*(int(f.denom()) * 2**a for (a, k), f in b.items()))
                    * (total - allowance),
                )

    def test_reject_bad_data(self):
        data = read("main/relaxed/n51.json")
        k = data["plane"]
        with self.assertRaises(AssertionError):
            edge.prices([[0, 0, 1, 2, 1, "1/2", "7"]])
        bad = deepcopy(data["profile"])
        bad["caps"][0][2] = "1/1000000000000000"
        with self.assertRaises(AssertionError):
            edge.envelope(51, Q(k["radius"]), k["powers"][0], bad)
        bad = read("dual/n51.json")
        bad["nodes"][0] = [0, "0"]
        prior = json.loads((edge.PREVIOUS / "general/n51.json").read_bytes())
        with self.assertRaises(AssertionError):
            control.dual([read("main/control/n51.json")], prior, bad)


if __name__ == "__main__":
    unittest.main()
