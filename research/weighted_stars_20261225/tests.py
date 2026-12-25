"""Regression tests for normalizations and the link between the two kernels."""

import unittest
from math import comb

from flint import fmpq as Q

import moments
import verify as v


class TestStars(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        r = v.old.read(v.HERE / "proofs" / "d44.json")
        cls.item = r["items"][0]
        cls.source = v.old.read(v.cap_path(44, cls.item["file"]))
        k = v.old.kernel(44)
        cls.R, cls.F, c = [
            list(map(Q, k[key])) for key in ("knots", "phi", "gegenbauer")
        ]
        cls.B, cls.C, cls.j = sum(c), Q(r["C"]), k["split"]
        v.ctx.prec = 320
        cls.P = v.base.angular(44, c)

    def allowance(self, **change):
        return moments.allowance(
            self.source, {**self.item, **change}, 44, self.P, self.R[-1]
        )

    def test_bases(self):
        for n in (12, 37, 44):
            p = moments.basis(n, 9, True)
            y = moments.basis(n, 9, False)
            for i in range(10):
                self.assertEqual(p[i](1), 1)
                self.assertEqual(p[i] * comb(n - 3 + i, i), y[i])

    def test_order_and_budget(self):
        t, outer, inner, loss = self.allowance()
        self.assertGreater(inner, outer)
        self.assertGreater(loss, 0)
        one = (t, outer, inner, loss, Q(self.item["cost"]))
        args = self.B, self.C, self.R, self.F, self.j
        share = v.budget(*args, [one])
        self.assertTrue(0 < share < 1)
        with self.assertRaises(AssertionError):
            v.budget(*args, [one] * 1000)

    def test_unpaid_angles(self):
        with self.assertRaises(AssertionError):
            self.allowance(credit="0")

    def test_negative_coefficients(self):
        with self.assertRaises(AssertionError):
            self.allowance(beta="-1")
        with self.assertRaises(AssertionError):
            self.allowance(a=["-1", *self.item["a"][1:]])


if __name__ == "__main__":
    unittest.main()
