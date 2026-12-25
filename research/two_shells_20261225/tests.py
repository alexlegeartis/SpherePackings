"""Small regression and rejection tests for the two-shell verification."""

import json
import unittest
from verify import HERE, Q, base, cross, evaluate


class Tests(unittest.TestCase):
    def setUp(self):
        self.r = json.loads((HERE / "certificates" / "d29.json").read_text())
        self.c = list(map(Q, self.r["gegenbauer"]))
        self.k = Q(self.r["k"])
        self.w = list(map(Q, self.r["w"]))

    def test_split_at_contact(self):
        self.r["split"] = 0
        with self.assertRaises(AssertionError):
            evaluate(self.r, 29)

    def test_psd(self):
        # A single bad harmonic is enough to invalidate the proposed Gram data.
        self.w[2] = self.k + Q(1, 10**20)
        with self.assertRaises(AssertionError):
            cross(29, self.c, self.w, self.k)

    def test_sign(self):
        # Negating all cross terms preserves PSD but violates the angular sign.
        with self.assertRaises(AssertionError):
            cross(29, self.c, [-v for v in self.w], self.k)

    def test_cyclic(self):
        # Keeping this cross polynomial while enlarging the long diagonal
        # preserves the harmonic PSD tests but breaks mixed triangles.
        self.r["k"] = "100"
        with self.assertRaises(AssertionError):
            evaluate(self.r, 29)

    def test_count(self):
        self.r["count_cost"] = "1/100"
        with self.assertRaises(AssertionError):
            evaluate(self.r, 29)

    def test_pair(self):
        A = base.Poly([1])

        def cap(x):
            return x * 0, x * 0

        with self.assertRaises(AssertionError):
            base.pair(A, Q(1), Q(1), cap, Q(1), Q(2))


if __name__ == "__main__":
    unittest.main()
