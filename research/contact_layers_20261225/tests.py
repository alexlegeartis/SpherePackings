"""Small regression and integrity checks. Run verify.py for the full proof."""

from hashlib import sha256
import unittest
from verify import (
    cap_directory,
    HERE,
    Q,
    proof,
    independent,
    negative,
    kernel,
    read,
    references,
    radial,
    rational,
)


class Tests(unittest.TestCase):
    def test_inventory(self):
        rows = read(HERE / "results.json")
        self.assertEqual(
            [r["dimension"] for r in rows], [n for n in range(9, 49) if n != 24]
        )
        for r in rows:
            n = r["dimension"]
            self.assertEqual(references(n), (r["previous"], r["cohn"]))
            self.assertLess(
                rational(r["upper"]), min(rational(r["previous"]), rational(r["cohn"]))
            )
            path = HERE / "radial" / f"d{n}.json"
            self.assertEqual(sha256(path.read_bytes()).hexdigest(), r["radial_sha256"])
            v = read(path)
            self.assertEqual(len(v["laguerre"]), r.get("degree", 121) + 1)
            self.assertEqual(len(v["costs"]), len(r["codes"]) + int(n == 9))
            for code in r["codes"]:
                proof.parameters(code, n, cap_directory(n, code))

    def test_wrong_dimension(self):
        row = next(r for r in read(HERE / "results.json") if r["dimension"] == 16)
        with self.assertRaises(AssertionError):
            proof.parameters(row["codes"][0], 17, HERE)

    def test_zero_short_coefficient(self):
        data = read(HERE / "radial/d9.json")
        old = kernel(9)
        c, R, F = [list(map(Q, old[x])) for x in ("gegenbauer", "knots", "phi")]
        data["between"][-1] = "1/1000000"
        with self.assertRaises(AssertionError):
            independent(9, c, None, R, F, data["split"], data)

    def test_outer_sign_interval(self):
        # -0.51 + t is negative up to 1/2 and changes sign before 0.52.
        p = [Q(-51, 100), Q(1)]
        negative(9, p, Q(1, 2))
        with self.assertRaises(AssertionError):
            negative(9, p, Q(52, 100))

    def test_interior_positive(self):
        # 1/10 - t^2, expressed in the normalized Gegenbauer basis.
        with self.assertRaises(AssertionError):
            negative(9, [Q(1, 10) - Q(1, 9), Q(0), Q(-8, 9)], Q(1, 2))

    def test_unpaid_count(self):
        with self.assertRaises(AssertionError):
            radial(read(HERE / "radial/d9.json"), [], 9, kernel(9))


if __name__ == "__main__":
    unittest.main()
