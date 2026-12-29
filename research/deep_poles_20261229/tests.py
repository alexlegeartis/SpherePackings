"""Small regression and rejection tests. These tests complement the full proof replay."""

from copy import deepcopy
from fractions import Fraction
import unittest

import catalog
from catalog import HERE, read
import pricing
import sixteen


class TestBounds(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = read(catalog.INDEX)
        cls.row, cls.doc, cls.proof = sixteen.inputs()

    def tamper(self, n, key, value):
        rows = deepcopy(self.rows)
        next(r for r in rows if r["n"] == n)[key] = value
        with self.assertRaises(ValueError):
            catalog.audit(rows)

    def test_comparison(self):
        self.tamper(16, "upper", self.row["previous"])
        self.tamper(34, "previous", "1")
        self.tamper(9, "cohn", "0")

    def test_witness_binding(self):
        self.tamper(34, "sha256", "0"*64)
        self.tamper(36, "nodes_sha256", "0"*64)
        self.tamper(16, "ratio", self.row["upper"])

    def test_release_coverage(self):
        rows = deepcopy(self.rows)
        row = next(r for r in rows if r["n"] == 35)
        row.pop("floor")
        with self.assertRaisesRegex(ValueError, "star comparisons"):
            catalog.audit(rows)
        prior = next(r for r in read(catalog.PREVIOUS) if r["n"] == 35)
        row.update(package=prior["package"], upper=prior["upper"])
        with self.assertRaisesRegex(ValueError, "list of improvements"):
            catalog.audit(rows)

    def test_local_data(self):
        self.assertEqual(len(self.doc["G"]), 19)
        self.assertEqual(self.doc["neck"], 25000)
        self.assertEqual(len(self.proof["z"]), 116)
        with self.assertRaises(ValueError):
            bad = dict(self.doc, neck=25001)
            sixteen.check.run(bad, self.proof)

    def test_origin_constraint(self):
        local = sixteen.check.extract(self.doc)
        c, g = self.proof["c"], self.proof["g"]
        self.assertGreater(sixteen.check.positive_definite(local["B"], c, g), 0)
        with self.assertRaises(ValueError):
            sixteen.check.positive_definite(local["B"], c, g - 1)

    def test_mass(self):
        for n in (34, 35, 36):
            w = read(HERE / f"proofs/d{n}.json")
            star = max(w["stars"], key=lambda t: Fraction(t["cost"]))
            a, d = pricing.price(w, star, read(HERE / f"prices{n}.json"))
            mass = float(Fraction(star["mass"]))
            self.assertAlmostEqual(mass / (d / a), 1.0, places=9)
            self.assertGreater(a*a/d, 1)
            for x in (0.9*mass, 1.1*mass):
                self.assertLess(2*a/x - d/x**2, a*a/d)

    def test_catalog_outputs(self):
        for name, text in catalog.render(self.rows).items():
            self.assertEqual((HERE / name).read_bytes(), text.encode())


if __name__ == "__main__":
    unittest.main()
