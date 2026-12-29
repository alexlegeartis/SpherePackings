"""Regression tests for the release index and radial comparison argument."""

import copy
import json
import sys
import unittest
from pathlib import Path

from flint import arb

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from wide_stars_20261228 import catalog, control, verify


class Certificates(unittest.TestCase):
    def setUp(self):
        self.rows = catalog.read_index()
        self.row = next(row for row in self.rows if row["n"] == 33)
        self.w = json.loads((catalog.previous.HERE / "proofs/d33.json").read_bytes())

    def test_digest(self):
        with self.assertRaises(AssertionError):
            verify.load(HERE, 33, "0" * 64)

    def test_unchanged_proof_cannot_claim_a_tighter_endpoint(self):
        old = next(r for r in self.rows if r["n"] == 48)
        old["upper"] = "0"
        with self.assertRaises(AssertionError):
            catalog.audit(self.rows)

    def test_comparison_requires_improvement(self):
        self.row["upper"] = self.row["baseline"]
        with self.assertRaises(AssertionError):
            catalog.audit(self.rows)

    def test_all_tangent_masses_are_covered(self):
        modified = copy.deepcopy(self.w)
        for t in modified["stars"]:
            t["mass"] = "1"
            t["cost"] = "1"
        value = control.check(33, modified)
        self.assertTrue(value > arb(control.FLOORS[33]))

    def test_incompatible_star(self):
        self.w["stars"][0]["slope"] = []
        with self.assertRaises(AssertionError):
            control.check(33, self.w)

    def test_degree_sign(self):
        self.w["laguerre"].pop()
        with self.assertRaises(AssertionError):
            control.dual(33, self.w)


if __name__ == "__main__":
    unittest.main()
