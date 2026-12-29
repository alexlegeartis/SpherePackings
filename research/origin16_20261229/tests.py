"""Small regression and rejection tests for the 16D certificates."""

from contextlib import redirect_stdout
from copy import deepcopy
from io import StringIO
import json
from unittest import TestCase, main

import catalog
from check import (CLAIM, HERE, Matrix, N, Polynomial, Q, X, density, diagonals,
                   dyadic, eliminate, extract, laguerre, positive, positive_definite,
                   projection, read, run, verify)


class VerifierTests(TestCase):
    @classmethod
    def setUpClass(cls):
        cls.doc = read(HERE / "claim.json", CLAIM)
        cls.local = extract(cls.doc)
        cls.replacement = json.loads((HERE / "origin.json").read_bytes())

    def test_exact_quotient(self):
        with redirect_stdout(StringIO()):
            q = run(self.doc, self.replacement)
        self.assertEqual(str(q), str(catalog.RATIO))

    def test_normalization(self):
        self.assertEqual(laguerre([0, 0, 1]), Polynomial([1, Q(-1, 4), Q(1, 72)]))
        self.assertEqual(density([3, -1], 2*N), Q(3*256, 4*40320))
        self.assertEqual(dyadic("-0x1.4p-3"), Q(-5, 32))
        with self.assertRaises(ValueError):
            density([1, 1], 0)

    def test_adaptive_subdivision(self):
        bowl = (X-Q(3, 8))**2
        self.assertGreater(positive(bowl + Q(1, 100000), 0, 1), 1)
        with self.assertRaises(ValueError):
            positive(bowl - Q(1, 100000), 0, 1)
        self.assertGreater(positive((X-73)**2+1, 4), 1)
        with self.assertRaises(ValueError):
            positive((X-73)**2-1, 4)
        with self.assertRaises(ValueError):
            positive(1-X**3, 0)

    def test_piece_boundaries(self):
        pieces = diagonals(self.local, self.replacement["c"])
        self.assertEqual([hi for _, hi, _ in pieces], [Q(2009, 2000), Q(4549, 3339), Q(321, 200)])
        for (_, end, left), (start, _, right) in zip(pieces, pieces[1:]):
            self.assertEqual(end, start)
            self.assertEqual(left(end), right(start))

    def test_invalid_matrices(self):
        with self.assertRaises(ValueError):
            eliminate(Matrix([[1, 0], [1, 1]]))
        with self.assertRaises(ValueError):
            positive_definite(self.local["B"], self.replacement["c"], self.replacement["g"]-1)
        bad = deepcopy(self.doc)
        bad["caps"][0]["C"][0][0] = 0
        with self.assertRaises(ValueError):
            projection(bad)

    def test_invalid_input(self):
        with self.assertRaises(ValueError):
            read(HERE / "origin.json", CLAIM)
        for change in (dict(upper="0.02242"), dict(g=0), dict(c=[1, 2]), dict(z=[True])):
            with self.assertRaises(ValueError), redirect_stdout(StringIO()):
                verify(self.local, self.replacement | change)

    def test_invalid_comparison(self):
        rows = json.loads((HERE / "results.json").read_bytes())
        next(r for r in rows if r["n"] == 16)["cohn"] = "0.02299401389997333"
        with self.assertRaises(ValueError):
            catalog.audit(rows)


if __name__ == "__main__":
    main()
