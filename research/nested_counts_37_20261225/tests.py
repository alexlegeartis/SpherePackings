"""Regression tests for the transitions from code caps to radial costs."""

import json
import unittest
from verify import HERE, Q, intervals, parameters, radial
from dual import evaluate


class Tests(unittest.TestCase):
    def setUp(self):
        self.rows = json.loads((HERE / "result.json").read_text())["codes"]
        self.codes = [parameters(row)[1:] for row in self.rows]
        self.data = json.loads((HERE / "radial.json").read_text())

    def test_cap_identity(self):
        self.assertEqual(len(self.rows), 9)
        for row, (tau, count) in zip(self.rows, self.codes):
            self.assertEqual(1 - 1 / (2 * tau), Q(row["cap"]))

    def test_cap_change(self):
        with self.assertRaises(AssertionError):
            parameters(dict(self.rows[2], cap="1/2"))

    def test_wrong_input(self):
        with self.assertRaises(AssertionError):
            parameters(dict(self.rows[0], file=self.rows[1]["file"]))

    def test_nested_steps_and_boundary(self):
        a, b, c, d = map(Q, range(1, 5))
        charges = [(b, 5, Q(1)), (c, 7, Q(1))]
        self.assertEqual(
            list(intervals(a, d, charges)),
            [(a, b, Q(12, 35)), (b, c, Q(1, 7)), (c, d, Q(0))],
        )
        self.assertEqual(list(intervals(b, c, charges)), [(b, c, Q(1, 7))])

    def test_negative_cost(self):
        self.data["costs"][0] = "-1/1000000"
        with self.assertRaises(AssertionError):
            radial(self.data, self.codes)

    def test_missing_cost(self):
        with self.assertRaises(AssertionError):
            radial(self.data, self.codes[:-1])

    def test_invalid_physical_node(self):
        with self.assertRaises(AssertionError):
            evaluate([Q(1)])


if __name__ == "__main__":
    unittest.main()
