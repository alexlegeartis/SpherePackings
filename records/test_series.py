"""Cross-class checks on the historical records and race accounting."""

import csv
import io
import unittest
from xml.etree import ElementTree

import chart
import history
import lattice
import series
import upper
from classical import simplex, levenshtein96
from history import DIMS, Q, START


class SeriesTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.lower = lattice.replay()
        cls.generic = history.replay()
        cls.all, cls.lat = upper.replay()

    def test_classical_values(self):
        for d, ref in [(3, "0.77963557004425"), (4, "0.64781798493223"),
                       (24, "0.00245521398320935"), (96, "1.29976921490305e-13")]:
            self.assertLess(abs(simplex()[d]/Q(ref)-1), Q("1e-13"))
        self.assertLess(levenshtein96(), simplex()[96])
        self.assertEqual(self.lat[24][-1].when, "2004")
        self.assertEqual(self.all[24][-1].when, "2016")

    def test_lattice_lower(self):
        self.assertEqual(sum(e.kind == "race" for b in self.lower.values() for e in b), 149)
        self.assertTrue(any(e.when == "1983" and e.q == 2**44 for e in self.lower[64]))
        self.assertFalse(any(e.key == "ls71" for e in self.lower[64]))
        for d, steps in self.lower.items():
            self.assertLessEqual(steps[-1].q, self.generic[d][-1].q)
            for prev, new in zip(steps, steps[1:]):
                self.assertLess(prev.q, new.q)
                self.assertLessEqual(prev.when, new.when)
        self.assertGreater(self.lower[30][-1].when, START)
        self.assertLess(self.generic[30][-1].when, START)
        self.assertEqual(self.lower[30][-1].q, self.generic[30][-1].q)

    def test_shared_upper_bounds(self):
        upper.verify(self.all, self.lat, self.generic, self.lower)
        for d in DIMS:
            self.assertTrue(all(b.scope == upper.ALL for b in self.all[d]))
            for inherited in self.lat[d][1:]:
                if inherited.scope == upper.ALL:
                    self.assertIn(inherited, self.all[d])
            for b in self.all[d]:
                # Every general bound must apply to lattices by the same date.
                self.assertLessEqual(min(e.q for e in self.lat[d]
                                         if upper.chronological(e) <= upper.chronological(b)), b.q)
        self.assertFalse(any(e.when.startswith("2026-11") for e in self.lat[55]))
        self.assertTrue(all(self.all[d][-1] == self.lat[d][-1] for d in range(49, 97)))
        counts, inherited, derived, _ = series.upper_totals(self.lat, upper.LAT)
        self.assertEqual(sum(map(len, counts.values())), 188)
        self.assertEqual((inherited, derived), (184, 1))
        self.assertEqual(self.lat[23][-1].q, Q("0.00223789998585768"))

    def test_csv_and_rounding(self):
        for archive, scope, name in [(self.all, upper.ALL, "upper"),
                                     (self.lat, upper.LAT, "lattice-upper")]:
            files = series.upper_page(archive, scope, name)
            previous = {}
            for row in csv.DictReader(io.StringIO(files[name+".csv"])):
                d, q = int(row["dimension"]), Q(row["upper"])
                self.assertEqual(row["previous_upper"], previous.get(d, ""))
                if d in previous:
                    p = series.reduction(q, Q(previous[d]))
                    self.assertGreater(p, 0)
                    self.assertLess(abs(Q(row["reduction_percent_approx"])/p - 1), Q("1e-10"))
                self.assertGreaterEqual(Q(row["occupied_upper"]), q)
                previous[d] = str(q)
            self.assertEqual(list(previous), list(DIMS))
        tiny = next(e for e in self.lat[13] if e.kind == "project")
        prior = self.lat[13][self.lat[13].index(tiny)-1]
        self.assertEqual(series.decimal(tiny.q), series.decimal(prior.q))
        self.assertIn("e-636", series.display(series.reduction(tiny.q, prior.q)))

    def test_graphics(self):
        ElementTree.fromstring(chart.ceilings(self.all, self.lat))
        ElementTree.parse(history.HERE / "lattice-lower.svg")


if __name__ == "__main__":
    unittest.main()
