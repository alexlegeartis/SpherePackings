"""Cross-class checks on the historical records and race accounting."""

import csv
import io
import re
import unittest
from xml.etree import ElementTree

import chart
import history
import lattice
import overview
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

    def test_readme_overview(self):
        files = overview.outputs(self.generic, self.all, self.lower, self.lat)
        for name, contents in files.items():
            self.assertEqual((history.HERE / name).read_text(), contents)
        ElementTree.fromstring(files["density-bounds.svg"])
        block = files["../README.md"].split(overview.BEGIN)[1].split(overview.END_MARK)[0]
        self.assertLess(block.index("density-bounds.svg"), block.index("| History |"))
        self.assertEqual(block.count("<details"), 4)
        self.assertEqual(block.count("</details>"), 4)
        rows = [line for line in block.splitlines() if re.match(r"^\| \d+ \|", line)]
        self.assertEqual(len(rows), len(DIMS))
        for d, line in zip(DIMS, rows, strict=True):
            cells = re.findall(r"\[([^\]]+)\]\(records/([^#]+)#(\d+)d\)", line)
            self.assertEqual(len(cells), 4)
            self.assertEqual([link for _, link, _ in cells],
                             [overview.path(d), "UPPER.md", "LATTICE-LOWER.md", "LATTICE-UPPER.md"])
            for _, page, anchor in cells:
                self.assertEqual(int(anchor), d)
                self.assertIn(f"## {d}D\n", (history.HERE / page).read_text())
            general_lo, general_hi, lattice_lo, lattice_hi = (Q(v.strip("*")) for v, _, _ in cells)
            self.assertLessEqual(lattice_lo, general_lo)
            self.assertLessEqual(general_lo, general_hi)
            self.assertLessEqual(lattice_lo, lattice_hi)
            self.assertLessEqual(lattice_hi, general_hi)
            for value, bound in [(general_hi, self.all[d][-1]), (lattice_hi, self.lat[d][-1])]:
                if d > 1 and bound.kind != "optimum":
                    self.assertGreaterEqual(value, bound.q)

    def test_graphics(self):
        ElementTree.fromstring(chart.ceilings(self.all, self.lat))
        ElementTree.parse(history.HERE / "lattice-lower.svg")


if __name__ == "__main__":
    unittest.main()
