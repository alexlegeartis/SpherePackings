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
        block = files["../README.md"].split(overview.BEGIN)[1].split(overview.END_MARK)[0]
        self.assertEqual(block.count("!["), 4)
        self.assertEqual(block.count("| Previous "), 4)
        for spec, count in zip(overview.SERIES, [55, 91, 49, 35], strict=True):
            figure = spec.name+"-comparison.svg"
            ElementTree.fromstring(files[figure])
            heading = "## "+spec.title
            body = block.split(heading+"\n")[1].split("\n## ")[0]
            self.assertIn(f"(records/{figure})\n\n| n", body)
            rows = [line for line in body.splitlines() if line.startswith("| [")]
            self.assertEqual(len(rows), count)
            for line in rows:
                cells = line.split(" | ")
                self.assertEqual(len(cells), 4 if spec.higher else 5)
                self.assertRegex(cells[1], r"\]\(.+\) · .*?(19|20)\d\d")
                self.assertIn("2026", cells[2])
                self.assertIn("%", cells[3])
        for url in re.findall(r"\]\(([^)]+)\)", block):
            if url.startswith("https://"):
                continue
            path, _, fragment = url.partition("#")
            dest = history.ROOT / path
            self.assertTrue(dest.exists(), url)
            if re.fullmatch(r"\d+d", fragment):
                self.assertIn("## "+fragment.upper()+"\n", dest.read_text())

    def test_external_comparisons(self):
        lower, general_upper, lattice_lower, lattice_upper = [
            overview.comparisons(spec, archive, low)
            for spec, archive, low in zip(overview.SERIES,
                [self.generic, self.all, self.lower, self.lat],
                [self.generic, self.generic, self.lower, self.lower], strict=True)]
        self.assertEqual(lower[29].previous.credit, "Alexander Vardy")
        self.assertEqual(lattice_lower[29].previous.credit, "Roland Bacher")
        self.assertEqual(lower[11].latest.credit, "Henry Cohn")
        self.assertNotIn(30, lower)
        self.assertIn(30, lattice_lower)
        self.assertGreater(lower[60].prior_high, lower[60].previous.q)
        self.assertEqual(lower[76].percent, 1500)
        self.assertIn("Nebe", lower[76].author)
        self.assertEqual(general_upper[16].previous.credit, "Josef Urban")
        self.assertEqual(general_upper[49].latest.credit, "Josef Urban")
        self.assertEqual(lattice_upper[23].previous.credit, "Nina Zubrilina")
        self.assertEqual(lattice_upper[23].result.q, Q("0.00223789998585768"))
        self.assertNotIn(49, lattice_upper)
        for group in (lower, general_upper, lattice_lower, lattice_upper):
            for row in group.values():
                self.assertNotEqual(row.previous.credit, overview.PROJECT)
                self.assertEqual(row.result.credit, overview.PROJECT)
                self.assertGreater(row.percent, 0)
                if row.gap is not None:
                    self.assertLessEqual(row.gap, 100)

    def test_catalog(self):
        block = (history.ROOT / "BOUNDS.md").read_text()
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
