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
from participation import colors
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
        self.assertEqual([d for d in DIMS if self.all[d][-1].q == self.lat[d][-1].q],
                         [1, 2, 3, 4, 8, 24])
        counts, inherited, derived, _ = series.upper_totals(self.lat, upper.LAT)
        self.assertEqual(sum(map(len, counts.values())), 395)
        self.assertEqual((inherited, derived), (184, 1))
        self.assertEqual(self.lat[23][-2].q, Q("0.00223789998585768"))

    def test_december_30_selections(self):
        for scope, archive, counts, changed in [
                (upper.ALL, self.all, [51, 48, 48, 48], {5, 6, 7, *range(46, 97)}),
                (upper.LAT, self.lat, [82, 71, 0, 54], {*range(13, 16), *range(17, 24), *range(25, 97)})]:
            updates = [e for steps in archive.values() for e in steps
                       if e.when.startswith("2026-12-30") and e.kind == "project"]
            self.assertEqual({e.d for e in updates}, changed)
            self.assertTrue(all(e.scope == scope and e.credit == history.PROJECT for e in updates))
            for name, count in zip(upper.DEC30, counts, strict=True):
                source = f"research/{name}/results.csv"
                candidates = {}
                for r in history.rows("../"+source):
                    if r.get("scope", upper.ALL) == scope:
                        d = int(r["n"])
                        candidates[d] = min(candidates.get(d, Q(1)), Q(r["upper"]))
                steps = [e for e in updates if e.source.endswith("/"+source)]
                self.assertEqual(len(steps), count)
                self.assertEqual({e.d: e.q for e in steps}, candidates)

    def test_local_density_5_to_7(self):
        source = "research/local_density_20261231/results.csv"
        results = history.rows("../" + source)
        self.assertEqual([int(r["n"]) for r in results], [5, 6, 7])
        changes = [e for steps in self.all.values() for e in steps
                   if e.source.endswith("/" + source)]
        self.assertEqual([e.d for e in changes], [5, 6, 7])
        for r in results:
            d = int(r["n"])
            entry = self.all[d][-1]
            self.assertTrue(entry.source.endswith("/" + source))
            self.assertEqual(entry.q, Q(r["upper"]))
            self.assertLess(entry.q, Q(r["without_exterior"]))
            self.assertEqual(self.lat[d][-1].kind, "optimum")
            chain = self.all[d][-3 if d == 5 else -2:]
            self.assertEqual(chain[0].q, Q(r["dec30_project"]))
            self.assertLess(entry.q, chain[-2].q)
        nowicki = self.all[5][-2]
        self.assertEqual(nowicki.q, Q("0.504110370575186"))
        self.assertEqual(nowicki.credit, "Maciej Nowicki")
        self.assertEqual(nowicki.kind, "reported")
        self.assertLess(upper.chronological(self.all[5][-3]), upper.chronological(nowicki))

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
        self.assertNotIn("·", block)
        self.assertNotRegex(block, r"\bby \d")
        self.assertNotRegex(block, r"\bTable \d")
        self.assertIn("Largest reductions in 4–36D", files["general-upper-comparison.svg"])
        self.assertNotIn("no percentage", files["general-upper-comparison.svg"])
        for label, url in re.findall(r"\[([^\]]+)\]\((https://arxiv\.org/[^)]+)\)", block):
            revision = re.search(r"v\d+(?=#|$)", url)
            self.assertIsNotNone(revision, url)
            self.assertIn(revision[0], label)
        self.assertEqual(block.count("!["), 4)
        self.assertEqual(block.count("| Starting record | This project | Best external | Gain | Project share |"), 4)
        for spec, count in zip(overview.SERIES, [55, 91, 49, 83], strict=True):
            figure = spec.name+"-comparison.svg"
            ElementTree.fromstring(files[figure])
            self.assertNotIn("·", files[figure])
            heading = "## "+spec.title
            body = block.split(heading+"\n")[1].split("\n## ")[0]
            self.assertIn(f"(records/{figure})\n\n| n", body)
            rows = [line for line in body.splitlines() if line.startswith("| [")]
            self.assertEqual(len(rows), count)
            for line in rows:
                cells = line.split(" | ")
                self.assertEqual(len(cells), 6 if spec.higher else 7)
                citation = r"\]\(.+\)<br>.*?(19|20)\d\d"
                self.assertRegex(cells[1], citation)
                if cells[3] != "—":
                    self.assertRegex(cells[3], citation)
                self.assertIn("2026", cells[2])
                self.assertTrue(any("**" in cell for cell in cells[2:4]))
                self.assertNotIn(overview.PROJECT, line)
                d = int(cells[0].split("[")[1].split("]")[0])
                for metric in cells[4:]:
                    self.assertIn("%", metric)
                if spec.name == "general-upper":
                    self.assertEqual("†" in cells[1], d >= 37)
                if spec.name == "lattice-upper" and d >= 49:
                    self.assertIn("Josef Urban (general)", cells[1])
                    self.assertNotIn("(general)", cells[2])
                    self.assertIn("Josef Urban", cells[3])
                    self.assertEqual(cells[5], "100%")
                    self.assertNotIn("†", cells[1])
                self.assertNotIn("<br>general", cells[5])
        for url in re.findall(r"\]\(([^)]+)\)", block):
            if url.startswith("https://"):
                continue
            path, _, fragment = url.partition("#")
            dest = history.ROOT / path
            self.assertTrue(dest.exists(), url)
            if re.fullmatch(r"\d+d", fragment):
                self.assertIn("## "+fragment.upper()+"\n", dest.read_text())

    def test_named_contributions(self):
        self.assertEqual(len(set(colors(32, "#b22e22"))), 32)
        block = (history.ROOT / "README.md").read_text()
        for spec in overview.SERIES:
            chart = ElementTree.parse(history.HERE / (spec.name + "-comparison.svg"))
            labels = {el.text for el in chart.findall(".//{*}text")}
            self.assertNotIn("Others", labels)
            segments = [el.text for el in chart.findall(".//{*}rect/{*}title")]
            groups = {}
            with (history.HERE / (spec.name + "-shares.csv")).open() as src:
                for row in csv.DictReader(src):
                    groups.setdefault(row["dimension"], []).append(row)
            for d, credits in groups.items():
                if len(credits) == 1:
                    continue
                for row in credits:
                    name = row["contributor"]
                    self.assertIn(f"| {name} |", block)
                    if row["basis"] == "archived":
                        self.assertIn(name, labels)
                        self.assertTrue(any(t.startswith(f"{d}D — {name}, ") for t in segments))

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
        self.assertIsNone(lower[76].external)
        self.assertEqual(lower[31].external.credit, "Conway & Sloane")
        self.assertEqual(general_upper[16].previous.credit, "Tutunov et al.")
        self.assertEqual(general_upper[16].external.credit, "Josef Urban")
        self.assertAlmostEqual(float(general_upper[16].shares["This project"]), 15.198956, 5)
        self.assertAlmostEqual(float(general_upper[16].percent), 10.009350, 5)
        self.assertAlmostEqual(float(general_upper[37].percent), 48.776685, 5)
        self.assertAlmostEqual(float(general_upper[37].shares["This project"]), 99.605666, 5)
        self.assertAlmostEqual(float(general_upper[37].gap), 49.423909, 5)
        self.assertLess(lower[11].shares["This project"], 1e-6)
        self.assertEqual([d for d, r in general_upper.items() if r.result != r.latest], [4])
        self.assertEqual([d for d, r in lattice_upper.items() if r.result != r.latest], [16])
        self.assertEqual(lattice_upper[23].external.credit, "Nina Zubrilina")
        self.assertEqual(lattice_upper[23].result.q, Q("0.00223789667261279129"))
        for d in range(49, 97):
            row = lattice_upper[d]
            self.assertEqual(row.previous, general_upper[d].external)
            self.assertEqual(row.previous.credit, "Josef Urban")
            self.assertEqual(row.result.scope, upper.LAT)
            self.assertLess(row.latest.q, general_upper[d].latest.q)
            self.assertEqual(row.floor, Q(history.density(d, self.lower[d][-1].q)))
            self.assertEqual(row.shares, {"This project": 100})
        self.assertAlmostEqual(float(lattice_upper[49].percent), 16.097460, 5)
        audit = history.data("lattice50_independent_20261117/exact_result.json")
        self.assertEqual(audit["status"], "PASS")
        reference = Q(audit["safe_upper"])
        self.assertLess(reference, lattice_upper[50].previous.q)
        self.assertAlmostEqual(float(lattice_upper[50].percent), 16.042019, 5)
        self.assertAlmostEqual(float(100*(1-lattice_upper[50].result.q/reference)), 4.737592, 5)
        for group in (lower, general_upper, lattice_lower, lattice_upper):
            for row in group.values():
                if row.previous.credit == overview.PROJECT:
                    self.assertIs(group, lattice_upper)
                    self.assertEqual(row.previous.scope, upper.ALL)
                if row.external:
                    self.assertNotEqual(row.external.credit, overview.PROJECT)
                else:
                    self.assertEqual(row.latest, row.result)
                self.assertEqual(row.result.credit, overview.PROJECT)
                self.assertGreater(row.percent, 0)
                self.assertAlmostEqual(float(sum(row.shares.values())), 100)
                self.assertGreater(row.shares["This project"], 0)
                if row.gap is not None:
                    self.assertLessEqual(row.gap, 100)

    def test_upper_shares_from_strict_steps(self):
        for name, archive, low in [("general-upper", self.all, self.generic),
                                   ("lattice-upper", self.lat, self.lower)]:
            with (history.HERE / (name+"-shares.csv")).open() as src:
                rows = list(csv.DictReader(src))
            for d, steps in archive.items():
                scope = upper.ALL if name == "general-upper" else upper.LAT
                indices = [i for i, e in enumerate(steps) if e.credit == history.PROJECT and e.scope == scope]
                if not indices:
                    continue
                start = steps[indices[0]-1].q
                best = steps[indices[-1]].q
                floor = Q(history.density(d, low[d][-1].q))
                decrease = sum(steps[i-1].q-steps[i].q for i in indices)
                row, = [r for r in rows if int(r["dimension"]) == d and r["contributor"] == "This project"]
                for column, exact in [
                    ("project_gain_percent", 100*(start-best)/start),
                    ("gap_closed_percent", 100*(start-best)/(start-floor)),
                    ("share_percent", 100*decrease/(start-steps[-1].q)),
                ]:
                    self.assertLess(abs(Q(row[column])/exact - 1), Q("1e-14"), (name, d, column))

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
