"""Regression checks for the unrestricted packing chronology."""

from collections import Counter
import csv
from decimal import Decimal
from fractions import Fraction as Q
import io
from math import prod
import re
import unittest
from unittest.mock import patch
from xml.etree import ElementTree

import history
from build import outputs, scoreboard


class HistoryTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.archive = history.replay()
        cls.low, cls.high = history.opening_bounds()
        cls.files = outputs(cls.archive)

    def race(self, d):
        return [e for e in self.archive[d] if e.kind == "race"]

    def test_strict_chains_and_exact_endpoints(self):
        self.assertEqual(list(self.archive), list(range(1, 97)))
        candidates = history.build_candidates()
        for d, steps in self.archive.items():
            self.assertEqual(steps[0].q, Q(1, 4**d))
            self.assertEqual(steps[-1].q, max(row[0] for row in candidates[d]))
            for a, b in zip(steps, steps[1:]):
                self.assertLess(a.q, b.q)
                self.assertLessEqual(history.order(a), history.order(b))
            if self.race(d):
                self.assertGreater(self.race(d)[0].q, self.high[d])

    def test_historical_products_use_only_available_factors(self):
        for d, steps in self.archive.items():
            for e in steps:
                if e.kind != "product":
                    continue
                factors = list(map(int, e.key.split("+")))
                self.assertEqual(sum(factors), d)
                densities = [next(x.q for x in reversed(self.archive[i]) if x.when <= e.when)
                             for i in factors]
                self.assertEqual(prod(densities), e.q)

    def test_published_constants(self):
        known = {(4, "cell"): Q(1, 64), (8, "kz"): Q(1, 256),
                 (24, "leech64"): Q(1, 4), (24, "leech67"): 1,
                 (36, "bos"): 16, (38, "p48"): Q(3, 2)**38 / (24 * 3**8),
                 (39, "sw"): Q(100, 61236) * Q(4, 3)**39,
                 (43, "sw"): Q(36, 3072) * Q(137, 96)**43,
                 (48, "thompson"): Q(3, 2)**48, (64, "mw64"): Q(3**64, 2**52),
                 (72, "ne72"): 2**72, (96, "bcs"): Q(3**96, 2**48)}
        for (d, key), expected in known.items():
            with self.subTest(d=d, key=key):
                self.assertEqual(next(e.q for e in self.archive[d] if e.key == key), expected)

    def test_elkies_prefix_intervals(self):
        data = {e.d: e.q for e in history.literature() if e.key == "e60"}
        for d, b in enumerate([1537, 1646, 1775, 1904, 2054, 2213, 2392], 57):
            self.assertLessEqual(data[d]**50, 2**b)
            self.assertGreater((data[d]+1)**50, 2**b)
            if d >= 60:
                self.assertGreaterEqual(self.high[d]**50, 2**(b+1))

    def test_duplicate_and_ambiguous_reports_are_rejected(self):
        items = list(history.reports())
        for bad in (items[0], next(e for e in items if e.d == 60)):
            old = self.high[bad.d]
            trial = history.Step(bad.d, bad.when, "race", bad.credit, bad.method, old,
                                 bad.source, bad.key)
            with patch.object(history, "reports", return_value=[trial]):
                with self.assertRaisesRegex(AssertionError, "Tie or regression"):
                    history.replay()

    def test_handovers_and_precision(self):
        a, b, c = self.race(11)
        self.assertTrue(all(e.when.startswith("2026-11-27") for e in (a, b, c)))
        self.assertEqual(c.credit, "Henry Cohn")
        self.assertEqual(c.q, Q(577, 16384)**2)
        self.assertLess(history.gain(a.q/self.low[11]), Decimal("2e-12"))
        self.assertGreater(history.gain(b.q/a.q), Decimal("2e-11"))
        self.assertEqual([e.credit for e in self.race(26)], ["Mario Kummer"])
        self.assertFalse(self.race(30))
        self.assertEqual([e.key[:7] for e in self.race(33)], ["9dea78b"])
        self.assertEqual(len([e for e in self.race(82) if e.q == Q(2**82, 3)]), 1)

    def test_corrections_and_delayed_commit(self):
        self.assertEqual(self.low[53], 310628702)
        self.assertTrue(self.race(53)[0].key.startswith("a30feca"))
        disputed = Q(5**55, 2**56 * 3**24)
        self.assertEqual(self.race(55)[0].q / self.low[55], Q(225, 221))
        self.assertEqual(sum(e.q < disputed for e in self.race(55)), 4)
        self.assertGreater(self.race(55)[-1].q, disputed)
        earlier = next(e for e in self.race(66) if "rhombus" in e.method)
        self.assertEqual(earlier.when, "2026-12-05")
        self.assertGreater(history.timestamps()[earlier.key], earlier.when)

    def test_every_catalog_release_and_missing_intermediate_step(self):
        self.assertGreaterEqual(history.check_releases(self.archive), 57)
        without_phase_slips = self.archive | {
            11: [e for e in self.archive[11] if e not in self.race(11)[:2]]
        }
        with self.assertRaisesRegex(AssertionError, "11,"):
            history.check_releases(without_phase_slips)

    def test_totals_and_gain_order(self):
        totals, ranked = scoreboard(self.archive, self.low)
        self.assertEqual(totals, [("Alexey Kravatskiy", 198, 55, 54),
                                  ("Henry Cohn", 1, 1, 1), ("Mario Kummer", 1, 1, 1)])
        self.assertEqual(len(ranked), 56)
        self.assertEqual(ranked[:3], [(76, 256), (75, 64), (95, 64)])
        self.assertEqual(history.percent(ranked[0][1]), "+1,500%")
        self.assertEqual(sum(row[-1] for row in totals), len(ranked))

    def test_export_links_every_predecessor_and_rounds_down(self):
        previous = {}
        kinds = Counter()
        for r in csv.DictReader(io.StringIO(self.files["chronology.csv"])):
            d, q = int(r["dimension"]), Q(r["center_squared"])
            self.assertEqual(r["previous_center_squared"], previous.get(d, ""))
            previous[d] = str(q)
            kinds[r["kind"]] += 1
            floor = Decimal(r["occupied_lower"])
            unit = Decimal(1).scaleb(floor.adjusted() - 17)
            self.assertLessEqual(Q(floor)**2, q * history.V2[d])
            self.assertGreater(Q(floor+unit)**2, q * history.V2[d])
        self.assertEqual(kinds["start"], 96)
        self.assertEqual(kinds["race"], 200)

    def test_generated_files_and_local_links(self):
        for name, contents in self.files.items():
            self.assertEqual((history.HERE / name).read_bytes(), contents.encode(), name)
        ElementTree.fromstring(self.files["lower-bounds.svg"])
        for src in history.HERE.glob("*.md"):
            for url in re.findall(r"\]\(([^)]+)\)", src.read_text()):
                if url.startswith("https://"):
                    continue
                path, _, anchor = url.partition("#")
                dest = src.parent / path if path else src
                self.assertTrue(dest.exists(), (src, url))
                if anchor and dest.parent == history.HERE and dest.suffix == ".md":
                    text = dest.read_text()
                    headers = {h.lower().replace(" ", "-")
                               for h in re.findall(r"^## (.+)$", text, re.M)}
                    self.assertTrue(anchor in headers or f'id="{anchor}"' in text, (src, url))


if __name__ == "__main__":
    unittest.main()
