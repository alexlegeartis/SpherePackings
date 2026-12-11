"""Integrity, Fourier and rejection checks in addition to the main proof replay."""

import csv
import json
from decimal import Decimal, localcontext
from hashlib import sha256
from pathlib import Path
from unittest import TestCase, main

from verify import (
    DIMS,
    HERE,
    KREMER,
    Poly,
    Q,
    angular,
    arb,
    ctx,
    pair,
    polynomials,
    ray,
    segments,
    triangles,
)


def load(n):
    return json.loads((HERE / "certificates" / f"d{n}.json").read_bytes())


class Checks(TestCase):
    def test_metadata(self):
        entries = json.loads((HERE / "results.json").read_text())
        with (HERE / "results.csv").open() as f:
            table = list(csv.DictReader(f))
        self.assertEqual(len(entries), len(DIMS))
        self.assertEqual(len(table), len(entries))
        for n, r, t in zip(DIMS, entries, table):
            self.assertEqual(n, r["dimension"])
            self.assertEqual(t, {k: str(r[k]) for k in t})
            self.assertEqual(r["source"] == "Kremer", n in KREMER)
            path = HERE / "certificates" / f"d{n}.json"
            self.assertEqual(sha256(path.read_bytes()).hexdigest(), r["sha256"])
            data = load(n)
            self.assertEqual(len(data["phi"]) - 1, r["segments"])
            self.assertEqual(len(data["gegenbauer"]) - 1, r["angular_degree"])
            self.assertEqual(len(data["laguerre"]) - 1, r["radial_degree"])
            with localcontext() as context:
                context.prec = 60
                decrease = 100 * (
                    1 - Decimal(r["density_upper"]) / Decimal(r["baseline"])
                )
                self.assertEqual(
                    decrease.quantize(Decimal("0.000001")),
                    Decimal(r["decrease_percent"]),
                )

    def test_fourier_monomials(self):
        # Under the 2 pi convention the transform of s^k exp(-s/2)
        # has polynomial 2^k k! L_k^(n/2-1)(s/2). Rebuild in that basis.
        for n in DIMS:
            P, H = polynomials(n, list(map(Q, load(n)["laguerre"])))
            x = Poly([0, 1])
            A = Poly([1])
            B = n - x
            transform = P[0] * A + P[1] * B
            for k in range(1, P.degree()):
                A, B = B, (4 * k + n - x) * B - 2 * k * (2 * k + n - 2) * A
                transform += P[k + 1] * B
            self.assertEqual(H, transform)

    def test_bad_signs(self):
        with self.assertRaises(AssertionError):
            ray(Poly([2, -3, 1]), 0)
        with self.assertRaises(AssertionError):
            angular(29, [Q(1), Q(-1)])
        with self.assertRaises(AssertionError):
            list(segments([Q(0), Q(1, 4), Q(1, 2)], [Q(0), Q(1), Q(1)]))
        with self.assertRaises(AssertionError):
            pair(Poly([1]), Q(1), Q(1), lambda x: (arb(0), arb(0)), Q(1), Q(2))

    def test_flat_profile_rejected(self):
        ctx.prec = 176
        r = load(29)
        P = angular(29, list(map(Q, r["gegenbauer"])))
        with self.assertRaises(AssertionError):
            triangles(P, [Q(0), Q(r["knots"][-1])], [Q(0), Q(0)])


if __name__ == "__main__":
    main()
