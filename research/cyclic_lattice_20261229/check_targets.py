"""Exact comparisons of lower targets, direct bounds and necessary moments.

The table statuses are dated external inputs. This only checks the arithmetic
and the dimension-dependent moment identities in MATCH.md.
"""

import csv
import json
from fractions import Fraction as Q
from math import factorial
from pathlib import Path

from check_odd import atan

ROOT = Path(__file__).parent
LO = 16 * atan(5, 20) - 4 * atan(239, 7)
HI = 16 * atan(5, 21) - 4 * atan(239, 6)


def read(name):
    with (ROOT / name).open() as stream:
        return {int(row["n"]): row for row in csv.DictReader(stream)}


def volume2(n, pi):
    if n % 2 == 0:
        return pi**n / factorial(n // 2) ** 2
    k = (n + 1) // 2
    return pi ** (n - 1) * Q(4**k * factorial(k), factorial(2 * k)) ** 2


def moments(n):
    m2 = Q(16, n)
    m4 = Q(3 * 16**2, n * (n + 2))
    m6 = Q(15 * 16**3, n * (n + 2) * (n + 4))
    mass = 2880 / (m6 - 5 * m4 + 4 * m2)
    assert mass == Q(45 * n * (n + 2) * (n + 4), (n - 26) * (n - 28))
    a2 = (mass * (m4 - m2) - 240) / 12
    a1 = mass * m2 - 16 - 4 * a2
    a0 = mass - 1 - a1 - a2
    assert a1 + 64 * a2 + 4096 == m6 * mass
    return mass, a0, a1, a2


if __name__ == "__main__":
    lattice = read("scope.csv")
    general = read("packing_targets.csv")
    direct = read("results.csv")
    assert set(lattice) == set(general) == set(range(1, 49))
    assert set(direct) == set(range(13, 24)) - {16}
    separate = []
    for n, record in general.items():
        d = Q(lattice[n]["record_gram_determinant_qmin4"])
        r = Q(record["unrestricted_record_center_density_squared"])
        assert (n == 26) == (record["input_precision"] == "lower_truncation")
        assert (record["same_known_lower"] == "yes") == (d * r == 1)
        assert (record["unrestricted_table_status_20261229"] == "exact") == (
            n in {1, 2, 3, 4, 8, 24}
        )
        assert d * r >= 1
        if d * r > 1:
            separate.append(n)
        if n in direct:
            rec = direct[n]
            floor = Q(rec["record_density_prefix"])
            assert (
                floor**2 <= volume2(n, LO) / d <= volume2(n, HI) / d < (floor + Q(1, 10**16)) ** 2
            )
            # Strict gap before decimal rounding, calculated from the certificate.
            dat = json.loads((ROOT / "certificates" / f"n{n}.json").read_text())
            assert dat["n"] == n
            den = sum(dat["z"]) + dat["prices"][0] + Q(dat["forms"][0][0][0], 2 * (2**n - 1))
            num = sum(x * (-1) ** j for j, x in enumerate(dat["z"]))
            assert (8 * HI / dat["S"]) ** n * (num / den) ** 2 < d
            assert Q(rec["upper"]) < Q(rec["cohn_lattice_upper_20261229"])
            print(f"{n}D  direct cyclic upper > lattice lower  (strict before rounding)")
    print("Different known lower targets in dimensions", *separate)
    for n in range(13, 24):
        row = moments(n)
        compatible = all(x.denominator == 1 and x >= 0 for x in row)
        print(n, *row, "passes necessary moment test" if compatible else "incompatible")
