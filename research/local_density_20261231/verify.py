"""Check the three publication tables against the archived outputs, offline."""

import csv
import hashlib
import io
import re
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCES = {
    5: ("result", "Without exterior", "With exterior", "Two-edge triples"),
    6: ("six", "D6 crop only", "D6 with exterior", "Marked neighbors"),
    7: ("seven", "D7 without exterior", "D7 with exterior", "Three nested kernels"),
}


def require(test, message):
    if not test:
        raise ValueError(message)


def endpoint(log, label):
    """Read the Arb interval and round its upper end strictly upwards."""
    pattern = rf"^{re.escape(label)} \[(\S+) \+/- (\S+)\]$"
    ((center, radius),) = re.findall(pattern, log, re.MULTILINE)
    high = Fraction(center) + Fraction(radius)
    tick = high * 10**15
    value = tick.numerator // tick.denominator + 1
    require(0 < high < Fraction(value, 10**15) < 1, label)
    return f"0.{value:015d}"


def build():
    table = HERE.parent / "natural_upper_20261230" / "results.csv"
    with table.open() as stream:
        prior = {
            int(r["n"]): r["upper"]
            for r in csv.DictReader(stream)
            if r["scope"] == "general"
        }
    buf = io.StringIO()
    out = csv.writer(buf, lineterminator="\n")
    out.writerow(
        [
            "scope",
            "n",
            "dec30_project",
            "without_exterior",
            "upper",
            "method",
            "proof",
            "log",
        ]
    )
    for n, (logname, label1, label2, method) in SOURCES.items():
        folder = HERE / f"d{n}"
        manifest = (folder / "SHA256SUMS").read_text().splitlines()
        for line in manifest:
            digest, name = line.split("  ", 1)
            require(
                hashlib.sha256((folder / name).read_bytes()).hexdigest() == digest,
                f"Checksum mismatch in d{n}/{name}",
            )
        path = f"d{n}/record/{logname}.log"
        log = (HERE / path).read_text()
        crop, upper = endpoint(log, label1), endpoint(log, label2)
        require(Fraction(upper) < min(Fraction(crop), Fraction(prior[n])), path)
        for doc in ["note.tex", "README.md"]:
            text = (folder / doc).read_text()
            require(crop in text and upper in text, f"Inconsistent d{n}/{doc}")
        out.writerow(
            ["general", n, prior[n], crop, upper, method, f"d{n}/note.pdf", path]
        )
    return buf.getvalue()


if __name__ == "__main__":
    require(build() == (HERE / "results.csv").read_text(), "Stale results.csv")
    print(
        "PASS 3 archives and 6 outward-rounded endpoints. See README.md for proof replays."
    )
