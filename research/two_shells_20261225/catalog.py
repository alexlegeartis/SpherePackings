"""Cross-check comparisons and render the certificate table from results.json."""

from decimal import Decimal
from hashlib import sha256
import json
from pathlib import Path
import re
import sys
from statistics import median

HERE = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("Run without -O")


def table():
    rows = json.loads((HERE / "results.json").read_text())
    assert [r["dimension"] for r in rows] == [
        n for n in range(10, 97) if n not in (16, 24, 51)
    ]
    cohn = json.loads(
        (HERE.parent / "cohn_listing_20261225" / "snapshot.json").read_text()
    )["unrestricted_table"]
    notes = (HERE.parents[1] / "NUMERICAL_BENCHMARKS49_96.md").read_text()
    numerical = dict(re.findall(r"^\| (\d+) \| (\S+) \| \d+ \|", notes, re.M))
    old = notes.split("## Certified results compared with these numerical benchmarks")[
        1
    ]
    previous = dict(
        re.findall(r"\*\*(\d+)D:\*\* certified density \*\*<([\de.-]+)", old)
    )
    previous.update(
        re.findall(r"^\| (?:\[)?(5[5-8])(?:D\].*?\))? \| <([\de.-]+) ", old, re.M)
    )
    assert len(previous) == 10 and len(numerical) == 48
    log = (HERE / "replay.log").read_text().splitlines()
    assert len(log) == len(rows) + 1
    out = [
        "# Certified unrestricted upper bounds",
        "",
        "[Proof and replay](README.md) · [Machine-readable results](results.json) · [Verification log](replay.log)",
        "",
        "Each new density and center density is a strict upper bound. The last column gives the relative decrease from the displayed reference, rounded to six decimal places.",
        "",
    ]
    for a, b, label, title, desc in [
        (
            10,
            48,
            "Cohn 2026-12-25",
            "10–48D compared with Cohn’s table",
            "The [25 December snapshot](../cohn_listing_20261225/snapshot.json) lists K. Hashimoto’s bounds. In 9D and 16D the listed bounds remain stronger. Dimension 24 is exact.",
        ),
        (
            49,
            58,
            "Prior certificate",
            "49–58D compared with earlier certificates",
            "The references are the [previous repository endpoints](../../NUMERICAL_BENCHMARKS49_96.md#certified-results-compared-with-these-numerical-benchmarks). In 51D retain the [existing bound of 1.37012082e-7](../../verifications/general51_jointp6_20261117/).",
        ),
        (
            59,
            96,
            "Numerical 2020",
            "59–96D compared with numerical benchmarks",
            "The [2020 benchmarks](../../NUMERICAL_BENCHMARKS49_96.md) are approximate optimization results. The percentages here measure distance below those numerical values. Only the new endpoints in this table carry certificates.",
        ),
    ]:
        section = []
        gains = []
        for i, r in enumerate(rows):
            n = r["dimension"]
            if not a <= n <= b:
                continue
            path = f"certificates/d{n}.json"
            assert sha256((HERE / path).read_bytes()).hexdigest() == r["sha256"]
            u = r["density_upper"]
            v = r["center_upper"]
            ref = r["reference"]
            assert r["reference_type"] == label
            assert ref == (
                cohn[str(n)][0][4]
                if n <= 48
                else previous[str(n)] if n <= 58 else numerical[str(n)]
            )
            assert log[i].startswith(f"{n}D PASS  density < {u}  ")
            gain = 100 * (1 - Decimal(u) / Decimal(ref))
            assert gain > 0
            section.append(f"| [{n}]({path}) | {ref} | **{u}** | {v} | {gain:.6f}% |")
            gains.append(gain)
        out += [
            f"## {title}",
            "",
            desc,
            "",
            f"{len(gains)} certificates with a median decrease of **{median(gains):.6f}%**.",
            "",
            "| Dimension and inputs | Reference | Density upper bound | Center density upper bound | Decrease |",
            "| ---: | ---: | ---: | ---: | ---: |",
            *section,
            "",
        ]
    return "\n".join(out)


if __name__ == "__main__":
    path = HERE / "BOUNDS.md"
    text = table()
    if sys.argv[1:] == ["--write"]:
        path.write_text(text)
    assert path.read_text() == text
    print("PASS  84 references, hashes, log entries and table rows")
