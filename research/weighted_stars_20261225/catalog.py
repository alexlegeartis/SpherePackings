"""Check the comparison columns and reproduce BOUNDS.md from the certificates."""

import argparse
import csv
import json
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("Enable assertions.")

HEADER = """# Strict upper bounds on occupied density

[Proof](PROOF.md) · [Replay](README.md#replay) · [Comparison data](bounds.csv) · [JSON](results.json)

The previous column uses the [contact-layer endpoints](../contact_layers_20261225/results.json),
including the tenth count in 37D. Both new columns give strict upper bounds.
The decrease is $100(1-U_{new}/U_{previous})$, rounded down to six decimal
places in percent. The table uses the occupied volume fraction throughout,
except in the last column where the volume of the unit ball is divided out.

| Dimension | Previous | New | Decrease at least | New center density |
| ---: | ---: | ---: | ---: | ---: |"""

SOURCES = """
## Comparisons on 25 December 2026

[The CSV](bounds.csv) includes three further occupied-density comparisons.
The new endpoints lie below every available corresponding entry.

* [Henry Cohn’s unrestricted table](https://cohn.mit.edu/sphere-packing/)
  listed the contact-layer release with reference 27. This live reading
  is later than the [earlier snapshot](../cohn_listing_20261225/).
  The CSV records the displayed decimals, some rounded upwards. We use
  the tighter project endpoints to calculate the decreases.
* [Chance Kremer / Calistra Labs, replay endpoints at ed6b6ad](https://github.com/calistra-labs/calistra-math-proofs/blob/ed6b6ad2b93a44d1bd4b8960de01589a9558e0ce/sphere-packing-upper-bounds/replay_endpoints.tsv)
  supplies the proposal rows. There is no 16D proposal in that ledger.
* [K. Hashimoto, version 1.0.4](https://doi.org/10.5281/zenodo.25251616)
  gives multi-kernel, multi-shell bounds. The CSV transcribes the displayed
  values in the cyclic tables for 9–23D and 25–48D. His scalar shell
  inequalities and our earlier counts have independent costs. Here an
  angular contribution from the neighborhood proof and the negative
  triangle contribution in the packing proof are charged together.

The comparisons use the named sources as published. The verifier proves
the new bounds independently of these external decimals. For context,
see the [three-point packing method of Cohn, de Laat and Salmon](https://arxiv.org/abs/2206.15373).
The recent high-dimensional results in [Beyond Cohn–Elkies](https://arxiv.org/abs/2612.31342)
and [A Strict Asymptotic Upper Bound for Unrestricted Sphere Packing](https://hexagonmath.org/pdf/2612.05232v1)
concern asymptotic rates. We found no stronger applicable finite endpoint
for these rows in the sources checked. We make no exhaustive priority claim.
"""


def render():
    lines = [HEADER]
    index = json.loads((HERE / "results.json").read_text())
    prior = json.loads(
        (HERE.parent / "contact_layers_20261225/results.json").read_text()
    )
    assert [r["n"] for r in index] == [*range(12, 24), *range(25, 49)]
    with (HERE / "bounds.csv").open() as src:
        data = list(csv.DictReader(src))
    for r, cited in zip(index, data, strict=True):
        n = r["n"]
        assert int(cited["dimension"]) == n
        for field in ("previous", "upper", "center_upper"):
            assert cited[field] == r[field]
        assert r["previous"] == next(p["upper"] for p in prior if p["dimension"] == n)
        x, y = F(r["upper"]), F(r["previous"])
        assert 0 < x < y <= F(cited["cohn_display"])
        assert x < F(cited["hashimoto_display"])
        assert (not cited["kremer_proposal"]) == (n == 16)
        if n != 16:
            assert x < F(cited["kremer_proposal"])
        assert 0 <= 100 * (1 - x / y) - F(r["percent"]) < F(1, 10**6)
        assert cited["decrease_percent"] == r["percent"]
        proof = json.loads((HERE / "proofs" / f"d{n}.json").read_text())
        assert len(proof["items"]) == int(cited["stars"])
        lines.append(
            f"| [{n}](proofs/d{n}.json) | {r['previous']} | {r['upper']} | {r['percent']}% | {r['center_upper']} |"
        )
    return "\n".join(lines) + "\n" + SOURCES


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    target = HERE / "BOUNDS.md"
    body = render()
    if args.write:
        target.write_text(body)
    assert target.read_text() == body
    print("PASS 36 rows, strict endpoints, previous values and named comparisons")
