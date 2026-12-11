"""Compare the local table with a checkout of Kremer's pinned proof pack."""

import argparse
import csv
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from verify import HERE, KREMER

REVISION = "ce0972911c3149c4efeb72734eaef8a7f498ef2e"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("checkout", type=Path)
    args = parser.parse_args()
    rev = subprocess.check_output(
        ["git", "-C", str(args.checkout), "rev-parse", "HEAD"], text=True
    ).strip()
    assert rev == REVISION
    src = args.checkout / "sphere-packing-upper-bounds"
    with (src / "replay_endpoints.tsv").open() as f:
        records = {
            int(x["dimension"]): x
            for x in csv.DictReader(f, delimiter="\t")
            if x["kind"] == "proposal"
        }
    assert sorted(records) == list(KREMER)
    rows = {x["dimension"]: x for x in json.loads((HERE / "results.json").read_text())}
    for n, t in records.items():
        row = rows[n]
        assert row["baseline"] == t["density_upper"]
        assert (
            row["baseline_sha256"]
            == t["sha256"]
            == sha256((src / t["certificate"]).read_bytes()).hexdigest()
        )
        binary = Fraction(float.fromhex(t["density_binary64"]))
        assert binary == Fraction(row["baseline_binary_exact"])
        assert Fraction(row["density_upper"]) < min(
            binary, Fraction(t["density_upper"])
        )
        assert Fraction(row["center_upper"]) < Fraction(
            float.fromhex(t["center_binary64"])
        )
    print("PASS 37 proposal rows, hashes, density and center-density comparisons")


if __name__ == "__main__":
    main()
