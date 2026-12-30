"""Minimize the two scalar origin charges on a fixed integer grid."""
import json
import sys
from pathlib import Path

from flint import fmpq_mat


def tighten(record):
    assert "occupancy" not in record
    for key in ["forms", "classes"]:
        matrix = record[key][0]
        v = fmpq_mat([matrix[0][1:]])
        block = fmpq_mat([row[1:] for row in matrix[1:]])
        lower = (v * block.inv() * v.transpose())[0, 0]
        value = int(lower.floor()) + 1
        assert value <= matrix[0][0]
        matrix[0][0] = value
    return record


if __name__ == "__main__":
    for name in sys.argv[1:]:
        data = tighten(json.loads(Path(name).read_bytes()))
        out = Path("joint") / f"n{data['n']}.json"
        out.write_text(json.dumps(data) + "\n")
