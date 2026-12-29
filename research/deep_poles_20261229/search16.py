"""Repeat the last 16D sampled SDP. The exact proofs do not use this script."""

import argparse
from pathlib import Path

import sixteen
import local_search
import numpy as np


def repeat(upstream, output):
    row, doc, _ = sixteen.inputs()
    local_search.NECK = doc["neck"] / 10**6
    local_search.BLOCKS = len(doc["G"])
    extra = local_search.BLOCKS - len(local_search.SCALE)
    local_search.SCALE = np.r_[local_search.SCALE, np.full(extra, 3.)]
    local_search.repeat(upstream, output, package=sixteen.DATA, digest=row["files"]["claim.json"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sp2", type=Path, required=True)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    repeat(args.sp2, args.output)
