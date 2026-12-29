"""Read the periodic JSON files and count contacts without an opposite partner."""
from argparse import ArgumentParser
from collections import Counter
from itertools import product
import json
from pathlib import Path


def unpaired(file):
    data = json.loads(file.read_text())
    n = data["dimension"]
    k = n-40
    labels = {tuple(t[40:]): t[:40] for t in data["translations_times_3"]}
    if set(labels) != set(product(range(3), repeat=k)):
        raise ValueError(f"{file} needs one center at each site residue")

    # The full contact counts and the three interlayer multiplicities are
    # established in verify.py. Here only the reflection test is needed.
    numbers = []
    for p, color in labels.items():
        total, missed = 1092000, 0
        for v in product(range(-4, 5), repeat=k):
            q = sum(x*x for x in v) + (v[0]*v[1] if k == 2 else 0)
            if q not in (1, 3, 9):
                continue
            multiplicity = {1:116235, 3:495, 9:1}[q]
            total += multiplicity
            a, b = [labels[tuple((x+s*y)%3 for x, y in zip(p, v))] for s in (-1, 1)]
            if any((x+y-2*z)%3 for x, y, z in zip(a, b, color)):
                missed += multiplicity
        if data["kissing_number"] != total:
            raise ValueError(f"{file} unexpected shell size")
        numbers.append(missed)
    kind = (n, data["centers_per_primitive_cell"])
    expected = {(41, 3): [232470]*3, (42, 3): [697410]*9,
                (42, 9): [0]+[464940]*6+[697410]*2}
    if sorted(numbers) != expected[kind]:
        raise ValueError(f"{file} unexpected antipodal profile")
    return kind, tuple(sorted(Counter(numbers).items()))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("folder", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent/"examples")
    folder = parser.parse_args().folder
    profiles = Counter(unpaired(file) for file in folder.glob("4[12]-*.json"))
    if not profiles:
        raise ValueError("No periodic files found")
    for (kind, profile), count in sorted(profiles.items()):
        print(f"{kind[0]}D, {kind[1]} centers per primitive cell, {count} files, "
              f"unpaired counts in the displayed cell {dict(profile)}")
