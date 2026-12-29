"""Generate and verify short runs in the 11D equality family."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import sys

from frame import MATCH, check, witt

Q, O = witt()
D = 1000
FOUR = ((-585, 1), (1406, -195), (3361, 230), (5292, -293))


def piece(left, middle, right):
    """Orient with the first even row at zero. Units are 1/1000."""
    l, r = int(left == 5), int(right == 5)
    m = 4*(l+r)
    check(m in (4, 8))
    points = []

    def add(word, z, offset=0):
        v = [((word >> i) & 1)*D for i in range(10)]
        v[0] += offset
        points.append((tuple(v), z))

    for i in range(m):
        for j in Q + MATCH[5-middle:]:
            add(j, 2*i*D)
        for j in O:
            add(j, (2*i+1)*D)
        if middle == 4 and i+1 < m:
            add(2, (2*i+1)*D)

    for z, t in FOUR:
        if l:
            add(1023, z, t)
        if r:
            add(1023, (2*m-2)*D-z, t)
    add(1023 ^ 2, (8*l-1)*D)
    check(len(points) == 72*m + (middle == 5))
    check(all(-D <= z <= (2*m-1)*D for _, z in points))
    return points, 2*m*D


def shift(points, height, flip):
    return [(tuple((x+flip*D) % (2*D) for x in p), z+height)
            for p, z in points]


def contacts(a, b):
    p, z = a
    q, w = b
    if abs(z-w) > 2*D:
        return 0
    diff = [(x-y+D) % (2*D)-D for x, y in zip(p, q)]
    norm = (z-w)**2 + sum(x*x for x in diff)
    check(norm >= 4*D*D)
    return 2**diff.count(-D) if norm == 4*D*D else 0


def local():
    # The all-ones translation exchanges signs and is an isometry.
    pieces = {}
    for triple in product((4, 5), repeat=3):
        if triple[0] == triple[2] == 4:
            continue
        p, h = pieces[triple] = piece(*triple)
        for a, b in combinations(p, 2):
            contacts(a, b)
    edges = 0
    for word in product((4, 5), repeat=4):
        if word[:3] in pieces and word[1:] in pieces:
            p, h = pieces[word[:3]]
            q, _ = pieces[word[1:]]
            for a, b in product(p, shift(q, h, 1)):
                contacts(a, b)
            edges += 1
    print(f"PASS. {len(pieces)} run types, {edges} ordered joins.")


def periodic(word):
    points, height = [], 0
    for i, size in enumerate(word):
        p, h = piece(word[i-1], size, word[(i+1) % len(word)])
        points.extend(shift(p, height, i % 2))
        height += h
    flip = len(word) % 2
    check(F(len(points)*D, 1024*height) == F(577, 16384))
    check(height > 2*D)
    # Normalize into one axial period before checking both wraps.
    reduced = []
    for p, z in points:
        k = z // height
        reduced.extend(shift([(p, z)], -k*height, (k*flip) % 2))
    reduced.sort(key=lambda t: (t[1], t[0]))
    others = [shift(reduced, j*height, abs(j)*flip) for j in (-1, 0, 1)]
    degrees = [20]*len(points)
    for i, j in combinations(range(len(points)), 2):
        c = sum(contacts(reduced[i], copy[j]) for copy in others)
        degrees[i] += c
        degrees[j] += c
    hist = Counter(degrees)
    print(f"{word}, {len(points)} sites, height {height//D}, "
          f"contacts {min(hist)}..{max(hist)}, sum {sum(degrees)}.")
    return reduced, height, (min(hist), max(hist), sum(degrees))


def export(points, height, stats):
    check(height == 32*D)
    gram = [[int(i == j)*(4 if i < 10 else 1024) for j in range(11)]
            for i in range(11)]
    vectors = [[str(F(x, 2*D)) for x in p] + [str(F(z, height))]
               for p, z in points]
    # The first listed point is the origin of the exported cell.
    first = list(map(F, vectors[0]))
    vectors = [[str((F(x)-y) % 1) for x, y in zip(v, first)] for v in vectors]
    lines = [
        "[dimension_11.four]",
        'name = "Four even rows per run"',
        "dimension = 11",
        f"number_of_translates = {len(points)}",
        'squared_center_density = "332929/268435456"',
        f"maximum_number_of_contacts = {stats[1]}",
        "",
        "gram_matrix = [" + ",\n".join(map(str, gram)) + "]",
        "",
        "translation_vectors = [" + ",\n".join(map(str, vectors)) + "]",
    ]
    content = "\n".join(lines)+"\n"
    path = Path(__file__).with_name("four.toml")
    if sys.argv[1:] == ["--write"]:
        path.write_text(content)
    check(path.read_text() == content)


if __name__ == "__main__":
    local()
    check(periodic((5,))[2] == (20, 558, 292534))
    points, height, stats = periodic((5, 4, 4, 5))
    check(stats == (20, 557, 584788))
    # The counts distinguish all nontrivial vertical shifts.
    counts = Counter(z for p, z in points)
    check(counts[0] == 35 and 1 in counts.values())
    check(not any(all(counts[(z+h) % height] == c for z, c in counts.items())
                  for h in counts if h != 0 and counts[h] == counts[0]))
    export(points, height, stats)
    print("PASS. four.toml matches the checked coordinates up to translation.")
