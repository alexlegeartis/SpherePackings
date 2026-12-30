"""Upper witnesses for the whole 47 by 47 plane of MW92. Python stdlib only."""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent / "mw92_cyclic_93_96_20261128" / "verify93.cjs"
literal, _ = json.JSONDecoder().raw_decode(PARENT.read_text().split("const literal=", 1)[1])
basis = [[(int(i), int(w)) for i, w in row["binaryBasis"]] for row in literal["baseGenerators"]]
p = literal["paley"]
N = 47


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def code(a, j):
    bits = sum((x & 1) << i for i, x in enumerate(a))
    for k, word in basis[j]:
        if bits >> k & 1:
            bits ^= word
    check(bits == 0, "code membership")


def conv(a, b):
    return [sum(x*b[(j-i) % N] for i, x in enumerate(a)) for j in range(N)]


def contact(a, b):
    check(sum(x*x for x in a+b) == 48, "norm")
    label = []
    for j, v in enumerate([a, b]):
        check(sum(v) == 0 and len(v) == N, "arm")
        code(v, j)
        m1, m2, m3 = [sum(i**k*x for i, x in enumerate(v)) % N for k in (1, 2, 3)]
        check(m1 == m2 == 0, "moments")
        label.append(m3)
    h = [x-2*y for x, y in zip(conv(p, a), b)]
    check(all(x % 4 == 0 for x in h), "glue integrality")
    code([x//4 for x in h], 1)
    return tuple(label)


def perm(v, k, shift, sign):
    u = [0]*N
    for j, x in enumerate(v):
        u[(k*(j-shift)+shift) % N] = sign*x
    return u


def main():
    for j, rows in enumerate(basis):
        for _, w in rows:
            code([(w >> ((i-1) % N)) & 1 for i in range(N)], j)
    lines = json.loads((HERE / "contacts.json").read_text())
    check(len(lines) == 48, "lines")
    seen = set()
    for i, line in enumerate(lines):
        raw = [[int(x)-4 for x in row] for row in line]
        for k in sorted({i*i % N for i in range(1, N)}):
            for sign in (-1, 1):
                a, b, c, d = [perm(v, k, 16*(j % 2), sign) for j, v in enumerate(raw)]
                x = contact(a, b)
                check(contact(c, d) == x, "unequal classes")
                check((x[0] == i*x[1] % N if i < N else x[1] == 0), "line")
                check(conv(a, d) != conv(b, c), "orbit span")
                seen.add(x)
    check(seen == {(i, j) for i in range(N) for j in range(N)} - {(0, 0)}, "coverage")
    print(len(seen), "nonzero classes, two length-squared 12 orbits spanning dimension 92 each pair")


if __name__ == "__main__":
    main()
