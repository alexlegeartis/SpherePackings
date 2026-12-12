"""Exact 29-dimensional lattice certificate. Python 3.10+, standard library."""
import argparse
from fractions import Fraction as F
import json
from math import isqrt, lcm, prod
from pathlib import Path

HERE = Path(__file__).resolve().parent


def check(ok, message):
    if not ok:
        raise ValueError(message)


def gram():
    data = json.loads((HERE / "inputs.json").read_text())
    g, b = data["G"], data["B"]
    check(len(g) == 26 and len(b) == 3, "row counts")
    check(all(len(row) == 26 and all(type(x) is int for x in row) for row in g+b),
          "input shape or type")
    bg = [[sum(x*y for x, y in zip(v, w)) for w in zip(*g)] for v in b]
    t = [[sum(x*y for x, y in zip(v, w)) + 2*(1 + (i == j))
          for j, w in enumerate(b)] for i, v in enumerate(bg)]
    h = [[4*x for x in row] + [2*v[i] for v in bg] for i, row in enumerate(g)]
    h += [[2*x for x in row] + t[i] for i, row in enumerate(bg)]
    check(h == list(map(list, zip(*h))), "Gram matrix must be symmetric")
    return h


def decompose(h):
    """Factor H = L diag(d) L^T, then clear denominators in each column."""
    n = len(h)
    d = []
    lower = [[F(i == j) for j in range(n)] for i in range(n)]
    for j in range(n):
        pivot = F(h[j][j]) - sum(lower[j][k]**2 * d[k] for k in range(j))
        check(pivot > 0, "positive definiteness")
        d.append(pivot)
        for i in range(j+1, n):
            residual = h[i][j] - sum(lower[i][k] * lower[j][k] * d[k]
                                     for k in range(j))
            lower[i][j] = residual / pivot
    u = [lcm(*(lower[i][j].denominator for i in range(j, n))) for j in range(n)]
    t = [[int(lower[i][j] * u[j]) for i in range(j, n)] for j in range(n)]
    q = [d[j] / u[j]**2 for j in range(n)]
    scale = lcm(*(x.denominator for x in q))
    weights = [int(x*scale) for x in q]
    # Check the final integer identity for every entry.
    for i in range(n):
        for j in range(n):
            check(scale*h[i][j] == sum(weights[k]*t[k][i-k]*t[k][j-k]
                                       for k in range(min(i, j)+1)), "LDL identity")
    return prod(d), scale, weights, t


def short_vectors(scale, weights, t, cap):
    """One sign per pair. Collect a histogram by norm and last-three parity."""
    n = len(t)
    v = [0]*n
    counts = [[0]*8 for _ in range(cap+1)]

    def visit(j, remaining, nonzero):
        row = t[j]
        a = row[0]
        b = sum(row[i]*v[j+i] for i in range(1, len(row)))
        limit = isqrt(remaining // weights[j])
        lo = -((limit+b)//a) if nonzero else 0
        hi = (limit-b)//a
        for x in range(lo, hi+1):
            v[j] = x
            left = remaining - (a*x+b)**2 * weights[j]
            if j:
                visit(j-1, left, nonzero or x != 0)
            else:
                check(left >= 0 and left % scale == 0, "nonintegral leaf")
                mask = sum((v[-3+i] % 2) << i for i in range(3))
                counts[cap-left//scale][mask] += 1

    visit(n-1, scale*cap, False)
    return counts


def verify(h):
    det, scale, weights, t = decompose(h)
    det /= 4**29
    check(det == F(3, 2), "determinant")
    counts = short_vectors(scale, weights, t, 16)
    check(counts[0] == [1] + [0]*7, "origin")
    check(all(sum(r) == 0 for r in counts[1:16]), "shorter nonzero vector")
    shell = [2*x for x in counts[16]]
    check(shell == [117948] + [3920]*6 + [72], "shell by parity")
    return {
        "status": "PASS",
        "kind": "explicit lattice",
        "dimension": 29,
        "method": "A3 layers over Bacher’s 26D lattice",
        "gram_determinant": str(det),
        "minimum_squared": 4,
        "kissing_number": sum(shell),
        "contacts_by_parity": shell,
        "center_density": "sqrt(2/3)",
        "center_density_squared": str(1/det),
        "preceding_center_density_squared": "1/2",
        "cohn_center_density_squared": "1/3"
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gram", action="store_true", help="print the integer Gram H")
    parser.add_argument("--write", action="store_true", help="regenerate results.json")
    args = parser.parse_args()
    h = gram()
    if args.gram:
        print(json.dumps(h))
    else:
        results = verify(h)
        path = HERE / "results.json"
        if args.write:
            path.write_text(json.dumps(results, indent=2, ensure_ascii=False) + "\n")
        check(results == json.loads(path.read_text()), "stored results")
        print(json.dumps(results, indent=2, ensure_ascii=False))
