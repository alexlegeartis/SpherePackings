"""Read the diagonal cell directly. Python 3.11+, no construction imports."""
from fractions import Fraction as F
from itertools import combinations
from math import lcm, prod
from pathlib import Path
import tomllib


def check(ok):
    if not ok:
        raise ArithmeticError("invalid packing file")


if __name__ == "__main__":
    with Path(__file__).with_name("four.toml").open("rb") as f:
        record = tomllib.load(f)["dimension_11"]["four"]
    gram = record["gram_matrix"]
    check(len(gram) == record["dimension"] == 11)
    check(all(len(row) == 11 and all(x == 0 for j, x in enumerate(row) if i != j)
              for i, row in enumerate(gram)))
    diag = [gram[i][i] for i in range(11)]
    check(min(diag) == 4)
    words = [[F(x) for x in v] for v in record["translation_vectors"]]
    check(len(words) == record["number_of_translates"] == 1154)
    check(all(len(v) == 11 and all(0 <= x < 1 for x in v) for v in words))
    check(F(record["squared_center_density"]) == F(len(words)**2, prod(diag))
          == F(577, 16384)**2)

    d = lcm(*(x.denominator for v in words for x in v))
    points = [tuple(int(d*x) for x in v) for v in words]
    degree = [2*diag.count(4)]*len(words)
    for i, j in combinations(range(len(points)), 2):
        u = [min((x-y) % d, (y-x) % d) for x, y in zip(points[i], points[j])]
        norm = sum(x*x*y for x, y in zip(u, diag))
        check(norm >= 4*d*d)
        if norm == 4*d*d:
            multiplicity = 2**sum(2*x == d for x in u)
            degree[i] += multiplicity
            degree[j] += multiplicity
    check(max(degree) == record["maximum_number_of_contacts"])
    check((min(degree), max(degree), sum(degree)) == (20, 557, 584788))
    print("PASS. Direct TOML check, minimum 2, density 577/16384, contacts 20..557.")
