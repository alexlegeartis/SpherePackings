"""Second evaluation of all anchor minima, eliminating the fixed count first.

Compares cubic polynomials identically by interpolation. This check addresses
the degree-zero algebra only. The interval tests remain in the main replay.
"""

from seven import Mat, Q, L, G, X, json, here, witness, form, energy, harmonic, extra
from math import comb


def expand(poly, n):
    # Triangular expansion, independent of the basis matrix inverse.
    coefficients = [Q(0)] * n
    for i in reversed(range(n)):
        coefficients[i] = poly[i] / L[i][i]
        poly = poly - coefficients[i] * L[i]
    assert not poly
    return coefficients


def dot_quadratic(m, v):
    a = Mat([v])
    return (a * m * a.transpose())[0, 0]


def read(m):
    return Mat([[Q(e) for e in row] for row in m])


def direct_cost(raw, i, name):
    n = [11, 11, 7][i]
    d = n + 4 * (i == 0)
    B = read(raw["B"][i][0])
    adj = list(map(Q, raw["adjust"][i]))
    S = read(raw["spot"][0])
    H = J = None
    ch = [1 + 0 * X, X]
    for _ in range(5):
        ch.append(2 * X * ch[-1] - ch[-2])
    if name and i in (0, 2):
        j = json.loads((here / f"{name}{i}.json").read_text())
        H = read(j["blocks"][0]) / (1000 * j["scale"])
        columns = Mat([expand(p, n) for p in ch])
    if i == 0 and name == "local":
        J = read(json.loads((here / "localized.json").read_text())[0]) / 10**12

    def cost(r):
        first = r[:n]
        val = 10**6 * (
            dot_quadratic(B, first)
            + 2 * sum(a * b for a, b in zip(adj, first))
            + adj[-1]
        )
        if H is not None:
            v = (columns * Mat([first]).transpose()).entries()
            val += dot_quadratic(H, v)
        if i == 0:
            rest = [a - 1 for a in r[:3]] + r[11:]
            val += 10**6 * dot_quadratic(S, rest + [1])
            if J is not None:
                val += dot_quadratic(J, rest)
        return val

    # Finite differences of an exact quadratic give the unrestricted block
    # after deleting the count coordinate.
    zero = [Q(0)] * d
    u = [zero[:j] + [Q(1)] + zero[j + 1 :] for j in range(1, d)]
    c0 = cost(zero)
    base = [cost(v) for v in u]
    D = Mat(
        [
            [
                (cost([a + b for a, b in zip(v, w)]) - x - y + c0) / 2
                for w, y in zip(u, base)
            ]
            for v, x in zip(u, base)
        ]
    )

    def minimum(k, a):
        offset = [Q(k)] + zero[1:]
        t = cost(offset)
        b = Mat(
            [
                [(cost([k] + v[1:]) - t - D[j, j]) / 2 - a[j + 1]]
                for j, v in enumerate(u)
            ]
        )
        opt = offset[:1] + D.solve(-b).entries()
        return k * (cost(opt) - 2 * sum(x * y for x, y in zip(a, opt))) / 6

    return d, minimum


def check():
    data = json.loads((here / "coeff.json").read_text())
    weights = json.loads(witness.read_text())
    tests = 0
    for name in ("", "nested", "local"):
        for i in range(3):
            d, fixed = direct_cost(data, i, name)
            data0 = form(i, name)
            rows = [([Q(0)] * d, energy(data0), lambda n: 0)]
            if name:
                y = list(map(Q, weights[name]["y"][i]))
                w = expand(sum(a * b for a, b in zip(y, G[1:])), len(y) + 1)
                rows.append(
                    (w + [Q(0)] * (d - len(w)), harmonic(i, data0, y), lambda n: 0)
                )
            if name == "local" and i == 0:
                for cap, w, g in weights[name]["lp"]:
                    w = list(map(Q, w))
                    g = list(map(Q, g))

                    def pair(n, v=w, c=g):
                        return (
                            n * sum(v[:11]) / 3 + comb(n, 2) * c[0] - n * sum(c[1:]) / 2
                        )

                    rows.append((w, extra(data0, cap, w, g), pair))
            for w, target, pair in rows:
                # The four evaluations test the algebra as polynomial identities.
                # Coverage of admissible counts is checked separately by seven.py.
                for k in (3, 70, 127, 139):
                    assert fixed(k, w) + pair(k) == target(k)
                tests += 1
            print(name or "plain", "shell", i, "cubic identities", len(rows))
    assert tests == 17
    print("PASS 17 exact anchor identities")


if __name__ == "__main__":
    check()
