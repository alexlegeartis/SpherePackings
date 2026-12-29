"""Whole hexacode cosets and adjacent layers in dimensions 12 through 16."""
import json
from itertools import product
from pathlib import Path


def check(ok):
    if not ok:
        raise ArithmeticError("hexacode certificate failed")


def mul(x):
    return [0, 2, 3, 1][x]


def encode(a, b, c):
    word = [a, b, c, a ^ b ^ c, a ^ mul(b) ^ mul(mul(c)),
            a ^ mul(mul(b)) ^ mul(c)]
    return sum(x << (2*i) for i, x in enumerate(word))


def support(x):
    return sum(int(bool(x & (3 << (2*i)))) << i for i in range(6))


def transform(weights):
    # For each of six coordinates, use Walsh on the offset, and the
    # nontrivial ternary character averaged over the two possible signs.
    u = [list(row) for row in weights]
    check(len(u) == 64 and all(len(row) == 64 for row in u))
    check(all(type(x) is int and x >= 0 for row in u for x in row))
    for j in range(6):
        for i in range(64):
            h = i ^ (1 << j)
            if i > h:
                continue
            for row in u:
                a, b = row[i], row[h]
                row[i], row[h] = a+b, a-b
            for k in range(64):
                a, b = u[i][k], u[h][k]
                u[i][k], u[h][k] = 2*a+2*b, 2*a-b
    return u


def run():
    code = [encode(*x) for x in product(range(4), repeat=3)]
    check(len(set(code)) == 64 and all((x ^ y) in code for x in code for y in code))
    check(min(support(x).bit_count() for x in code if x) == 4)
    masks = [[support(h ^ (v << 6)) for h in code] for v in range(64)]
    gap = [[t.bit_count()+3*min((x ^ t).bit_count() for x in masks[v])
            for v in range(64)] for t in range(64)]
    cert = json.loads(Path(__file__).with_name('hex_weights.json').read_text())
    check(max(map(max, gap)) == 8)
    check({(t, v) for t, v in product(range(64), repeat=2) if gap[t][v] == 8}
          == {(t, 0) for t in range(64) if t.bit_count() in (2, 5)})
    for d, cap in [(3, 3721), (4, 729), (5, 141), (6, 63), (7, 18)]:
        u = transform(cert[str(d)])
        off = max(u[t][v] for t, v in product(range(64), repeat=2) if gap[t][v] >= d)
        check(off < 0 and 1+u[0][0]//(-off) == cap)
        check(cap*d**6 <= 12**6)
        print("D", d, "at most", cap, "hexacode cosets")
    check((3**6 * 64)*2**6 == 12**6)
    check(8*8**6 < 12**6)
    # At D=4 take every ternary label with offset zero.
    check(min(gap[t][0] for t in range(1, 64)) == 4)
    print("PASS 12D. Cap 1/27 with equality at D=4 and D=12.")

    # Add a two-element height group. Its two Walsh characters have
    # value +1 on the identity and opposite signs across the levels.
    for d, b, limit in [(4,3,1170), (6,5,105)]:
        plus, minus = map(transform, cert[f"{d}/{b}/2"])
        off = max(plus[t][v]+sign*minus[t][v]
                  for sign, bound in [(1,d),(-1,b)]
                  for t,v in product(range(64),repeat=2) if gap[t][v] >= bound)
        check(off < 0 and 1+(plus[0][0]+minus[0][0])//(-off) == limit)
        print("Two sites with costs", d, "and", b, "have at most", limit, "cosets")
    normal_spaces()


def normal_spaces():
    from fractions import Fraction as F
    caps = [46656, 46656, 46656, 3721, 729, 141, 63, 18, 8, 1, 1, 1, 1]
    volume_sq = [1, 1, F(3,4), F(1,2), F(1,4)]
    target_sq = [0, F(9,256)**2, F(25,384)**2/3, F(1,512), F(1,256)]
    for e in range(1,5):
        cases = []
        for d in range(1,13):
            for b in range(d+1):
                t = max(F(1,4),1-F(b,d))
                m = 2*caps[d]
                if b:
                    m = min(m,caps[b])
                if d >= 4 and b >= 3:
                    m = min(m,1170)
                if d >= 6 and b >= 5:
                    m = min(m,105)
                sq = (F(m,2*27)*F(d,12)**6)**2/(volume_sq[e]*(4*t)**e)
                cases.append((sq/target_sq[e], d,b,m,t))
        ratio, d,b,m,t = max(cases)
        check(ratio < 1)
        print("PASS",12+e,"D. Squared relative cap",ratio,"at",d,b,m,t)


if __name__ == "__main__":
    run()
