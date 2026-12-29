"""Cyclic Witt frame, following ../witt_slabs_and_glides_20261229/slabs11.py."""
from itertools import combinations

FULL = 1023
MATCH = [3 << i for i in range(0, 10, 2)]


def check(ok):
    if not ok:
        raise ArithmeticError("failed transverse certificate")


def witt():
    rows = [0] + [sum(1 << ((i+j) % 11) for i in (0, 1, 3, 4, 5, 9))
                  for j in range(11)]
    hexads = {a ^ b ^ m for a, b in combinations(rows, 2) for m in (0, 4095)}
    check(len(hexads) == 132 and all(x.bit_count() == 6 for x in hexads))
    q = sorted(x for x in hexads if x < 1024)
    o = sorted(x & FULL for x in hexads if 1024 <= x < 2048)
    check(len(q) == 30 and len(o) == 36)
    return q, o
