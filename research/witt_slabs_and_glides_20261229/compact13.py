"""Exact 72-translate 13D example and comparisons with the Witt examples."""
import argparse
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import tomllib

from compact14 import CODE, HALF_CODE, bits, check, determinant, syndrome

TOML = Path(__file__).with_name('compact13.toml')
BASIS = [[2*int(i == j) for j in range(13)] for i in range(11)] + [
    [1]*12+[0], [F(1, 2)]*12+[1]]


def degrees(code):
    check(len(set(code)) == len(code) == 144)
    check({x ^ 4095 for x in code} == set(code))
    check(min((x ^ y).bit_count() for x, y in combinations(code, 2)) == 4)
    return Counter(314+16*sum((x ^ y).bit_count() == 4 for y in code)
                   for x in code if x < 2048)


def compare():
    rows = [0]+[sum(1 << (((i+j) % 11)+1) for i in (0, 1, 3, 4, 5, 9))
                for j in range(11)]
    old = {x ^ y ^ k for x, y in combinations(rows, 2) for k in (0, 4095)}
    old.update((3 << j) ^ k for j in range(0, 12, 2) for k in (0, 4095))
    ref, new = degrees(old), degrees(CODE)
    check((min(ref), max(ref)) == (874, 1130))
    check(new == {1002: 24, 1066: 48})
    for code in (old, set(CODE)):
        check({h for h in range(4096) if all(x ^ h in code for x in code)}
              == {0, 4095})
    # The old 14D period must preserve its 144-word color. Test its
    # stabilizer modulo the 6 x 6 cell, using the old kernel above.
    periods = []
    for m in range(6):
        for n in range(6):
            if (m-n) % 3:
                continue
            tags = (0, 1, 2)
            for x in range(4096):
                if syndrome(x) != (3*(m % 2) ^ (2*(n % 2))):
                    continue
                if all((x ^ tags[j] ^ tags[(j+n) % 3]) in (0, 4095)
                       for j in range(3)):
                    periods.append((m, n, x))
    check(periods == [(0, 0, 0), (0, 0, 4095)])
    print("PASS 13D. Witt range 874--1130. New degrees:", dict(sorted(new.items())))
    print("PASS old 14D translation group. 2400 orbits.")


def gram():
    return [[int(sum(a*b for a, b in zip(x, y))) for y in BASIS] for x in BASIS]


def make_toml():
    g = gram()
    reps = [[str(F(t, 2)) for t in bits(w)]+['0'] for w in HALF_CODE]
    return ('[dimension_13.compact]\n'
            'name = "13D 72-translate variant with minimum contact count 1002"\n'
            'dimension = 13\nnumber_of_translates = 72\n'
            'squared_center_density = "81/65536"\n'
            'maximum_number_of_contacts = 1066\n\n'
            'gram_matrix = [' + ',\n'.join(map(str, g)) + ']\n\n'
            'translation_vectors = [' + ',\n'.join(map(str, reps)) + ']\n')


def verify_file():
    r = tomllib.loads(TOML.read_text())['dimension_13']['compact']
    check(r['dimension'] == 13 and r['maximum_number_of_contacts'] == 1066)
    g = r['gram_matrix']
    check(g == [[sum(a*b for a, b in zip(x, y)) for y in BASIS] for x in BASIS])
    check(72**2/determinant(g) == F(r['squared_center_density']) == F(81, 65536))
    check(len(r['translation_vectors']) == r['number_of_translates'] == 72)
    words = []
    for v in r['translation_vectors']:
        check(len(v) == 13)
        p = [sum(F(t)*x for t, x in zip(v, col)) for col in zip(*BASIS)]
        check(p[12] == 0 and set(p[:12]) <= {0, 1})
        words.append(sum(int(x) << j for j, x in enumerate(p[:12])))
    check(sorted(words) == HALF_CODE)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--write', action='store_true')
    if parser.parse_args().write:
        TOML.write_text(make_toml())
    verify_file()
    compare()
