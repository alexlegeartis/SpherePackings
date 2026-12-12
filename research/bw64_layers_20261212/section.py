"""Verify the binary subspace, compute its integral section, and export a Gram."""

import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

from verify import EVEN, check_horizontal, determinant, span, sqrt_floor

HERE = Path(__file__).resolve().parent


def parent(generators):
    """Basis in orthogonal coordinates scaled by 8, with form dot/8."""
    rows = list(generators)
    leading = {}
    for j in range(32):
        h = len(leading)
        pivot = next((i for i in range(h, len(rows)) if rows[i] >> j & 1), None)
        if pivot is None:
            continue
        rows[h], rows[pivot] = rows[pivot], rows[h]
        for i in range(len(rows)):
            if i != h and rows[i] >> j & 1:
                rows[i] ^= rows[h]
        leading[EVEN[j]] = h
    assert len(leading) == 10
    cubes = [[(8 >> (i.bit_count()//2)) if x & i == x else 0
              for x in range(64)] for i in range(64)]
    basis = []
    for i, cube in enumerate(cubes):
        if i in leading:
            label = rows[leading[i]]
            parts = [cubes[t] for j, t in enumerate(EVEN) if label >> j & 1]
            basis.append(list(map(sum, zip(*parts))))
        else:
            basis.append([2*x for x in cube] if i in EVEN else cube)
    return basis


def restrict(basis, indices, last_sign):
    """Kernel of the signed coordinate sum by unimodular operations."""
    def value(row):
        return sum(row[j] for j in indices[:-1]) + last_sign*row[indices[-1]]

    work = list(basis)
    while True:
        j = min((i for i, r in enumerate(work) if value(r)),
                key=lambda i: abs(value(work[i])))
        v = work.pop(j)
        d = value(v)
        for i, r in enumerate(work):
            t = value(r) // d
            if t:
                work[i] = [x - t*y for x, y in zip(r, v)]
        if all(value(row) == 0 for row in work):
            return work, abs(d)
        work.append(v)


def gram(basis):
    a = [[sum(x*y for x, y in zip(v, w)) for w in basis] for v in basis]
    assert all(x % 8 == 0 for row in a for x in row)
    return [[x // 8 for x in row] for row in a]


def volume_floor(n, delta_sq):
    def atan(m, count):
        return sum(Q((-1)**i, (2*i+1)*m**(2*i+1)) for i in range(count))

    pi_lower = 16*atan(5, 28) - 4*atan(239, 9)
    unit = Q(1 if n % 2 == 0 else 2)
    for d in range(2 + n % 2, n+1, 2):
        unit *= 2*pi_lower / d
    z = sqrt_floor(unit**2 * delta_sq, 32)
    assert 10**22 <= z < 10**23
    return str(z)[0]+'.'+str(z)[1:]+'e-10'


def gain(new, prior):
    t = sqrt_floor(new / prior, 10) - 10**10
    assert t > 0
    return f"{t//10**8}.{t%10**8:08d}"


def section(n, dest):
    witness = json.loads((HERE/'section-55.json').read_text())
    assert witness['dimension'] == 55 and 53 <= n <= 55
    g = witness['generators']
    assert len(g) == 10 and all(0 <= v < 2**32 for v in g)
    counts = check_horizontal(span(g))
    basis = parent(g)
    det = determinant(gram(basis))
    assert det == 2**76
    constraints = [([i], 1) for i in range(8)]
    constraints += [([8, 9], 1), ([8, 9], -1), ([10, 11], 1)]
    steps = []
    for indices, sign in constraints[:64-n]:
        basis, step = restrict(basis, indices, sign)
        steps.append(step)
        det = Q(det*8*len(indices), step**2)
    assert len(basis) == n
    assert all(not any(row[:8]) and row[8]+row[9] == 0 for row in basis)
    if n <= 54:
        assert all(row[8] == row[9] == 0 for row in basis)
    if n == 53:
        assert all(row[10]+row[11] == 0 for row in basis)
    a = gram(basis)
    assert determinant(a) == det == 2**76
    j = next(i for i, r in enumerate(a) if r[i] == 16)
    vec = [int(i == j) for i in range(n)]
    delta_sq = Q(4**n, det)
    assert delta_sq == 2**(2*n-76)
    previous = {53: Q(2**34, 27), 54: Q(5, 2)**54 / 3**25, 55: Q(2**35, 3)}[n]
    if dest is not None:
        dest.mkdir(parents=True, exist_ok=True)
        data = dict(gram=a, motif=[['0']*n], minimum_vector=vec)
        (dest / f'packing-{n}-1.json').write_text(json.dumps(data)+'\n')
    row = dict(dimension=n, minimum_squared=16, horizontal_classes=counts,
               coordinate_steps=steps, gram_determinant=str(det),
               center_density_squared=str(delta_sq),
               occupied_density_floor=volume_floor(n, delta_sq),
               gain_over_previous_percent_floor=gain(delta_sq, previous))
    if n == 55:
        printed = Q(5, 2)**55 / (3**25 * Q(2, 3))
        assert previous < printed < 116784**2
        row["gain_over_printed_percent_floor"] = gain(delta_sq, printed)
    return row


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    parser.add_argument('--export', type=Path)
    opt = parser.parse_args()
    result = dict(status='PASS', rows=[section(n, opt.export) for n in (53, 54, 55)])
    path = HERE/'sections.json'
    if opt.write:
        path.write_text(json.dumps(result, indent=2)+'\n')
    assert result == json.loads(path.read_text())
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
