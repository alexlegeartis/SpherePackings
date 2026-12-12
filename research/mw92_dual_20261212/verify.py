"""Reconstruct the projected packings and lattices. Python 3, NumPy, SymPy."""
import argparse
from fractions import Fraction as Q
import hashlib
from itertools import combinations
import json
from pathlib import Path
import sys

import numpy as np
from sympy import Matrix, eye, zeros

HERE = Path(__file__).resolve().parent
RESEARCH = HERE.parent
SOURCE = RESEARCH / 'mw92_sections_20261115/parent_certificate.npz'
ARCHIVE = RESEARCH / 'lattice_lower_49_96_20261122'
sys.path.insert(0, str(ARCHIVE))
from verify_catalog import ball_squared, float_floor, gain, pi_floor  # noqa: E402


def check(ok, message):
    if not ok:
        raise ValueError(message)


def parent():
    digest = '3c2a8629853cbd3f4ac37ad128a04b8a4c21db67a41888fed766ae840e0013f0'
    check(hashlib.sha256(SOURCE.read_bytes()).hexdigest() == digest, 'parent archive')
    with np.load(SOURCE, allow_pickle=False) as data:
        g = Matrix(data['G'].tolist())
    check(g.shape == (92, 92) and g == g.T and g.det(method='domain-ge') == 47**14,
          'parent Gram')
    dual = 47*g.inv(method='DM')
    check(all(x.is_Integer for x in dual) and g*dual == 47*eye(92), 'scaled inverse')
    return g, dual


def kernel(b, cols):
    """Split the integer coordinate lattice using a unimodular minor."""
    k = b.rows
    check(len(cols) == k and len(set(cols)) == k and 0 <= min(cols) <= max(cols) < 92,
          'minor columns')
    minor = b[:, cols]
    check(abs(minor.det()) == 1, 'unit minor')
    right = zeros(92, k)
    inverse = minor.inv()
    for i, j in enumerate(cols):
        right[j, :] = inverse[i, :]
    free = [j for j in range(92) if j not in cols]
    basis = eye(92)[:, free] - right*b[:, free]
    check(b*right == eye(k) and b*basis == zeros(k, len(free)), 'integer splitting')
    whole = basis.row_join(right)
    check(all(x.is_Integer for x in whole) and abs(whole.det(method='domain-ge')) == 1,
          'primitivity')
    return basis, right


def simplex(k):
    return [zeros(k, 1)] + [eye(k)[:, j] for j in range(k)]


def loss(normal, v):
    return Q((v.T*normal*v)[0])


def previous(n, lattice):
    """Read the pre-search certificates separately from the active catalogs."""
    if lattice:
        data = json.loads((ARCHIVE / 'mw92_bare_results.json').read_text())
        record, = (r for r in data['rows'] if r['dimension'] == n)
        return Q(record['center_density_squared'])
    if n in (88, 89):
        base = RESEARCH / 'packing_release8590_20261117/packing_resume_20261117'
        path, = base.glob(f'candidate*_n{n}_frozen_verified.json')
        return Q(json.loads(path.read_text())['density_squared'])
    if n == 86:
        path = RESEARCH / 'mw92_small_simplexes_20261122/band_winner86.json'
    elif n == 87:
        path = RESEARCH / 'mw92_87d_six_bank_20261129/witness.json'
    else:
        raise ValueError('missing reference')
    data = json.loads(path.read_text())
    k = 92-n
    h = Matrix(data['K'])
    normal = 47*h.inv()
    labels = [Matrix(x) for x in (data['L'] if n == 86 else data['labels'])]
    beta = max(loss(normal, x-y) for x, y in combinations(labels, 2))
    return len(labels)**2 * ((16-beta)/4)**n / (47**(14-k) * int(h.det()))


def verify(entry, g, dual, export):
    n, t = entry['dimension'], entry['translates']
    k = 92 - n
    b = Matrix(entry['normal_rows'])
    check(0 < k <= 6 and b.shape == (k, 92) and all(x.is_Integer for x in b),
          'normal coordinates')
    check(t in (1, k+1), 'translate count')
    basis, right = kernel(b, entry['unit_minor'])
    gram = basis.T*g*basis
    h = b*dual*b.T
    normal = 47*h.inv()
    det = int(h.det()) * 47**(14-k)
    check(gram.det(method='domain-ge') == det, 'direct period determinant')
    labels = simplex(k)[:t]
    pair_losses = [loss(normal, x-y) for x, y in combinations(labels, 2)]
    check(all(0 < f < 16 for f in pair_losses), 'distinct translates')
    if t > 1:
        check(all(0 < loss(normal, 2*labels[1]-s) < 16 for s in labels),
              'nonlattice doubling test')
    beta = max(pair_losses, default=Q())
    minimum = 16-beta
    v = Matrix(entry['contact'])
    check(v.shape == (92, 1) and all(x.is_Integer for x in v), 'contact vector')
    check((v.T*g*v)[0] == 16, 'parent contact')
    label = b*v
    check(any(label == x-y for x in labels for y in labels), 'contact labels')
    check(loss(normal, label) == beta, 'maximum loss attained')
    projected = v-dual*b.T*normal*label/47
    check(b*projected == zeros(k, 1) and (projected.T*g*projected)[0] == minimum,
          'projected contact')
    density2 = t*t*(minimum/4)**n/det
    old = previous(n, t == 1)
    check(density2 > old, 'density comparison')
    if export is not None:
        # Project the e_i representatives and write standard coordinates
        # relative to the period basis. The kernel basis is the identity on free rows.
        lifts = right - dual*b.T*normal/47
        free = [i for i in range(92) if i not in entry['unit_minor']]
        shifts = lifts[free, :]
        check(basis*shifts == lifts, 'projected coordinates')
        out = {'gram': [[int(x) for x in r] for r in gram.tolist()],
               'motif': [[str(x) for x in shifts*y] for y in labels]}
        export.mkdir(exist_ok=True, parents=True)
        (export / f'packing-{n}-{t}.json').write_text(json.dumps(out)+'\n')
    return {
        'dimension': n, 'translates': t,
        'kind': 'audited lattice section' if t == 1 else 'periodic nonlattice',
        'scaled_normal_gram': [[int(x) for x in r] for r in h.tolist()],
        'scaled_normal_determinant': str(h.det()),
        'gram_determinant': str(det),
        'maximum_loss': str(beta), 'minimum_squared': str(minimum),
        'center_density_squared': str(density2),
        'preceding_center_density_squared': str(old),
        'gain_floor': gain(density2, old, 6),
        'occupied_density_floor': float_floor(density2*ball_squared(n, pi_floor()), 18)
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true', help='regenerate results.json')
    parser.add_argument('--export', type=Path, help='export Gram matrices and motif coordinates')
    args = parser.parse_args()
    g, dual = parent()
    rows = []
    for item in json.loads((HERE / 'witnesses.json').read_text()):
        x = verify(item, g, dual, args.export)
        print(x['dimension'], x['kind'], x['gain_floor'], x['occupied_density_floor'])
        rows.append(x)
    check(sorted((x['dimension'], x['translates']) for x in rows) ==
          [(86, 1), (86, 7), (87, 1), (87, 6), (88, 1), (89, 1), (89, 4)], 'row coverage')
    path = HERE / 'results.json'
    result = {'status': 'PASS', 'rows': rows}
    if args.write:
        path.write_text(json.dumps(result, indent=2)+'\n')
    check(result == json.loads(path.read_text()), 'stored results')
    print('PASS')


if __name__ == '__main__':
    main()
