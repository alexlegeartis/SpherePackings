"""Verify the 89-dimensional MW92 section using only exact arithmetic."""
import argparse
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
from sympy import Matrix, eye, zeros

HERE = Path(__file__).resolve().parent


def check(ok, message):
    if not ok:
        raise ValueError(message)


def verify(research, export):
    sys.path.insert(0, str(research / 'lattice_lower_49_96_20261122'))
    from verify_catalog import ball_squared, float_floor, gain, pi_floor

    src = research / 'mw92_sections_20261115/parent_certificate.npz'
    check(hashlib.sha256(src.read_bytes()).hexdigest() ==
          '3c2a8629853cbd3f4ac37ad128a04b8a4c21db67a41888fed766ae840e0013f0',
          'MW92 certificate bytes')
    with np.load(src, allow_pickle=False) as data:
        g = Matrix(data['G'].tolist())
    check(g.shape == (92, 92) and g == g.T and g.det(method='domain-ge') == 47**14,
          'parent Gram')
    b = Matrix(json.loads((HERE / 'normals.json').read_text()))
    check(b.shape == (3, 92) and all(x.is_Integer for x in b), 'normal labels')
    cols = [0, 9, 15]
    minor = b[:, cols]
    check(abs(minor.det()) == 1, 'surjective labels')
    free = [i for i in range(92) if i not in cols]
    right = eye(92)[:, cols] * minor.inv()
    kernel = (eye(92) - right*b)[:, free]
    check(b*right == eye(3) and b*kernel == zeros(3, 89), 'kernel and lifts')
    full = kernel.row_join(right)
    check(all(x.is_Integer for x in full) and abs(full.det(method='domain-ge')) == 1,
          'integral splitting')
    h = 47*b*g.inv(method='DM')*b.T
    fourth = Matrix([[1, 0, 0], [0, 1, 0], [0, 0, 1], [-1, -1, -1]])
    check(fourth*h*fourth.T == Matrix([[184, -70, -44, -70],
                                       [-70, 184, -70, -44],
                                       [-44, -70, 184, -70],
                                       [-70, -44, -70, 184]]), 'disphenoid')
    gram = kernel.T*g*kernel
    det = 47**11 * 3638880
    check(h.det() == 3638880 and gram.det(method='domain-ge') == det,
          'coarea and direct determinant')
    check(b[:, 1] == zeros(3, 1) and g[1, 1] == 16, 'attaining vector')
    if export:
        export.write_text(json.dumps([[int(x) for x in row] for row in gram.tolist()])+'\n')

    old_rows = json.loads((research / 'mw92_dual_20261212/results.json').read_text())['rows']
    old = {r['translates']: Fraction(r['center_density_squared'])
           for r in old_rows if r['dimension'] == 89}
    density2 = Fraction(4**89, det)
    check(old[1] == Fraction(4**89, 47**11*3691592) and old[1] < density2 < old[4],
          'lattice-only comparison')
    vol2 = ball_squared(89, pi_floor())
    return dict(dimension=89, kind='audited lattice section', minimum_squared=16,
                gram_determinant=str(det), center_density_squared=str(density2),
                preceding_lattice_density_floor=float_floor(old[1]*vol2, 18),
                occupied_density_floor=float_floor(density2*vol2, 18),
                lattice_gain_floor=gain(density2, old[1], 9),
                unrestricted_density_floor=float_floor(old[4]*vol2, 18))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--research', type=Path, default=HERE.parent)
    parser.add_argument('--export', type=Path)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    result = verify(args.research, args.export)
    out = HERE / 'results.json'
    if args.write:
        out.write_text(json.dumps(result, indent=2)+'\n')
    check(json.loads(out.read_text()) == result, 'stored results')
    print(json.dumps(result, indent=2))
    print('PASS')
