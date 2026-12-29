"""Exact audit of the six-coset 87D MW92 construction."""
import argparse
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
import json
from pathlib import Path
import sys

from sympy import Matrix, eye, zeros

HERE = Path(__file__).resolve().parent


def verify(research, export):
    sys.path.insert(0, str(research / 'mw92_dual_20261212'))
    sys.path.insert(0, str(research / 'lattice_lower_49_96_20261122'))
    from verify_catalog import ball_squared, float_floor, gain, pi_floor
    # This script is itself named verify.py. Load the shared parent helper explicitly.
    from importlib.util import module_from_spec, spec_from_file_location
    spec = spec_from_file_location('mw92_parent', research / 'mw92_dual_20261212/verify.py')
    previous = module_from_spec(spec)
    spec.loader.exec_module(previous)
    check = previous.check
    g, dual = previous.parent()
    b = Matrix(json.loads((HERE / 'normals.json').read_text()))
    check(b.shape == (5, 92) and all(x.is_Integer for x in b), 'normal labels')
    kernel, right = previous.kernel(b, [0, 1, 4, 8, 9])
    gram = kernel.T*g*kernel
    h = b*dual*b.T
    c = eye(5).col_join(Matrix([[-1]*5]))
    a = 206*eye(3)-22*Matrix.ones(3)
    d = -35*Matrix([[1, 2, 1], [1, 1, 2], [2, 1, 1]])
    check(c*h*c.T == a.row_join(d).col_join(d.T.row_join(a)), 'two triangles')
    det = 47**9 * 79256170980
    check(h.det() == 79256170980 and gram.det(method='domain-ge') == det,
          'coarea and direct determinant')

    labels = [zeros(5, 1)] + [eye(5)[:, j] for j in range(5)]
    normal = 47*h.inv()
    def loss(v):
        return Q((v.T*normal*v)[0])
    losses = Counter(loss(s-t) for s, t in combinations(labels, 2))
    beta = Q(19364, 41211)
    check(losses == {Q(12549, 33740): 3, Q(2606479, 5769540): 6, beta: 6},
          'all fifteen intercoset losses')
    check(0 < beta < 16, 'distinct translates')
    minimum = 16-beta
    contact = eye(92)[:, 6]
    check((contact.T*g*contact)[0] == 16 and b*contact == labels[-1] and
          loss(b*contact) == beta, 'attaining parent vector')
    # Lift each label and subtract its orthogonal component in the normal space.
    projection = dual*b.T*normal/47
    lifts = right-projection
    check(b*lifts == zeros(5) and kernel.T*g*projection == zeros(87, 5), 'projections')
    projected = contact-projection*b*contact
    check((projected.T*g*projected)[0] == minimum, 'attaining projected vector')
    check(all(0 < loss(2*labels[1]-s) < 16 for s in labels), 'nonlattice doubling')
    if export:
        free = [i for i in range(92) if i not in [0, 1, 4, 8, 9]]
        shifts = lifts[free, :]
        check(kernel*shifts == lifts, 'rational shifts in period basis')
        export.write_text(json.dumps(dict(
            gram=[[int(x) for x in row] for row in gram.tolist()],
            motif=[[str(x) for x in shifts*s] for s in labels]))+'\n')

    old_rows = json.loads((research / 'mw92_dual_20261212/results.json').read_text())['rows']
    old_row, = [r for r in old_rows if r['dimension'] == 87 and r['translates'] == 6]
    old = Q(old_row['center_density_squared'])
    old_beta = Q(old_row['maximum_loss'])
    density2 = 36*(minimum/4)**87/det
    check(old == 36*((16-old_beta)/4)**87/(47**9*87853344256) < density2,
          'exact unrestricted comparison')
    vol2 = ball_squared(87, pi_floor())
    return dict(dimension=87, translates=6, kind='periodic nonlattice',
                gram_determinant=str(det), maximum_loss=str(beta), minimum_squared=str(minimum),
                center_density_squared=str(density2), previous_maximum_loss=str(old_beta),
                previous_occupied_density_floor=float_floor(old*vol2, 18),
                occupied_density_floor=float_floor(density2*vol2, 18),
                gain_floor=gain(density2, old, 9))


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
    if json.loads(out.read_text()) != result:
        raise ValueError('stored results')
    print(json.dumps(result, indent=2))
    print('PASS')
