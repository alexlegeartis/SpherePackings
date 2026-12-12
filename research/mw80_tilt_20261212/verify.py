"""Verify the MW80 shifts and construct the exact Gram matrices in 81D and 82D."""
import argparse
from fractions import Fraction
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tarfile
import tempfile

from prepare import ARCHIVE, HERE, Matrix, Q, Z, check, identities, nearest, prepare

sys.path.insert(0, str(HERE.parent / 'lattice_lower_49_96_20261122'))
from verify_catalog import ball_squared, float_floor, gain, pi_floor  # noqa: E402


def verify_parent(tmp):
    # Reuse the exact polynomial and intersection checks on the generating sections.
    with tarfile.open(ARCHIVE, 'r:gz') as archive:
        for name in ('geometry.npz', 'unitaries80.json'):
            (tmp / name).write_bytes(archive.extractfile(name).read())
    script = ARCHIVE.parent / 'verify_parent.py'
    subprocess.run([sys.executable, str(script)], cwd=tmp, check=True)


def check_box(tmp, g, bases, shift, threshold, exe, nt, exact):
    path = tmp / 'bounds.txt'
    prepare(path, shift, threshold)
    with path.open('rb') as stream:
        r = subprocess.run([str(exe)], stdin=stream, stdout=subprocess.PIPE,
                           stderr=subprocess.PIPE, check=True,
                           env={**os.environ, 'OMP_NUM_THREADS': str(nt)})
    info = r.stderr.decode()
    print(info, file=sys.stderr, end='')
    prim = re.findall(r'side (\d) primary nodes (\d+) keys (\d+)', info)
    sec = re.findall(r'side (\d) secondary nodes (\d+) survivors (\d+)', info)
    check([x[0] for x in prim] == [x[0] for x in sec] == ['0','1'], 'incomplete search')
    lines = r.stdout.decode().splitlines()
    check(len(lines) == sum(int(x[2]) for x in sec), 'truncated output')

    # Match the reductions in prepare.py. Both subtracted terms are integral.
    reduced = shift
    for b in bases:
        c = 2*shift*g*b.transpose()*(b*g*b.transpose()).inv()
        reduced -= Matrix([[nearest(x/2) for x in c.entries()]])*b
    survivor = set()
    tight = []
    for line in lines:
        x = tuple(map(int, line.split()))
        check(len(x) == 80, 'candidate length')
        if x in survivor:
            continue
        survivor.add(x)
        u = Z([list(x[:40])])*bases[0] + Z([list(x[40:])])*bases[1]
        check(all(int(v)%2 == 0 for v in u.entries()), 'glue parity')
        point = Matrix(u)/2 + reduced
        d2 = (point*g*point.transpose())[0,0]
        check(d2 >= threshold, 'shorter vector')
        if d2 == threshold:
            tight.append(point.tolist()[0])
    if exact:
        # Check that the contacts affinely span the parent space.
        check(len(tight) >= 81, 'too few contacts')
        ext = Matrix([row+[1] for row in tight])
        check(ext.rank() == 81, 'affine rank of contacts')
    return {'threshold': str(threshold),
            'primary_keys': [int(x[2]) for x in prim],
            'primary_nodes': [int(x[1]) for x in prim],
            'secondary_nodes': [int(x[1]) for x in sec],
            'leaves': len(lines), 'distinct_leaves': len(survivor),
            'contacts_at_threshold': len(tight)}


def lattices(g, delta, j, h, export):
    result = []
    for n in (81,82):
        k = n-80
        tail = [[h]] if k == 1 else [[h,-h/2],[-h/2,h]]
        vectors = Matrix((delta.tolist() + (delta*j).tolist())[:k])
        cross = g*vectors.transpose()
        base = Matrix(g)
        corner = vectors*cross + Matrix(tail)
        full = Matrix([a+b for a,b in zip(base.tolist(),cross.tolist())] +
                      [a+b for a,b in zip(cross.transpose().tolist(),corner.tolist())])
        det = full.det()
        check(det == 41**12*(h if k == 1 else 3*h*h/4), 'lift determinant')
        if export:
            export.mkdir(parents=True, exist_ok=True)
            out = [[str(z) for z in row] for row in full.tolist()]
            (export / f'gram-{n}.json').write_text(json.dumps(out)+'\n')
        center = Fraction(7,2)**n / Fraction(str(det))
        prev = (Fraction(7,2)**81 / (4*41**12) if k == 1 else Fraction(2**82,3))
        check(center > prev, 'lower bound comparison')
        result.append({'dimension': n, 'minimum_squared': 14,
                       'gram_determinant': str(det),
                       'center_density_squared': str(center),
                       'preceding_center_density_squared': str(prev),
                       'gain_floor': gain(center,prev,8),
                       'occupied_density_floor': float_floor(center*ball_squared(n,pi_floor()),18)})
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--threads', type=int, default=min(16, os.cpu_count() or 1))
    parser.add_argument('--write', action='store_true')
    parser.add_argument('--export', type=Path)
    args = parser.parse_args()
    check(args.threads >= 1, 'thread count')
    check(__debug__ and not os.getenv('PYTHONOPTIMIZE'), 'enable Python assertions')
    data, g, bases = identities()
    rotation = Z(data['rotation'])
    identity = Z([[int(i == j) for j in range(80)] for i in range(80)])
    check(rotation*g*rotation.transpose() == g, 'parent isometry')
    check(rotation*rotation+rotation+identity == Z(80,80), 'rotation identities')
    w = json.loads((HERE / 'shift.json').read_text())
    delta = Matrix([w['shift']])/w['den']
    target = Q(w['target'])
    h = 14-target
    check(4*h >= 14 and 3*h+5 >= 14, 'longer tail distances')

    with tempfile.TemporaryDirectory() as root:
        path = Path(root)
        verify_parent(path)
        exe = path / 'enumerate'
        subprocess.run(['g++', '-O3', '-std=c++20', '-march=native', '-fopenmp',
                        str(HERE / 'enumerate.cpp'), '-o', str(exe)], check=True)
        a = check_box(path, g, bases, delta, target, exe, args.threads, True)
        b = check_box(path, g, bases, delta-delta*rotation, Q(5), exe, args.threads, False)
    table = lattices(g, delta, rotation, h, args.export)
    out = json.dumps({'status': 'PASS', 'vertical_squared': str(h),
                      'unit_test': a, 'norm_three_test': b, 'rows': table},indent=2)+'\n'
    if args.write:
        (HERE / 'results.json').write_text(out)
    print(out,end='')


if __name__ == '__main__':
    main()
