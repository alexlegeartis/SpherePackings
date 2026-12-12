"""Reconstruct integral Grams, the square-grid motif and a minimum vector."""
import argparse
import json
from pathlib import Path
import subprocess

from flint import fmpz_mat as Z, fmpq_mat as Q

HERE = Path(__file__).resolve().parent

# Use the same height and parity checks before converting to coordinates.
SOURCE = """
const {G, d, a, shortest, inv, gram, mul} = require('./tags.cjs');
const lift = mask => Array.from({length:64},(_,i)=>i<22 ? (mul(mask, inv)>>i)&1 : 0);
const radical = Array.from({length:42},(_,i)=>{
    const v=lift(gram[i+22]);
    v[i+22]=1;
    return v;
});
const {subspace, horizontal, vertical} = require('./witness.json');
const {subspace:S, twicePairings:X} = require('./normals.json');
let fibers=[];
for(let i=0;i<3;i++) for(let j=0;j<3;j++)
    fibers.push(lift([0,...horizontal][i] ^ [0,...vertical][j]).concat([i,j]));
const out={G, d, a, shortest, X, radical, fibers, sections:S.map(lift), square:subspace.map(lift)};
console.log(JSON.stringify(out, (_,v)=>typeof v==='bigint'?Number(v):v));
"""


def integral(a):
    b = Z([[int(x) for x in row] for row in a.tolist()])
    if Q(b) != a:
        raise ValueError('nonintegral conversion')
    return b


def preimage(name):
    rows = data['radical'] + data[name]
    rows += [[2*int(i == j) for j in range(64)] for i in range(64)]
    # Include 2Q. Its image has odd order d in M / <P_i>.
    b = Z((Z(rows)*d).tolist() + [[2*x for x in data['a']]]).hnf()
    b = Z(b.tolist()[:64])
    h = integral(Q(b*g*b.transpose())/(d*d))
    assert h.det() == 2**76
    return b


def reduce_basis(b):
    h = integral(Q(b*g*b.transpose())/(d*d))
    _, t = h.lll(rep='gram', transform=True)
    return t*b, t*h*t.transpose()


def output(n, gram, shortest, motif):
    assert (shortest*gram*shortest.transpose())[0,0] == 16
    out = {'gram': [[int(x) for x in row] for row in gram.tolist()],
           'motif': motif, 'minimum_vector': [int(x) for x in shortest.entries()]}
    (dest / f'packing-{n}-{len(motif)}.json').write_text(json.dumps(out)+'\n')
    print(n, 'period Gram determinant', gram.det(), 'translates', len(motif))


def sections():
    b = preimage('sections')
    x = integral(Q(b*Z(data['X']).transpose())/(2*d))
    rows = json.loads((HERE/'sections.json').read_text())['rows']
    for row in rows:
        n = row['dimension']
        z = Z([v[:64-n] for v in x.tolist()])
        _, u = z.hnf(transform=True)
        a = Z(u.tolist()[64-n:])*b
        assert a*Z(data['X'][:64-n]).transpose() == Z(n,64-n)
        a, gram = reduce_basis(a)
        assert gram.det() == int(row['gram_determinant'])
        y = integral(Q(w*g*a.transpose())*gram.inv()/(d*d))
        assert y*a == w
        output(n, gram, y, [['0']*n])


def square():
    b, h = reduce_basis(preimage('square'))
    j = b.inv()
    y = integral(Q(w)*j)
    gram = Z([r+[0,0] for r in h.tolist()]+[[0]*64+[18,0],[0]*64+[0,18]])
    assert gram.det() == 2**76*18**2
    motif = []
    for row in data['fibers']:
        p = Q([row[:64]])*d*j
        motif.append([str(x) for x in p.entries()]+[str(v)+'/3' for v in row[64:]])
    output(66, gram, Z([y.tolist()[0]+[0,0]]), motif)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory',type=Path)
    dest = parser.parse_args().directory
    dest.mkdir(parents=True,exist_ok=True)
    data = json.loads(subprocess.check_output(['node','-e',SOURCE],cwd=HERE))
    g, d, w = Z(data['G']), data['d'], Z([data['shortest']])
    sections()
    square()
