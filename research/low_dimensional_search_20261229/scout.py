"""Replay a finite Leech-section search. All large temporaries stay outside the tree."""
import argparse
from pathlib import Path
import subprocess
import tempfile
import numpy as np
from section18 import shell


def matrices(k):
    if k == 1:
        for i in range(4,202,2):
            yield np.array([[i]])
    elif k == 2:
        for a in range(4,42,2):
            for b in range(a//2+1):
                for c in range(a,42,2):
                    yield np.array([[a,b],[b,c]])
    else:
        for line in Path(__file__).with_name('normals.txt').read_text().splitlines():
            if len(line) != k*(k-1)//2:
                continue
            g = 2*np.eye(k,dtype=int)
            g[np.triu_indices(k,1)] = [int(x)-2 for x in line]
            yield g+g.T


def run(binary, ranks):
    with tempfile.TemporaryDirectory() as td:
        if max(ranks) >= 3:
            np.array(list(shell()),np.int8).tofile(Path(td)/'shell')
        for k in ranks:
            args = [1.16,.999999,0,300000] if k <= 2 else [1.12,.99999,2,100000]
            with tempfile.TemporaryFile(mode='w+') as f:
                for i,g in enumerate(matrices(k)):
                    det = round(np.linalg.det(g))
                    adj = np.rint(det*np.linalg.inv(g)).astype(int)
                    if not (0 < det < 65536 and (g @ adj == det*np.eye(k)).all()):
                        raise ArithmeticError("invalid normal form")
                    print(i,k,det,*g.flat,*adj.flat,file=f)
                f.seek(0)
                print("Ambient dimension",24-k,flush=True)
                subprocess.run([binary,str(k),*map(str,args)], cwd=td,stdin=f,check=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable',type=Path)
    parser.add_argument('ranks',nargs='*',type=int)
    cli = parser.parse_args()
    if any(k not in range(1,8) for k in cli.ranks):
        parser.error("normal rank must be 1 through 7")
    run(cli.executable.resolve(), cli.ranks or list(range(1,8)))
