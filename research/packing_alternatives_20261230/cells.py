"""Upper bounds for 122 specific checksum partitions and syndrome maps."""
from collections import Counter
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from levels import HERE, SLOPES, tables, distance_table


def main():
    if not __debug__:
        raise ValueError('Run without -O')
    maps = np.loadtxt(HERE/'maps.txt', dtype=int)
    assert maps.shape == (122, 24) and len(np.unique(maps, axis=0)) == 122
    d = distance_table(tables(), SLOPES)
    words = np.arange(4096)
    bits = (words[:, None] >> np.arange(12)) % 2
    w = bits.sum(axis=1)
    sizes = []
    for row in maps:
        par, lin = row[:12], row[12:]
        assert min(row) >= 0 and max(lin) < 8192
        n = 1 << int(max(par)).bit_length()
        s = np.bitwise_xor.reduce(bits*par, axis=1)
        p = np.bitwise_xor.reduce(bits*lin, axis=1)
        assert s[-1] == p[-1] == 0
        assert np.all(np.bincount(s+((w % 2)*n), minlength=2*n) == 2048//n)
        inside = (s == 0) & (w % 2 == 0) & (w > 0)
        assert np.min(d[0, p[inside]]*6+12*w[inside]) >= 96
        sizes.append(n)
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp)/'cells'
        d.astype('u1').tofile(exe.parent/'dist.bin')
        subprocess.run(['g++', '-O3', '-std=c++17', '-march=native', '-fopenmp',
                        HERE/'cells.cpp', '-o', exe], check=True)
        stats = subprocess.check_output([exe], cwd=tmp, text=True, input=(HERE/'maps.txt').read_text())
    rows = sorted(tuple(map(int, row.split())) for row in stats.splitlines())
    assert [i for i, n, k in rows] == list(range(len(maps)))
    assert all(n == sizes[i] and k*2048//n <= 1024 for i, n, k in rows)
    print('Counts by (cells per level, clique bound)', sorted(Counter((n, k) for i, n, k in rows).items()))
    print('Maximum upper bound on sites', max(k*2048//n for i, n, k in rows))


if __name__ == '__main__':
    main()
