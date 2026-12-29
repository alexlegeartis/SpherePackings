"""Test one set of 708 planes against the 39D lower bound at squared minimum 6."""
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np
from sympy import Matrix

HERE = Path(__file__).resolve().parent
ATLAS = HERE.parent / "nonisometric_packing_atlas" / "dim39_42_20261229"
sys.path.insert(0, str(ATLAS))
import verify as atlas


def write_input(path, exe):
    data, g, j = atlas.lattice()
    q = atlas.enumerate_shell(exe, j, data["dual_change"], 10, 15120)
    # Force a deterministic lexicographic order, independent of thread count.
    q = np.unique(np.vstack((q, -q)), axis=0).astype(np.int64)
    atlas.check(q.shape == (30240, 40), "distinct signed shell")
    section_data = json.loads((ATLAS / "sections.json").read_text())
    normals = np.array([s["normal"] for s in section_data], dtype=np.int64)
    atlas.check(normals.shape == (118, 40), "normal count")
    atlas.check(np.all((normals @ j * normals).sum(1) == 10), "normal norms")
    inv = atlas.as_int(Matrix(j[:8, :8].tolist()).inv_mod(3))
    atlas.check(not ((j[:, :8] @ inv @ j[:8, :] - j) % 3).any(), "label completeness")
    dual = q @ j
    labels = (dual[:, :8] % 3) @ (3**np.arange(8))
    # Bounds also cover the pair and congruence calculations in axial.cpp.
    atlas.check(max(abs(z).max() for z in [q, dual, normals, normals @ j]) < 2048,
                "32-bit dot products")
    atlas.check(inv.min() >= 0 and inv.max() < 3, "inverse representatives")
    candidates = np.vstack([np.eye(40, dtype=np.int64),
                            np.array(data["primal_change"], dtype=np.int64)])
    roots = candidates[np.sum(candidates @ g * candidates, axis=1) == 6]
    with path.open("wb") as stream:
        def put(x):
            np.asarray(x, dtype=np.int32).tofile(stream)
        put(np.column_stack((q, dual, labels)))
        put(inv)
        put(len(normals) * 6)
        for u in normals:
            dots = dual @ u
            for k in range(5, -1, -1):
                v = q[np.flatnonzero(dots == k)[0]]
                xy = np.array([u, v])
                atlas.check(((roots @ xy.T == 0).all(axis=1)).any(), "primal witness")
                put(xy)
                put(xy @ j)


def main():
    with TemporaryDirectory() as work:
        work = Path(work)
        for src in (ATLAS / "shell.cpp", HERE / "axial.cpp"):
            subprocess.run([os.environ.get("CXX", "g++"), "-std=c++17", "-O3",
                            "-fopenmp", str(src), "-o", str(work / src.stem)], check=True)
        write_input(work / "data", work / "shell")
        with (work / "data").open("rb") as stream:
            subprocess.run([work / "axial"], stdin=stream, check=True)


if __name__ == "__main__":
    main()
