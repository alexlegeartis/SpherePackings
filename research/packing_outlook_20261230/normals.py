"""Rule out nearly balanced 182-shell templates on two specified MW92 orbits."""
import json
from pathlib import Path
import subprocess

import numpy as np

HERE = Path(__file__).resolve().parent
RESEARCH = HERE.parent
SOURCE = RESEARCH / "mw92_sections_20261115"


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def inputs():
    # Replay the source-pinned isometry recovery from the neighboring verifier.
    # Return its three matrices before the unrelated 93D short-vector test.
    js = (RESEARCH / "mw92_cyclic_93_96_20261128/verify93.cjs").read_text()
    head, sep, _ = js.partition(" const model=verifyCyclicModel(h,A,literal)")
    check(sep and "const A=recoverIsometries(h,json.unitaries)" in head, "source")
    js = head + " console.log(JSON.stringify([A.A,A.W,A.J]));\n}\nrun();\n"
    blob = SOURCE / "parent_certificate.npz"
    cmd = ["node", "-", str(blob), str(SOURCE / "unitary_sections.json")]
    data = subprocess.run(cmd, input=js, capture_output=True, text=True, check=True)
    ops = [np.array(t, dtype=np.int64).T.copy() for t in json.loads(data.stdout)]
    with np.load(blob) as f:
        g = f["G"].astype(np.int64)
    dual = np.rint(47*np.linalg.inv(g)).astype(np.int64)
    check(max(np.abs(m).max() for m in [g, *ops]) < 500 and np.abs(dual).max() < 500000, "entry bound")
    check(np.array_equal(g @ dual, 47*np.eye(92, dtype=np.int64)), "dual")
    for op in ops:
        check(np.array_equal(op @ dual @ op.T, dual), "dual isometry")
    rows = json.loads((RESEARCH / "mw92_dual_20261212/witnesses.json").read_text())
    b = next(w["normal_rows"] for w in rows if w["dimension"] == 86 and w["translates"] == 7)
    return dual, ops, np.array(b, dtype=np.int64)[[0, 3]]


def orbit(seed, ops):
    seen = set()
    chunks = []
    layer = seed[None, :]
    while len(layer):
        check(np.abs(layer).max() <= 100, "normal entry bound")
        fresh = []
        for i, row in enumerate(layer.astype(np.int8)):
            key = row.tobytes()
            if key not in seen:
                seen.add(key)
                seen.add((-row).tobytes())
                fresh.append(i)
        if not fresh:
            break
        chunk = layer[fresh]
        chunks.append(chunk)
        layer = np.vstack([chunk @ op for op in ops])
    pos = np.vstack(chunks)
    check(len(pos) == 25944, "number of antipodal pairs")
    return np.vstack([pos, -pos]), seen


def excludes_clique(graph, candidates, need):
    if need == 1:
        return len(candidates) == 0
    for i in range(len(candidates)-need+1):
        tail = candidates[i+1:]
        common = tail[graph[candidates[i], tail]]
        if len(common) >= need-1 and not excludes_clique(graph, common, need-1):
            return False
    return True


def main():
    d, ops, seeds = inputs()
    u, keys = orbit(seeds[0], ops)
    v, keys2 = orbit(seeds[1], ops)
    check(keys.isdisjoint(keys2), "different orbits")
    stock = np.vstack([u, v])
    check(np.all(np.sum((stock @ d)*stock, axis=1) == 182), "normal norms")
    print(len(stock), "signed normals")
    for k in range(3, 7):
        lo, hi = -((182+k-1)//k)-2, -(182//k)+2
        sizes = []
        for x in seeds:
            t = stock @ (d @ x)
            y = stock[(lo <= t) & (t <= hi)]
            sizes.append(len(y))
            m = (y @ d) @ y.T
            graph = (lo <= m) & (m <= hi)
            check(excludes_clique(graph, np.arange(len(y)), k), "compatible tuple")
        print(92-k, "off-diagonal interval", lo, hi, "neighbors", sizes, "no clique")


if __name__ == "__main__":
    main()
