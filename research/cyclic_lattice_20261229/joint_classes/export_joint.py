"""Round trial matrices to integers for the separate exact check."""

import json
import sys

import numpy as np


def export(name, pad=0.0001, digits=16):
    data = np.load(name + ".npz")
    n, _d, k, _p, S, w, ks, kl, power, pc = map(int, data["conf"])
    forms = []
    fac = 10**digits

    def quant(x):
        if np.isscalar(x):
            return round(float(x) * fac)
        return [quant(v) for v in x]

    def mat(M):
        M = (M + M.T) / 2
        v = np.linalg.eigvalsh(M)[0]
        if v < 1.0e-12:
            M = M + (1.0e-12 - v) * np.eye(len(M))
        return quant(M)

    for i, M in enumerate(data["M"].reshape(-1, k, k)):
        if not i:
            M = np.block([[data["top"].reshape(1, 1), data["v"][None, :]], [data["v"][:, None], M]])
        forms.append(mat(M))
    dim = ks + kl + 1
    b = data["b"]
    cls = [
        mat(b[: dim * dim].reshape(dim, dim)),
        mat(b[dim * dim :].reshape(dim - 1, dim - 1))
        if pc
        else [[0] * (dim - 1) for _ in range(dim - 1)],
    ]
    out = {
        "n": n,
        "S": S,
        "width": w,
        "power": power,
        "ks": ks,
        "z": quant(data["z"]),
        "forms": forms,
        "classes": cls,
        "pad": quant(pad),
    }
    if "T" in data:
        out["occupancy"] = [mat(B) for B in data["T"]]
    with open(name + ".json", "w") as stream:
        stream.write(json.dumps(out) + "\n")


if __name__ == "__main__":
    for name in sys.argv[1:]:
        export(name)
