"""Small linear corrections respecting positive semidefiniteness."""

import os
import sys

import numpy as np
from scipy import sparse

start = sys.argv[1]
a0 = np.load(start + ".npz")
conf = a0["conf"]
sys.argv = ["fitj.py", *map(str, conf[:6]), sys.argv[2]]
os.environ.update(
    KM=str(conf[6]), KN=str(conf[7]), POWER=str(conf[8]), START=start + ".npz", EXACT="1"
)
assert conf[9] and "T" not in a0.files
os.environ.update(OCC="0", CANG="1")
import find_joint as search
from find_joint import (
    H,
    N,
    amp,
    d2,
    dest,
    diag,
    dim,
    grids,
    improve,
    k,
    longs,
    ray,
    scale,
    signs,
    single,
    tris,
)

from export_joint import export

search.savevals = np.zeros((3, 1, 1))

base = [a0[f] for f in ("val", "z", "b", "M", "v", "top")]
val0, z0, b0, M0, v0, top0 = base


def mp(A):
    scale = np.sqrt(np.maximum(np.diag(A), 1.0e-16))
    sig, u = np.linalg.eigh((A + A.T) / 2 / scale[:, None] / scale[None, :])
    a = u * np.sqrt(np.maximum(0, sig))[None, :] * scale[:, None]
    ii, jj = np.triu_indices(len(A))
    rows = np.einsum("ij,kj->ikj", a[:, ii], a[:, jj])
    rows = rows + rows.transpose(1, 0, 2)
    return rows.reshape(len(A) ** 2, -1) * (0.35 / len(A))


def allmat():
    G = M0.reshape(-1, k, k)
    A = np.block([[top0.reshape((1, 1)), v0[None, :]], [v0[:, None], G[0]]])
    O = mp(A).reshape(k + 1, k + 1, -1)
    semi = sparse.block_diag([O[1:, 1:].reshape(k * k, -1)] + [mp(g) for g in G[1:]], format="csr")
    L = np.vstack([O[0, 1:], O[0, 0]])
    sm = sparse.vstack(
        [semi, sparse.hstack([L, sparse.csr_matrix((k + 1, semi.shape[1] - L.shape[1]))])],
        format="csr",
    )
    C0 = b0[: dim**2].reshape(dim, dim)
    C2 = b0[dim**2 :].reshape(d2, d2)
    return sparse.block_diag(
        [sparse.eye(len(z0)) * float(os.getenv("DZ", "0.001")), mp(C0), mp(C2), sm], format="csr"
    )


T = allmat()
init = np.r_[z0, b0, M0, v0, top0]
s0, s1, s2, s3 = np.cumsum([len(z0), len(b0), len(M0), len(v0)])
weights = np.zeros(len(init))
weights[:s0] = 1
weights[s0] = 0.5
weights[-1] = 0.5 / N
value = (init @ weights) / (signs @ z0)
weights[:s0] -= value * signs


def extract(theta):
    z, b, M, v, t = np.split(init + T @ theta, [s0, s1, s2, s3])
    return ((sum(z) + b[0] / 2 + t[0] / (2 * N)) / (signs @ z) * scale, z, b, M, v, t[0])


def makerows(g):
    tri, lng, x, y, xx = g
    R, F, U = tris(tri)
    L, E = longs(lng)
    V, A, P = single(x)
    nrows = sum(len(q) for q in g)
    a = np.zeros((nrows, len(init)))
    t, l, r, h, b = np.split(a, np.cumsum(list(map(len, g)))[:-1])
    t[:, :s0] = F
    t[:, s0:s1] = U
    t[:, s1:s2] = R
    l[:, s0:s1] = E
    l[:, s1:s2] = L
    r[:, :s0] = P
    r[:, s0:s1] = diag(x, True)
    r[:, s1:s2] = A
    r[:, s2:s3] = V
    h[:, :s0] = H(y)
    h[:, s0:s1] = diag(y, False)
    b[:, :s0] = ray(xx)
    return a


def solve(step):
    A = makerows(grids)
    factor = float(os.getenv("FACTOR", "1"))
    mar = np.repeat(
        [factor * 1.5e-8, factor * 8.0e-9, 3.0e-5, 3.0e-7, 4.0e-7], list(map(len, grids))
    )
    q = -(A @ init + mar)
    B = A @ T
    # A linear lower and upper box in normalized eigencoordinates.
    # Only keep active or close rows. Omitted inequalities are checked afresh.
    keep = q < np.repeat([0.00003, 0.00001, 0.001, 0.0001, 0.001], list(map(len, grids)))
    B = B[keep]
    q = q[keep]
    m = B.shape[1]
    strength = float(os.getenv("WEIGHT", "1"))
    cap = float(os.getenv("CAP", ".001")) * amp / 23
    cost = (weights @ T) / cap
    bound = np.maximum(1.0e-11, np.linalg.norm(B, axis=1) * 1.0e-6)
    b = sparse.csr_matrix(B / bound[:, None])
    rhs = q / bound
    mat = sparse.vstack(
        [
            sparse.hstack([b, sparse.csr_matrix((len(rhs), 1))]),
            sparse.hstack([sparse.vstack([sparse.eye(m), -sparse.eye(m)]), -np.ones((2 * m, 1))]),
            sparse.csr_matrix(np.r_[cost, 0.0][None, :]),
        ],
        format="csr",
    )
    obj = np.r_[np.zeros(m), 1.0]
    import clarabel

    mat = sparse.vstack([mat, sparse.csr_matrix(np.r_[np.zeros(m), 1.0][None, :])], format="csc")
    right = np.r_[rhs, np.zeros(2 * m), strength, 1.0]
    config = clarabel.DefaultSettings()
    config.verbose = False
    config.max_iter = 200
    solver = clarabel.DefaultSolver(
        sparse.csc_matrix((m + 1, m + 1)),
        obj,
        mat,
        right,
        [clarabel.NonnegativeConeT(len(right))],
        config,
    )
    r = solver.solve()
    print("LP", m, A.shape, r.status, r.x[-1], cost @ r.x[:-1], flush=True)
    return extract(r.x[:-1])


for m in [38, 53, 67]:
    os.environ["DENSE"] = str(m)
    improve(base, 0)
os.environ["DENSE"] = "56"
for i in range(1, int(os.environ.get("ITER", "8")) + 1):
    vals = solve(i)
    if vals is None:
        break
    np.savez(
        dest,
        z=vals[1],
        b=vals[2],
        M=vals[3],
        v=vals[4],
        top=vals[5],
        val=vals[0],
        conf=conf,
        **{"g" + str(j): g for j, g in enumerate(grids)},
    )
    ok = not improve(vals, i)
    if ok:
        os.environ["DENSE"] = str(int(os.getenv("DENSE", "57")) + 6)
        ok = not improve(vals, i + 1)
        if ok:
            break

if os.path.exists(dest + ".npz"):
    export(dest, pad=float(os.getenv("PAD", "0")))
