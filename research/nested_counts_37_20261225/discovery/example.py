"""Numerical example of transport to a larger cap. Only verify.py certifies a bound."""

import argparse
import hashlib
import io
import json
import math
import subprocess
import sys
import tempfile
import time
from pathlib import Path
import ctypes as ct

import mpmath as mp
import numpy as np
from scipy.linalg import cho_solve
from scipy.optimize import minimize
from scipy.special import comb

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from compact_profiles_20261212 import search as s


def factors():
    mp.mp.dps = 70
    out = []
    for k, g in enumerate(d["G"]):
        K = mp.matrix(
            [
                [sum(mp.mpf(float.fromhex(x)) for x in e) for e in row]
                for row in g["entries"]
            ]
        )
        M = np.array(mp.cholesky(K).tolist(), float)
        M *= comb(np.arange(len(M)) + (dim - 3) + 2 * k, np.arange(len(M)))[:, None]
        # Mix columns in a stable basis
        x = np.linspace(-0.9, 0.5, 201)
        T = s.geg(dim + 2 * k, deg - k, x)[:, : (deg + 1) - k] @ M
        _, _, V = np.linalg.svd(
            T * ((1 - x * x) ** (k * 0.5 + 4))[:, None], full_matrices=False
        )
        out.append(M @ V.T)
    return out


def mesh(c, N):
    y = np.unique(
        np.r_[
            np.linspace(-1, c, N), np.linspace(0.48, c, 4), -0.5, -c, 0.5, 0.31, 0.14, 0
        ]
    )
    i, j = np.triu_indices(len(y))
    u, v = y[i], y[j]
    rr = np.sqrt((1 - u * u) * (1 - v * v))
    a = np.maximum(v, u * v - rr)
    b = np.minimum(c, u * v + rr)
    ok = a <= b + 1e-14
    t = a[ok, None] + (b[ok] - a[ok])[:, None] * np.linspace(0, 1, N // 2)
    return np.unique(
        np.stack(np.broadcast_arrays(u[ok, None], v[ok, None], t), axis=2).reshape(
            -1, 3
        ),
        axis=0,
    )


def jac(tx, L, grad=True):
    """Value and Jacobian of the three cyclic terms, with factored PSD blocks."""
    u, v, t = tx.T
    J = []
    val = np.zeros(len(u))
    for i in range(3):
        u, v, t = v, t, u
        z = (1 - u * u) * (1 - v * v)
        g = t - u * v
        H = [np.ones_like(u), g]
        for k in range(1, deg):
            H.append(
                ((2 * k + (dim - 3)) * g * H[-1] - k * z * H[-2]) / (k + (dim - 3))
            )
        for k, h in enumerate(H):
            U = s.geg(dim + 2 * k, deg - k, u)[..., : (deg + 1) - k]
            V = s.geg(dim + 2 * k, deg - k, v)[..., : (deg + 1) - k]
            F = U @ L[k]
            D = V @ L[k]
            val += h * np.sum(F * D, axis=1)
            if grad:
                g = (
                    U[:, :, None] * D[:, None, :] + V[:, :, None] * F[:, None, :]
                ).reshape(len(u), -1) * h[:, None]
                if i == 0:
                    J.append(g)
                else:
                    J[k] += g
    if grad:
        return val, np.concatenate(J, axis=1)
    return val


def dat(tx, px, L, grad=True):
    x = np.stack((px, px, np.ones_like(px)), axis=1)
    out = jac(np.vstack([tx, x]), L, grad)
    if grad:
        val, J = out
    else:
        val = out
    val[: len(tx)] += 3 * b11
    val[len(tx) :] += 1 + 2 * b01 + b11 + s.geg(dim, len(a), px)[:, 1:] @ a
    if grad:
        return val, J
    return val


def unpack(u):
    pos = 0
    ans = []
    for k in range((deg + 1)):
        n = (deg + 1) - k
        ans.append(u[pos : pos + n * n].reshape(n, n))
        pos += n * n
    return ans


def flat(L):
    return np.concatenate([g.ravel() for g in L])


def origin(L):
    return 1 + b00 + a.sum() + np.sum(L[0].sum(axis=0) ** 2)


def newbasis(c, px, ex):
    out = []
    for k in range((deg + 1)):
        V = s.geg(dim + 2 * k, deg - k, px)[:, : (deg + 1) - k]
        diag = np.linalg.norm(V @ L[k], axis=1)
        wt = 1 / (diag + 1e-14)
        if k == 0:
            V = np.vstack([V, np.ones((deg + 1))])
            wt = np.r_[wt, 0.001]
        A = V * wt[:, None]
        _, D, W = np.linalg.svd(A, full_matrices=False)
        out.append(W.T / D.clip(min=D.max() * 1e-14))
    return out


def piv(C, d):
    # solve min 0.5x^T Cx -d^T x, x>=0
    ids = []
    r = d.copy()
    x = np.zeros_like(d)
    for i in range(1200):
        if np.max(r) < max(1e-16, np.max(d) * 1e-9):
            break
        j = np.argmax(r)
        if j in ids:
            break
        ids.append(j)
        while len(ids):
            y = cho_solve((np.linalg.cholesky(C[np.ix_(ids, ids)]), True), d[ids])
            if y.min() >= 0:
                x[ids] = y
                break
            a = x[ids]
            fac = np.where(y < 0, a / np.maximum(a - y, 1e-20), 1e20)
            x[ids] = a + np.min(fac) * (y - a)
            x[ids.pop(np.argmin(fac))] = 0
        r = d - x[ids] @ C[ids]
        r[ids] = 0
    return x


def project(y, J, basis, f, reg, frac, slack):
    """Regularized least-norm step with one origin constraint per column."""
    E = np.zeros(((deg + 1), len(f)))
    E[:, : (deg + 1) ** 2] = np.tile(np.eye((deg + 1)), (deg + 1))
    J = np.vstack([J, E, -E])
    og = unpack(f)[0].sum(axis=0) - L[0].sum(axis=0) * (1 + frac)
    y = np.r_[y, og - slack, -og - slack]
    n = 0
    for B in basis:
        h = len(B)
        p = n + h * h
        J[:, n:p] = (B.T @ J[:, n:p].reshape(-1, h, h)).reshape(len(y), -1)
        n = p
    z = np.linalg.norm(J, axis=1).clip(min=1e-14)
    J /= z[:, None]
    y /= z
    idx = np.argsort(y)[-min(len(y), 1100) :]
    J = J[idx]
    y = y[idx]
    C = J @ J.T
    C.flat[:: len(C) + 1] += reg
    x = piv(C, y)
    dx = x @ J
    return (
        idx[x > 0],
        flat([B @ D for B, D in zip(basis, unpack(dx))]),
        len(x[x > 0]),
        y.max(),
    )


def calc(tx, B):
    u, v, t = tx.T
    ans = np.zeros(len(u))
    for i in range(3):
        u, v, t = v, t, u
        z = (1 - u * u) * (1 - v * v)
        g = t - u * v
        H = [np.ones_like(u), g]
        for k in range(1, deg):
            H.append(
                ((2 * k + (dim - 3)) * g * H[-1] - k * z * H[-2]) / (k + (dim - 3))
            )
        for k, h in enumerate(H):
            U = s.geg(dim + 2 * k, deg - k, u)[..., : (deg + 1) - k]
            V = s.geg(dim + 2 * k, deg - k, v)[..., : (deg + 1) - k]

            def sq(y):
                return np.sum(y * y, axis=1)

            ans += h * h * (sq(U @ B[k]) * sq(V @ L[k]) + sq(V @ B[k]) * sq(U @ L[k]))
    return np.sqrt(ans)


def grid(c, N):
    tx = mesh(c, N)
    X = np.unique(
        np.r_[
            np.linspace(-1, c, 71),
            -1 + np.geomspace(1e-8, 0.1, 9),
            c - np.geomspace(1e-5, 0.05, 12),
        ]
    )
    i, j = np.triu_indices(len(X))
    u = X[i]
    v = X[j]
    z = np.sqrt((1 - u * u) * (1 - v * v))
    a = np.maximum(v, u * v - z)
    b = np.minimum(c, u * v + z)
    w = a <= b
    tx = np.unique(
        np.vstack([tx, np.c_[u[w], v[w], a[w]], np.c_[u[w], v[w], b[w]]]), axis=0
    )
    px = np.linspace(-1, c, 4201)
    return tx, px


def run(c, N, reg, frac, name, steps=40):
    st = time.time()
    tx, px = grid(c, N)
    B = newbasis(c, np.linspace(-1, c, 240), 1)
    f = flat(L)
    if Path(name + ".npz").exists():
        dat0 = np.load(name + ".npz")
        f = dat0["f"]
        tx = np.unique(np.vstack([tx, dat0["tx"]]), axis=0)
        px = np.unique(np.r_[px, dat0["px"]])
    norm = calc(np.vstack([tx, np.c_[px, px, np.ones(len(px))]]), B)
    scale = np.r_[np.full(len(tx), 2 * tmargin), np.full(len(px), 2e-5)]
    print("start", len(tx), time.time() - st, flush=True)
    act = np.array([], int)
    for i in range(steps):
        y = dat(tx, px, unpack(f), False)
        ratio = (y + scale * 0.46) / norm
        ids = np.unique(np.r_[act[act < len(tx)], np.argsort(ratio[: len(tx)])[-460:]])
        pids = np.unique(
            np.r_[act[act >= len(tx)] - len(tx), np.argsort(ratio[len(tx) :])[-85:]]
        )
        idx = np.r_[ids, len(tx) + pids]
        v, J = dat(tx[ids], px[pids], unpack(f))
        v += scale[idx] * 0.52
        raw, dx, num, worst = project(v, J, B, f, reg, frac, slack)
        act = idx[raw[raw < len(idx)]]
        print(
            i,
            "max count",
            np.round(np.max(y[: len(tx)] / scale[: len(tx)]), 5),
            np.round(y[len(tx) :].max(), 7),
            sum(y > 0),
            num,
            "%.2g" % worst,
            "cost",
            round(origin(unpack(f))),
            round(time.time() - st, 2),
            flush=True,
        )
        if y.max() <= 0:
            break
        f -= dx
        np.savez(name, f=f, tx=tx[ids], px=px[pids])


A = np.vstack([np.ones(3), 2 * np.eye(3) - 1])
b = np.array([2 * np.pi, 0, 0, 0])


def locate(x, f, c, limit=240):
    y = np.arccos(x)
    bounds = [(np.arccos(c), np.pi)] * 3
    out = np.zeros(3)
    con = {"type": "ineq", "fun": lambda w: b - A @ w, "jac": lambda w: -A}

    def raw(w):
        z = np.cos(w)
        val = fun(z.ctypes.data, f.ctypes.data, out.ctypes.data) + 3 * b11
        return -val, np.sin(w) * out

    res = []
    for w in y:
        v, g = raw(w)
        scale = 1 / max(abs(v) * 30, np.linalg.norm(g, np.inf), 1e-10)

        def obj(t):
            V, D = raw(t)
            return V * scale, D * scale

        r = minimize(
            obj,
            w,
            method="SLSQP",
            jac=True,
            bounds=bounds,
            constraints=con,
            options={"ftol": 1e-13, "maxiter": 45},
        )
        if max(A @ r.x - b) > 1e-9:
            continue
        if raw(r.x)[0] < (tmargin if batch else 1.0e-10):
            res.append(np.sort(np.cos(r.x)))
    return np.unique(np.array(res).reshape(-1, 3).round(10), axis=0)


def export(f, c, dest):
    dc = json.loads(json.dumps(d))
    del dc["solver_reference_metadata"]
    dc["s0_hex"] = c.hex()
    dc["s0_decimal"] = c

    def pair(x):
        y = float(x)
        return [y.hex(), float(x - y).hex()]

    mp.mp.dps = 70
    for k, g in enumerate(unpack(f)):
        N = len(g)
        vals = mp.matrix(
            [
                [mp.mpf(float(x)) / math.comb((dim - 3) + 2 * k + i, i) for x in row]
                for i, row in enumerate(g)
            ]
        )
        M = vals * vals.T
        dc["G"][k]["entries"] = [[pair(M[i, j]) for j in range(N)] for i in range(N)]
    Path(dest).write_text(json.dumps(dc, indent=1) + "\n")


def oracle(c, f, name):
    export(f, c, name + ".json")
    r = subprocess.run(
        [scanner, "--cert", name + ".json"], capture_output=True, text=True
    )
    if r.returncode not in (0, 4):
        raise RuntimeError(r.stdout + r.stderr)
    if not r.stdout.strip():
        return np.empty((0, 3))
    if not r.stdout[0] in "0123456789-":
        raise ValueError(r.stdout[:200])
    t = np.unique(np.sort(np.loadtxt(io.StringIO(r.stdout), ndmin=2), axis=1), axis=0)
    return t


def go(c, name, frac, reg, prec):
    st = time.time()
    D = np.load(name + ".npz")
    f = D["f"]
    B = newbasis(c, np.linspace(-1, c, 240), 1)
    tx = D["tx"]
    px = np.unique(np.r_[D["px"], np.linspace(-1, c, 701)])
    tn = calc(tx, B)
    pn = calc(np.c_[px, px, np.ones(len(px))], B)
    aid = pid = np.array([], int)
    need = True
    for i in range(120):
        if need:
            probes = oracle(c, f, name)
            print("oracle", len(probes), round(time.time() - st, 2), flush=True)
            if batch and len(probes) < 90:
                report = subprocess.run(
                    [checker, "--cert", name + ".json"], capture_output=True, text=True
                )
                if (
                    report.returncode == 0
                    and "C11_INDEPENDENT_CHECK PASS" in report.stdout
                ):
                    return
            if not len(probes):
                return
            if len(probes) > 500:
                probes = probes[
                    np.random.default_rng(i).choice(len(probes), 500, replace=False)
                ]
            peaks = locate(probes, f, c)
            print("peaks", len(peaks), flush=True)
            extra = np.vstack([probes, peaks])
            tx = np.vstack([tx, extra])
            tn = np.r_[tn, calc(extra, B)]
        y = dat(tx, px, unpack(f), False)
        A = y[: len(tx)]
        P = y[len(tx) :]
        # raise margins in extrapolation bands
        width = tmargin + prec * np.minimum(tn, 1e2)
        ids = np.unique(np.r_[aid, np.argsort((A + width) / tn)[-310:]])
        pids = np.unique(np.r_[pid, np.argsort((P + 1e-5) / pn)[-80:]])
        v, J = dat(tx[ids], px[pids], unpack(f))
        v += np.r_[width[ids], np.full(len(pids), 1.1e-5)]
        raw, dx, num, worst = project(v, J, B, f, reg, frac, slack)
        aid = ids[raw[raw < len(ids)]]
        pid = pids[raw[(raw >= len(ids)) & (raw < len(ids) + len(pids))] - len(ids)]
        print(
            i,
            "max count",
            "%.3g" % A.max(),
            "%.2g" % P.max(),
            sum(y > 0),
            num,
            "%.2g" % worst,
            "cost",
            round(origin(unpack(f))),
            round(time.time() - st, 2),
            flush=True,
        )
        need = not (y > 0).any() or (i % 10 == 9)
        f -= dx
        np.savez(name, f=f, tx=tx[ids], px=px[pids])


def build_scanner(directory):
    # Numerical separation only. Emit candidate points from unresolved boxes
    # in a temporary instrumented copy. This binary never validates a proof.
    src = (HERE.parent / "calistra/bv3_c11_verifier.c").read_text()
    a = src.index("        if (!color && ((cur.depth & 7u)")
    b = src.index("        /* Locate exact argmax", a)
    src = src[:a] + r"""
         int emitted=0;
         if(cur.depth>=9){
          for(int q=0;q<8;q++){
           int m=0;double p[3];
           for(int k=0;k<3;k++){
            m=m*d1+((q>>k)&1)*deg;
            p[k]=-1+(s0+1)*(((q>>k)&1)?cur.s_hi[k]:cur.s_lo[k]);
           }
           double z=1+2*p[0]*p[1]*p[2]-p[0]*p[0]-p[1]*p[1]-p[2]*p[2];
           if(z>=-1e-14 && bt[m]+cur.err>0){
            printf("%.15g %.15g %.15g\n",p[0],p[1],p[2]);
            ++emitted;
           }
          }
         }
         if(cur.depth>=47u && !emitted){
          printf("%.15g %.15g %.15g\n",pt[0],pt[1],pt[2]); emitted=1;
         }
         if(st.examined>50000) exit(4);
         if(emitted){bt_pool_free(&pool, &pool_len, &pool_cap, cur.bt);continue;}
 """ + src[b:]

    cut = src.index('    BV3_SPAN("triple",')
    src = src[:cut] + "    exit(0);\n" + src[cut:]
    path = directory / "sample.c"
    path.write_text(src)
    scanner = directory / "sample"
    subprocess.run(
        [
            "cc",
            "-O3",
            "-std=c11",
            "-ffp-contract=off",
            "-fno-fast-math",
            path,
            "-lm",
            "-o",
            scanner,
        ],
        check=True,
    )
    return scanner


def main():
    global dim, deg, tmargin, slack, batch, checker
    global d, a, b00, b01, b11, L, scanner, fun
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--cap", type=float, default=0.50022)
    parser.add_argument("--growth", type=float, default=0.0051)
    parser.add_argument(
        "--batch",
        action="store_true",
        help="Use dimension-dependent scaling and a seed from the contact-layer index",
    )
    args = parser.parse_args()
    batch = args.batch
    raw = args.seed.read_bytes()
    if batch:
        index = HERE.parents[1] / "contact_layers_20261225" / "seeds.json"
        if hashlib.sha256(raw).hexdigest() not in {
            row["sha256"] for row in json.loads(index.read_text())
        }:
            parser.error("Use a seed listed in seeds.json")
    elif (
        hashlib.sha256(raw).hexdigest()
        != "b864d9dd8c83178d375feaffdc10aa85b826931bbb0ba4506b7434622f07b585"
    ):
        parser.error("Use the pinned Calistra 37D certificate")
    d = json.loads(raw)
    dim, deg = d["dim"], d["d_bv"]

    def number(v):
        return sum(map(float.fromhex, v))

    a = np.array(list(map(number, d["a"])))
    b00, b01, b11 = map(number, d["b"].values())
    L = factors()
    tmargin, slack = 1.5e-10, 1.0
    if batch:
        ratio = origin(L) / 18e6
        tmargin = max(7e-12, min(1e-6, 1.5e-10 / ratio**1.15))
        slack = ratio**0.5
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        scanner = build_scanner(directory)
        if batch:
            checker = directory / "check"
            subprocess.run(
                [
                    "cc",
                    "-O3",
                    "-std=c11",
                    "-ffp-contract=off",
                    "-fno-fast-math",
                    HERE.parent / "calistra/bv3_c11_verifier.c",
                    "-lm",
                    "-o",
                    checker,
                ],
                check=True,
            )
        lib = directory / "grad.so"
        subprocess.run(
            [
                "c++",
                "-O3",
                "-march=native",
                "-ffast-math",
                "-shared",
                "-fPIC",
                f"-DDIM={dim}",
                f"-DDEG={deg}",
                HERE / "grad.cpp",
                "-o",
                lib,
            ],
            check=True,
        )
        fun = ct.CDLL(str(lib)).evaluate
        fun.argtypes = [ct.c_void_p] * 3
        fun.restype = ct.c_double
        name = str(directory / "candidate")
        if batch:
            run(args.cap, 22, 1e-10, args.growth, name, 32)
        else:
            run(args.cap, 31, 1e-10, args.growth, name)
        go(args.cap, name, args.growth, 1e-10, 2e-7 if batch else 1e-7)
        with args.output.open("xb") as stream:
            stream.write(Path(name + ".json").read_bytes())
    print("Search complete. Replay the candidate with the unmodified C11 checker.")


if __name__ == "__main__":
    main()
