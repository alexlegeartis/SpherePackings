"""Numerical discovery of a new angular matrix. Only verify.py certifies a bound."""

import argparse
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
from numpy.polynomial.chebyshev import chebvander
from scipy.special import eval_gegenbauer

RESEARCH = Path(__file__).resolve().parents[1]


def model_class(sp2):
    # Reuse Urban's triangle mesh, three-point rows, peak finder and SDP solver.
    sys.path[:0] = [
        str(sp2.resolve() / "sprint/a19/bv3"),
        str(RESEARCH / "nested_counts_37_20261225/discovery"),
    ]
    import fast
    from discover import BV, mesh
    from polish import correct, pack

    class FreePole(BV):
        def __init__(self, n, d, c, kmax, power, margin, reg):
            self.ready = False
            super().__init__(n, d, c, kmax, reg, margin, 2e-5, True, 0, power)
            scale_data = RESEARCH / f"variable_poles_20261228/proofs/d{n}.json"
            g = np.array(
                [
                    float(Fraction(x))
                    for x in json.loads(scale_data.read_bytes())["gegenbauer"]
                ]
            )
            self.B = g.sum()
            self.harmonics = np.arange(1, 2 * d + 1)
            raw = np.maximum.accumulate(np.r_[g[1:], np.zeros(2 * d - len(g) + 1)])
            self.amplitude = raw.clip(0.0002 * self.B, 0.13 * self.B)
            self.q[: 2 * d] = self.amplitude / self.B
            x = np.linspace(-0.9999, c, 751)
            scales = [9, 75, 260, 630, 900, 1200, 900, 600, 400, 300, 200, 100, 100]
            for j, (sl, C, i, l, off) in enumerate(self.blocks):
                self.q[sl] = np.where(i == l, reg, 0)
                if j == 0:
                    self.q[sl.start] = 1
                # Column zero in block zero is exclusively for the pole.
                m = len(C) - int(j == 0)
                T = chebvander((2 * x + 1 - c) / (1 + c), m - 1)
                W = (1 - x * x) ** (max(1, (n - 3) * 0.34) + j)
                R = np.linalg.cholesky((T.T * W) @ T / W.sum() + np.eye(m) * 1e-6)
                amp = scales[j] * math.exp(0.25 * (n - 16) * j / 6)
                C[:] = 0
                C[:m, -m:] = np.linalg.inv(R.T) * math.sqrt(amp / self.B)
            self.ready = True
            self.eval_pair = self.pair(self.pgrid)

        def pair(self, x):
            if not self.ready:
                return np.zeros((len(x), len(self.q)))
            rows = self.vals(np.c_[x, x, x * 0 + 1], True)
            sl, C, i, _, _ = self.blocks[0]
            V = chebvander((2 * x + 1 - self.c) / (1 + self.c), self.d) @ C
            rows[:, sl][:, i == 0] += math.sqrt(2 * self.B) * V
            h = self.harmonics
            alpha = (self.n - 2) / 2
            rows[:, : 2 * self.d] = (
                eval_gegenbauer(h, alpha, x[:, None])
                / eval_gegenbauer(h, alpha, 1)
                * self.amplitude
            )
            return rows

        def step(self, T, P):
            nrows = len(T) + len(P)
            A = np.vstack([T, P])
            b = np.r_[
                np.full(len(T), -self.tm),
                np.full(len(P), -1 - self.pm),
                np.zeros(len(self.q)),
            ]
            scale = np.sqrt(np.linalg.norm(A, axis=1)).clip(min=1e-6)
            scale[: len(T)] *= self.B ** (-0.45)
            A /= scale[:, None]
            b[:nrows] /= scale
            sol = fast.solve(self.q, [A], b, nrows, self.d, self.blocks)
            if sol.x is None:
                raise ArithmeticError(
                    f"SDP returned {sol.status}. Check the degree, order and margins."
                )
            z = np.array(sol.x)
            z[: 2 * self.d] = np.maximum(z[: 2 * self.d], 0)
            for sl, C, i, j, off in self.blocks:
                matrix = np.zeros_like(C)
                matrix[i, j] = matrix[j, i] = z[sl] * off
                eig, V = np.linalg.eigh(matrix)
                psd = (V * eig.clip(min=1e-14)) @ V.T
                z[sl] = psd[i, j] / off
            return z, np.array(sol.z)[: len(T)] / scale[: len(T)]

        def exchange(self, path, steps, rounds, seed):
            tx = grid = mesh(self.c, max(12, self.d - 1))
            px = np.linspace(-1, 0.5, 2 * self.d + 7)
            if seed:
                with np.load(seed) as data:
                    u = data["tx"]
                    u = u[u.max(axis=1) <= self.c + 1e-13]
                    u = u[len(u) // 8 :]
                    _, idx = np.unique(u.round(2), axis=0, return_index=True)
                    tx = np.unique(np.vstack([tx, u[idx[:520]]]), axis=0)
                    px = np.unique(np.r_[px, data["px"]])
            for iteration in range(steps + rounds):
                if iteration < steps:
                    T = self.vals(tx)
                    P = np.vstack([self.pair(px), self.cyc()])
                    z, y = self.step(T, P)
                    if iteration >= 7:
                        keep = (y > 1e-11) | (T @ z > -max(4 * self.tm, 0.00005))
                        tx = np.vstack([grid, tx[keep]])
                K = pack(self, z)
                v = self.eval_pair @ z + 1
                idx = (
                    np.where(
                        (v[1:-1] >= v[:-2])
                        & (v[1:-1] >= v[2:])
                        & (v[1:-1] > -self.pm * 0.90)
                    )[0]
                    + 1
                )
                den = v[idx - 1] + v[idx + 1] - 2 * v[idx]
                delta = np.divide(
                    v[idx - 1] - v[idx + 1], den, out=np.zeros_like(den), where=den != 0
                )
                px = np.unique(np.r_[px, self.pgrid[idx] + 0.00025 * delta])
                tx = np.unique(np.vstack([tx, self.peaks(K, z, 210)]), axis=0)
                T = self.vals(tx)
                P = np.vstack([self.pair(px), self.cyc()])
                trip, pair = T @ z, P @ z + 1
                print(
                    f"{iteration + 1}  cost {self.q @ z * self.B + 1:.6f}  sampled maxima {trip.max():.4g} {pair.max():.4g}",
                    flush=True,
                )
                if iteration < steps - 1:
                    continue
                if iteration == steps + rounds - 1 or (
                    trip.max() < -self.tm * 0.3 and pair.max() < -self.pm * 0.2
                ):
                    break
                z, _, _ = correct(
                    self,
                    z,
                    np.vstack([T, P]),
                    np.r_[trip + self.tm, pair + self.pm],
                    reg=1e-10,
                )
            np.savez(
                path,
                power=self.power,
                weighted=True,
                n=self.n,
                d=self.d,
                c=self.c,
                kmax=self.kmax,
                K=K,
                z=z,
                tx=tx,
                px=px,
                sc=self.amplitude,
                version=1,
            )

    return FreePole


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sp2", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--seed", type=Path)
    parser.add_argument("--dimension", type=int, default=33)
    parser.add_argument("--degree", type=int, default=17)
    parser.add_argument("--order", type=int, default=10)
    parser.add_argument("--cosine", type=float, default=0.60)
    parser.add_argument("--power", type=int)
    parser.add_argument("--margin", type=float, default=6.9e-10)
    parser.add_argument("--regularizer", type=float, default=4.1e-7)
    parser.add_argument("--steps", type=int, default=23)
    parser.add_argument("--rounds", type=int, default=28)
    args = parser.parse_args()
    if (
        args.steps < 1
        or args.rounds < 0
        or not 1 <= args.order <= min(args.degree, 12)
        or not 0.5 < args.cosine < 0.75
    ):
        parser.error("Invalid iteration count, order or cosine.")
    power = args.power or min(args.dimension - 1, 36)
    solver = model_class(args.sp2)(
        args.dimension,
        args.degree,
        args.cosine,
        args.order,
        power,
        args.margin,
        args.regularizer,
    )
    solver.exchange(args.out, args.steps, args.rounds, args.seed)


if __name__ == "__main__":
    main()
