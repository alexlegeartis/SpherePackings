"""A continuous-budget correction for the bands next to 2.01 and 2.14."""

from ownrad import *
from paircheck import verify_box

# units of 10^-6, original r_4 was 190.
blocks = [(2140, 2160, 283), (2160, 2180, 251)]
tips = 95


def transfer():
    N = (Q(2), c.near)
    total = 0
    for a, h, value in blocks:
        sl, sh = t(a), t(h)
        for x, y, q in priced.charges:
            lo = max(x, c.alpha(Q(2), Q(2), sh))
            hi = min(y, c.alpha(c.near, c.near, sl))
            if lo >= hi:
                continue
            assert g.s <= lo < hi <= g.edge
            total += verify_box(
                (N, N, (lo, hi)), 0, 0, (g.W + q + 2 * value) / unit, sl, sh
            )
    # A short middle side in row zero and a long side in row four.
    # A donor (N, M0) already pays 120. Keep at least the largest
    # tariff possible at this angle, even on mixed or wide tests.
    M0 = (t(2010), t(2020))
    upper = c.alpha(c.near, M0[1], t(2140))
    lower = c.alpha(Q(2), M0[0], t(2180))
    assert t(380) < lower < upper < t(460)
    for l, r, k in zip(bands["cuts"], bands["cuts"][1:], bands["pay"][0]):
        lo = max(t(l), lower)
        hi = min(t(r), upper)
        if lo >= hi:
            continue
        # q=110 here, old and light schedules <=89.
        demand = max(110 + 89, k)
        total += verify_box(
            (N, M0, (lo, hi)),
            0,
            0,
            c.P([Q(demand + 120 + tips, unit)]),
            t(2140),
            t(2180),
        )
    print("Transfer tests passed", total)


if __name__ == "__main__":
    transfer()
