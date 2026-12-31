from ownang import *
from paircheck import verify_box


def fee(i):
    raw = read("fee")
    a, h, j, _, _ = priced.marks[i]
    tests = 0
    for l, r, k in zip(raw["cuts"], raw["cuts"][1:], raw["pay"][i]):
        if k == 0:
            continue
        assert type(k) == int and k > 0 and r <= 490 and (r <= 340 or l >= 340)
        box = ((Q(2), c.near), (t(a), t(h)), (t(l), t(r)))
        tests += verify_box(
            box, 0, j, c.P([Q(k + (120 if l >= 340 else 0), 10**6)]), Q(2)
        )
    print("PRICES", i, tests, flush=True)
    return tests


if __name__ == "__main__":
    raw = read("fee")
    assert raw["cuts"] == sorted(set(raw["cuts"])) and all(
        v in raw["cuts"] for v in [-1000, 100, 340, 490, 580]
    )
    assert len(raw["pay"]) == 8 and all(
        len(row) == len(raw["cuts"]) - 1 for row in raw["pay"]
    )
    with Pool(8) as pool:
        print("PASS fees", sum(pool.map(fee, range(8))))
    priced.verify()
    print("PASS original")
