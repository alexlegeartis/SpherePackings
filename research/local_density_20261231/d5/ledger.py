"""Rebuild the piecewise proof. A new tangent is used only on the radial bands it covers."""

import verify_mark as vm
from recompose import *
import csv

# Check the previous proof first. The revised transfers preserve its tariff bounds.
policy = json.loads(Path("certificates/assignments.json").read_text())


def full(name):
    assert name in vm.marked
    return rows[name]


def choose(i, n, I, idx, key):
    d = full(key)
    p = len(I)
    assert d["i"] == i and d["p"] == p and d["n"] == n
    assert set(I[:idx] + I[idx + 1 :]) <= set(d["j"])
    if p == 4:
        assert set(range(1 + min(I))) <= set(d["j"])
    w, r, v = norm(key)[3:]
    if n == 42:
        assert r <= 0
    if n in [0, 46]:
        assert r >= 0
    if p == 4:
        assert v >= 0
    return w + n * r + (p - 1) * v


def value(n, I, groups, kind, usevar=False):
    p = len(I)
    assert p == len(groups) and 1 <= p <= 4
    if kind:
        assert n in (43, 44, 45)
        if kind in ("wide45", "mixed44", "mixed45"):
            assert (
                kind == "wide45" and ((n, I) in [(44, (0,)), (44, (1,)), (43, (0, 0))])
            ) or (I == (0, 4) and kind == "mixed" + str(n + 1))
        else:
            assert kind in ("free43", "free44", "first44", "first45")
            assert (kind[-2:] == str(n)) or (kind == "free44" and n == 45)
            if kind.startswith("first"):
                assert min(I) >= 4
        angular = gains[kind] * (Q(45, 43) if kind == "free44" and n == 45 else Q(1))
        if not tests[kind][3]:
            angular += g.base(n)
        if kind == "wide45" and p == 2:
            angular -= 110
    else:
        angular = Q(0)
    # A universal lower bound over subintervals of one mark.
    rad = Q(0)
    keys = []
    for j, (i, G) in enumerate(zip(I, groups)):
        G = [G] if type(G) == str else G
        lo, hi, _ = vm.region(i)
        cursor = lo
        minima = []
        for key in G:
            d = full(key)
            assert d["l"] == cursor < d["h"] <= hi
            cursor = d["h"]
            light = kind == "wide45" or (kind in ("mixed44", "mixed45") and j == 0)
            assert d["light"] == light
            minima.append(choose(i, n, I, j, key))
        assert cursor == hi
        rad += min(minima)
        assert not usevar or len(G) == 1
        keys.append(G[0])
    rad /= p
    assert all(
        len({full(x)["half"] for x in ([G] if type(G) == str else G)}) == 1
        for G in groups
    )
    if usevar:
        assert all(full(i)["half"] for i in keys)
        rad += sum(credit(i, j, "printed") for i, j in combinations(sorted(keys), 2))
    else:
        rad -= sum(60 * (p - 1) for i in keys if not full(i)["half"])
    return rad + angular


four = policy["many"]


def fourcase(I):
    # For index 3 we reserve 60 for each of the other marks in the entire
    # radial band, even though its first part pays only half the actual price.
    j3 = [four[3][0], policy["limited"]] if max(I) <= 3 else four[3]
    groups = [j3 if i == 3 else four[i] for i in I]
    w = Q(0)
    for j, (i, G) in enumerate(zip(I, groups)):
        G = [G] if isinstance(G, str) else G
        lo, hi, _ = vm.region(i)
        ss = []
        for key in G:
            d = full(key)
            assert d["l"] == lo < d["h"] <= hi and not d["light"]
            lo = d["h"]
            ss.append(choose(i, 0, I, j, key))
        assert lo == hi
        w += min(ss) / 4
        if not all(full(key)["half"] for key in G):
            w -= 180
    return w, groups


def flatten(groups):
    return [k for g in groups for k in ([g] if type(g) == str else g)]


def replay_previous():
    assert set(json.loads(Path("rad-verified.json").read_text())) == set(rows)
    assert len(ledger["policy"]) == 1155
    for key in rows:
        norm(key)
    pairs = sorted(
        {
            (i, j)
            for n, I, test, keys in ledger["policy"]
            for i, j in combinations(sorted(keys), 2)
        }
    )
    assert len(pairs) == 456
    with Pool(14) as pool:
        precalc.update(pool.map(preload, pairs, chunksize=1))
    first = calculate("printed", False)
    assert Q(6677860418, 10**6) < first[0][0] < Q(6677860419, 10**6)
    assert density(Q(6677860, 1000)) < arb(Q(504110370575186, 10**15))
    print("Prior minimum verified", float(first[0][0]))
    return calculate("legal", True)


def proof():
    original = replay_previous()
    assert set(vm.marked).isdisjoint(rows)
    assert len(vm.marked) == 81
    with Pool(16) as pool:
        checked = dict(
            zip(vm.marked, pool.map(vm.verify, list(vm.marked), chunksize=1))
        )
    rows.update(vm.marked)
    used = set()
    revised = {
        (n, tuple(I)): (groups, kind, var)
        for n, I, groups, kind, var in policy["selected"]
    }
    assert len(revised) == len(policy["selected"]) == 47
    wedges = {
        k: Q(x) for k, x in json.loads(Path("wedge-gains.json").read_text()).items()
    }
    assert wedges["two"] > 6790 and wedges["three"] > 7740
    free46 = Q(json.loads(Path("fortysix.json").read_text())["free46"])
    assert free46 > 3900
    table = []
    for base, p, n, I, test, lin, cross, angular in original:
        w = base
        method = "original"
        groups = []
        if p == 4:
            w, groups = fourcase(I)
            test = "none"
            method = "four marks"
        elif (n, I) in revised:
            groups, test, var = revised.pop((n, I))
            w = value(n, I, groups, test, var)
            method = "direct with variance" if var else "direct"
        elif not p and n == 46:
            assert test == "free46" and cross == 0
            w = lin + g.base(46) + free46
            method = "refined tolerance"
        elif not p and n == 45:
            assert test == "both45" and cross == 0
            # One selected neighbor is in (2.28, 2.50), or there is none.
            # In the latter case all three shells coincide with the near set.
            empty = lin + wedges["three"]
            print("n=45, no middle, third shell complete", float(empty))
            cursor = 2280
            occupied = []
            groups = policy["far"]
            for key in groups:
                row = full(key)
                assert row["i"] == -2 and row["n"] == n and row["p"] == 1
                assert not row["light"] and row["l"] == cursor < row["h"] <= 2500
                cursor = row["h"]
                W, r, v = norm(key)[3:]
                assert W + n * r == Q(checked[key])
                occupied.append(W + n * r + wedges["two"])
                print("n=45, no middle, additional site", key, float(occupied[-1]))
            assert cursor == 2500
            w = min([empty] + occupied)
            method = "far split"
            test = "two or three"
        if n in (44, 45) and I and min(I) == 7:
            # The second Li shell excludes 2.25. Keep the identical near set.
            assert p < 4 and test == "first" + str(n)
            both = "both" + str(n)
            assert tests[both][:4] == [n, 2, 505, tests[test][3]]
            assert tests[test][:3] == [n, 1, 505]
            w += gains[both] - gains[test]
            assert w > 10000
            test = both
            method = "use full second shell"
        if base > w:
            assert p == 4 and test == "none"
            w = base
            method = "original"
            # Retain the checked four-mark references for comparisons.
        used.update(flatten(groups))
        assert w > Q(79524589, 10000), (n, I, float(w))
        table.append((w, p, n, I, test, base, method, " ".join(flatten(groups))))
    assert not revised and set(checked) == used
    table.sort()
    assert len(table) == 1155
    with open("coverage.csv", "w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(
            [
                "near_count",
                "middle_count",
                "middle_bands",
                "test",
                "previous_gain",
                "gain",
                "method",
                "new_witnesses",
            ]
        )
        for w, p, n, I, test, base, method, keys in table:
            label = (
                "all"
                if p == 4
                else "<=42"
                if n == 42
                else ">=46"
                if n == 46
                else str(n)
            )
            writer.writerow(
                [
                    label,
                    ">=4" if p == 4 else str(p),
                    " ".join(map(str, I)),
                    test or "none",
                    format(float(base), ".9f"),
                    format(float(w), ".9f"),
                    method,
                    keys,
                ]
            )
    print("Methods", dict(Counter(row[6] for row in table)))
    for p in range(5):
        row = next(i for i in table if i[1] == p)
        print("Minimum for", p, "marks", float(row[0]), row[2:5])
    print("Minimum gain", float(table[0][0]))
    print("Crop", display(V * Q(13, 10) ** 5 - c.loss + Q(79524589, 10000 * unit)))
    print("Without exterior", display(density(Q(79524589, 10000), Q(1))))
    print("With exterior", display(density(Q(79524589, 10000))))
    assert density(Q(79524589, 10000), Q(1)) < arb(Q(504053161709694, 10**15))
    assert density(Q(79524589, 10000)) < arb(Q(504048841974098, 10**15))
    print("PASS 1155 cases. Unrestricted density in dimension five < 0.504048841974098")


if __name__ == "__main__":
    proof()
