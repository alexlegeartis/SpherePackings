"""Replay the unrestricted sphere-packing record archive, without network access."""

import csv
from collections import Counter
from dataclasses import dataclass
from datetime import datetime, timedelta, timezone
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from functools import cache
from itertools import groupby
import json
from math import factorial, isqrt, prod
from pathlib import Path
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "research/lower_bounds_1_96_20261122"))
from verify_table import build_candidates, pi_interval, unit_ball_squared

DIMS = range(1, 97)
START = "2026-11-10"
END = "2026-12-31"
MSK = timezone(timedelta(hours=3))
REPO = "https://github.com/alexlegeartis/SpherePackings"
PI_LO, PI_HI = pi_interval()
V2 = {d: unit_ball_squared(d, PI_LO) for d in DIMS}


@dataclass(frozen=True)
class Step:
    d: int
    when: str
    kind: str
    credit: str
    method: str
    q: Q  # squared center density or a certified lower endpoint
    source: str
    key: str


PROJECT = "Alexey Kravatskiy"


def contributor(credit):
    return "This project" if credit == PROJECT else credit


def rows(name):
    with (HERE / name).open(encoding="utf-8", newline="") as src:
        return list(csv.DictReader(src))


def data(name):
    return json.loads((ROOT / "research" / name).read_text())


def opening_bounds():
    """The pre-race comparison, including the retrospective section audits."""
    low, high = {}, {}
    for r in data("lower_bounds_1_96_20261122/cohn_inputs.json")["rows"]:
        d = r["dimension"]
        factors = [(Q(base), 2 * Q(exp)) for base, exp in r["center_density_factors"]]
        assert all(e.denominator == 1 for _, e in factors)
        low[d] = prod(base ** int(e) for base, e in factors)
    # This November snapshot already contains the first project construction.
    low[36] = Q(2**18, 3**10)**2
    for r in data("lattice_lower_49_96_20261122/catalog.json")["rows"]:
        d, prior = r["dimension"], r["prior"]
        low[d] = Q(prior["center_density_squared"])
        high[d] = Q(prior.get("center_density_squared_upper", low[d]))
    for r in data("covering_and_deep_cosets_20261115/sections_results.json")["improved_controls"]:
        d = r["dimension"]
        if Q(r["density_squared"]) > low[d]:
            assert r["derived_not_reported_dimension_specific_record"]
            low[d] = high[d] = Q(r["density_squared"])
    for r in data("external_comparison85_90_20261117/comparison.json")["rows"]:
        d = r["dimension"]
        if d in (89, 90):
            low[d] = Q(r["external_center_density_squared_lower"])
            high[d] = Q(r["external_center_density_squared_upper"])
    assert low.keys() == set(DIMS)
    return low, low | high


def literature():
    seen = set()
    for r in rows("literature.csv"):
        key, link = r["id"], r["source"]
        assert key not in seen and r["date"] < START and r["note"]
        seen.add(key)
        if not link.startswith("https://"):
            assert (HERE / link.split("#")[0]).exists(), link
        for item in r["center_squares"].split():
            d, q = item.split("=")
            yield Step(int(d), r["date"], r["kind"], r["credit"],
                       r["method"], Q(q), link, key)


@cache
def existence_base(d):
    # A finite sum below zeta(d) and an upper bound on V_d. Keep the
    # resulting rational lower endpoint small enough for a readable export.
    zeta_lower = sum(Q(1, k**d) for k in range(1, 65))
    return (zeta_lower / 2**(d-1))**2 / unit_ball_squared(d, PI_HI)


def existence_bound(d, factor):
    q = factor**2 * existence_base(d)
    return Q(q * 10**55 // 1, 10**55)


def product(date, left, right):
    # Expand nested products into their original factors. For example, the
    # early 96D checkpoint is 32 FCC blocks, not a purported 93D discovery.
    factors = []
    for e in (left, right):
        factors.extend(map(int, e.key.split("+")) if e.kind == "product" else [e.d])
    factors.sort(reverse=True)
    parts = [f"{d}D" if n == 1 else f"({d}D)^{n}" for d, n in Counter(factors).items()]
    return Step(sum(factors), date, "product", "", " × ".join(parts),
                left.q * right.q, "SOURCES.md#products", "+".join(map(str, factors)))


def historical(events=None):
    # For equal dates take the best direct evidence first, then form
    # products. A product can use a smaller product from the same date.
    archive = {d: [Step(d, "", "start", "", "Simple cubic grid", Q(1, 4**d),
                        "SOURCES.md#starting-point", "grid")] for d in DIMS}
    events = list(literature() if events is None else events)
    e_hi = sum(Q(1, factorial(k)) for k in range(31)) + Q(1, 30 * factorial(30))
    for d in range(2, 97):
        bounds = [("1905", "Hermann Minkowski", 1, "minkowski"),
                  ("1947", "C. A. Rogers", d / (e_hi * (1 - e_hi**-d)), "rogers47"),
                  ("1992", "Keith Ball", d-1, "ball")]
        for date, credit, factor, key in bounds:
            events.append(Step(d, date, "formula", credit, "Lattice existence",
                               existence_bound(d, factor), "SOURCES.md#existence-bounds", key))
    events.sort(key=lambda e: (e.when, e.d, -e.q))
    for date, group in groupby(events, key=lambda e: e.when):
        for event in group:
            chain = archive[event.d]
            if event.q > chain[-1].q:
                chain.append(event)
        for d in range(4, 97):
            q, j = max(((archive[i][-1].q * archive[d-i][-1].q, i)
                        for i in range(1, d//2 + 1)), key=lambda pair: pair[0])
            if q > archive[d][-1].q:
                archive[d].append(product(date, archive[j][-1], archive[d-j][-1]))
    return archive


def git(*args, stdin=None):
    return subprocess.check_output(["git", *args], input=stdin, cwd=ROOT, text=True)


@cache
def timestamps():
    result = {}
    for item in git("log", "--format=%H %ct").splitlines():
        sha, stamp = item.split()
        result[sha] = datetime.fromtimestamp(int(stamp), MSK).isoformat(" ")[:19]
    return result


def reports(filename="reports.csv"):
    reports = rows(filename)
    objects = []
    for r in reports:
        path = r["evidence"].split("#")[0].rstrip("/")
        assert path and r["commit"] in timestamps(), f"Full Git history needed for {r}"
        objects.append(f'{r["commit"]}:{path}')
    kinds = git("cat-file", "--batch-check=%(objecttype)",
                stdin="\n".join(objects) + "\n").splitlines()
    for r, kind in zip(reports, kinds, strict=True):
        sha = r["commit"]
        assert kind in ("tree", "blob"), (r["evidence"], sha)
        link = f'{REPO}/{kind}/{sha}/{r["evidence"]}'
        date = r.get("date_override") or timestamps()[sha]
        assert START <= date[:10] <= END and date <= timestamps()[sha], r
        yield Step(int(r["dimension"]), date, "race", r.get("credit", PROJECT), r["method"],
                   Q(r["center_squared"]), link, sha)


def order(e):
    # External dates have day precision. In 11D the dated external
    # construction follows the two project records it built on.
    return e.when[:10], e.when[11:] or "23:59:59"


def replay():
    archive = historical()
    opening, ceiling = opening_bounds()
    for d, steps in archive.items():
        assert steps[-1].q == opening[d], (d, steps[-1], opening[d])
    for event in sorted(reports(), key=order):
        chain = archive[event.d]
        previous = chain[-1].q if chain[-1].kind == "race" else ceiling[event.d]
        assert event.q > previous, f"Tie or regression in {event.d}D at {event.key}"
        chain.append(event)
    for d, candidates in build_candidates().items():
        assert archive[d][-1].q == max(c[0] for c in candidates), f"Catalog mismatch in {d}D"
    return archive


def check_releases(archive):
    """Catch missing published steps even if a later record hides the omission."""
    name = "LOWER_BOUNDS_1_96.md"
    releases = git("log", "--format=%H", "--", name).splitlines()
    for sha in releases:
        day, time = timestamps()[sha].split()
        text = git("show", f"{sha}:{name}")
        table = re.findall(r"^\|\s*(\d{1,2})\s*\|\s*[^0-9|]*([0-9.e+-]+)\s*\|", text, re.M)
        assert len(table) == 96, sha
        for number, printed in table:
            d = int(number)
            # A dated notebook or preprint can predate its first appearance in Git.
            q = next(e.q for e in reversed(archive[d]) if order(e) <= (day, time))
            assert Q(printed)**2 <= q * V2[d], (d, sha, printed)
    return len(releases)


@cache
def density(d, q):
    """Round occupied volume down to 18 significant digits using integer arithmetic."""
    if d == 1:
        return "1"
    square = q * V2[d]
    digits = 90
    n = isqrt(square.numerator * 10**(2*digits) // square.denominator)
    s = str(n)
    assert len(s) >= 18
    return f"{s[0]}.{s[1:18]}e{len(s) - 1 - digits}"


def gain(ratio):
    """Compute 100 (sqrt(ratio) - 1) without cancellation near one."""
    assert ratio >= 1
    with localcontext() as ctx:
        ctx.prec = 40
        diff = Decimal(ratio.numerator - ratio.denominator) / ratio.denominator
        return 100 * diff / ((diff + 1).sqrt() + 1)


def percent(ratio):
    p = gain(ratio)
    if not p:
        return "—"
    if p >= 10**6:
        return f"+{p:.4e}%"
    if p < Decimal("0.001"):
        return f"+{p:.4e}%"
    return "+" + f"{p:,.4f}".rstrip("0").rstrip(".") + "%"
