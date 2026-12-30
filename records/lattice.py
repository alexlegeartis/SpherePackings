"""Lattice lower bounds, independent of the unrestricted record filter."""

import re
from math import prod

from history import (ROOT, Q, Step, V2, data, git, historical, literature,
                     opening_bounds, order, reports, timestamps)


def lattice_sources():
    excluded = {"codes", "best", "vardy20", "anti", "vardy", "be", "chen", "sw", "bos"}
    for e in literature():
        if e.key in excluded or (e.key == "ls71" and e.d == 64):
            continue
        yield e
    for d, q in [(33, 2), (34, 4), (35, 8), (36, 16), (64, 2**44)]:
        yield Step(d, "1983", "published", "Barnes & Sloane", "Construction D", Q(q),
                   "https://neilsloane.com/doc/Me96.pdf#page=4", "barnes83")


def bounds():
    low, high = opening_bounds()
    for d, factors, *_ in data("lattice_lower_bounds_1_48_20261122/cohn_inputs.json")["rows"]:
        if d != 36:
            low[d] = high[d] = prod(Q(a)**int(2*Q(b)) for a, b in factors)
    return low, high


def replay():
    archive = historical(lattice_sources())
    low, high = bounds()
    for d, chain in archive.items():
        assert chain[-1].q == low[d], (d, chain[-1], low[d])
    for event in sorted(reports("lattice-reports.csv"), key=order):
        chain = archive[event.d]
        assert event.q > max(chain[-1].q, high[event.d]), event
        chain.append(event)
    for row in data("lattice_lower_49_96_20261122/catalog.json")["rows"]:
        d = row["dimension"]
        found = row.get("repository") or row["prior"]
        assert archive[d][-1].q == max(low[d], Q(found["center_density_squared"])), d
    return archive


def check_tables(archive):
    count = 0
    for tag in ("1_48", "49_96"):
        name = f"LATTICE_LOWER_BOUNDS_{tag}.md"
        for h in git("log", "--format=%H", "--", name).split():
            count += 1
            for line in git("show", h + ":" + name).splitlines():
                if not re.match(r"^\| \d+ ", line):
                    continue
                cols = line.split("|")
                d = int(cols[1])
                v = cols[-2] if tag == "49_96" else cols[4 if len(cols)==8 else 3]
                if not re.fullmatch(r"[0-9.eE+*-]+", v.strip()):
                    continue
                q = next(e.q for e in reversed(archive[d]) if e.when <= timestamps()[h])
                assert Q(v.strip(" *"))**2 <= V2[d]*q, (h, d, v)
        current = {}
        for line in (ROOT / name).read_text().splitlines():
            if re.match(r"^\| \d+ ", line):
                cols = line.split("|")
                current[int(cols[1])] = Q(cols[-2 if tag == "49_96" else (4 if len(cols)==8 else 3)].strip(" *"))
        assert len(current) == 48
        for d, v in current.items():
            assert v**2 <= V2[d]*archive[d][-1].q < v**2*(1+Q(1,10**10)), d
    return count
