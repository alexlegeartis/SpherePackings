"""Minimum number of reference labels to replace under the BW sufficient test."""
import json
from pathlib import Path
import sys

import numpy as np

from bw import G, check, pivots, polar_quotient, q, span, sufficient
from verify import PAIRS, enough, quadratic, sign_change


def reference(v):
    return quadratic(v) == 0 and (enough(v, 6) or any(
        enough(sign_change(v, pair), 6) for pair in PAIRS))


def main():
    radical = [1 << i for i in range(5)]
    base = G + radical
    check(len(pivots(base)) == 15 and not q(span(base)).any(), "base")
    pair = polar_quotient(27, base)
    check(len(pair) == 2, "orthogonal quotient")
    singular = sorted(int(x) for x in span(pair)[1:] if q(x) == 0)
    check(singular == [23350, 177561], "two possible extensions")
    one, two = singular
    check(not sufficient(span(radical+[one])).any(), "forbidden subspace")
    check(len(pivots(base+[one])) == len(pivots(base+[two])) == 16, "extensions")
    labels = span(base+[two])
    check(not q(labels).any(), "totally singular")
    bad = ~sufficient(labels)
    check(bad.sum() == 1920 and not bad[1:1024].any(), "difference set")
    check(all(reference(v) == (not b) for v, b in zip(labels.tolist(), bad)),
          "independent check with the original BW verifier")
    graph = {"basis_low_bit_first": base+[two], "vertices": 65536, "target": 1035,
             "forbidden_xor": np.flatnonzero(bad)[1:].tolist()}
    path = Path(__file__).with_name("graph.json")
    if sys.argv[1:] == ["--write"]:
        path.write_text(json.dumps(graph) + "\n")
    check(json.loads(path.read_text()) == graph, "graph export")
    # The low ten index bits are coordinates in the reference subspace.
    new = np.arange(1024, 65536)
    sizes = np.repeat(bad[1024:].reshape(63, 1024).sum(axis=1), 1024)
    check(sizes.min() == 26 and sizes.max() <= 40, "forbidden reference labels")
    scale = 10**8
    ceiling = np.zeros(175, dtype=np.int64)
    for x in range(1024, 65536, 1024):
        # Translation by the reference subspace reduces the first word to x.
        support = np.flatnonzero(bad[x:x+1024])
        y = ~bad[x ^ new]
        common = bad[new[y, None] ^ support].sum(axis=1)
        den = len(support)*sizes[y]
        weights = (scale*common+den-1)//den
        top = np.sort(weights)[::-1][:174]
        diag = (scale+len(support)-1)//len(support)
        ceiling = np.maximum(ceiling, diag+np.r_[0, np.cumsum(top)])
    possible = [d for d in range(165) if d*ceiling[d+10] >= scale*(d+11)]
    check(possible == [164], "Cauchy bound")
    print("Any 1035-label set passing the stated test must omit at least 164 reference labels.")
    print("Unresolved branch with >512 reference labels: generator", two,
          "vertices", len(labels), "forbidden nonzero differences", int(bad.sum()-1))


if __name__ == "__main__":
    main()
