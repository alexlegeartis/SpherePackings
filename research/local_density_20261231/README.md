# Unrestricted sphere packing in dimensions 5–7

31 December 2026 · [Exact decimal comparisons](results.csv) · [Current tables](../../BOUNDS.md)

The three strict upper bounds apply to arbitrary packings of congruent balls. Each calculation improves the local volume inequality and keeps the [30 December exterior estimate](../natural_upper_20261230/PROOF.md#general-57d). The mathematical arguments await independent review.

| Dimension | [30 December project bound](../natural_upper_20261230/results.csv) | Without exterior | With exterior | Evidence |
|---:|---:|---:|---:|---|
| 5 | 0.504159345942135974 | 0.504053161709694 | **0.504048841974098** | [Note](d5/note.pdf) · [1,155 cases](d5/coverage.csv) · [Log](d5/record/result.log) |
| 6 | 0.400172802308226001 | 0.400159281330783 | **0.400126728373247** | [Note](d6/note.pdf) · [Log](d6/record/six.log) |
| 7 | 0.316141764022889815 | 0.316421770541384 | **0.316129774346961** | [Note](d7/note.pdf) · [Log](d7/record/seven.log) |

## What changes in each dimension

- **[5D](d5/README.md)** builds on the joint triangle counts and variance recovery in the [manuscript circulated by Maciej Nowicki](https://zenodo.org/records/25804237). Its reported 0.504110370575186 is the intervening external comparison. Retaining triples with exactly two edges, refining the four-cap integral and matching pair costs to radial tests lower that endpoint by 0.000061528601088. The calculation does not depend on the manuscript's additional volume-allocation argument.
- **[6D](d6/README.md)** limits the number of common graph neighbors for a class of triples. The proof uses the counts of near and middle neighbors when averaging radial tests. Its companion 7D calculation reached 0.316140880000797 and is retained for comparison.
- **[7D](d7/README.md)** uses an angular kernel on each of three nested neighbor sets. Each pair pays according to the number of triples containing it in that set. A joint radial matrix test and two count calculations certify a gain of 1926.382 millionths of volume. All 5,938,765 ordered count triples are covered exactly once. Only this last 7D estimate enters the new registry.

The sources, search notes and geometric assumptions are listed in each package. The corresponding lattice optima were already known.

## Verification

Run the following offline check in this directory with Python 3.13. It verifies the three manifests and recomputes the outward rounding of both endpoints in each dimension from the recorded Arb intervals. The proof replays below perform the underlying calculations.

~~~sh
python -B verify.py
~~~

For the full replays use Git, NumPy 2.5.4 and python-flint 0.9.0 with Python assertions enabled. Set `SP2` to a trusted [sp2 checkout at fcd7f65](https://github.com/JUrban/sp2/tree/fcd7f658e7b1b15bf1811608e59fe8775300dc1a). Use this repository with full history, including [a02c3e5](https://github.com/alexlegeartis/SpherePackings/tree/a02c3e5b5449c50e5ff5dd5c103c4a52074eea28). For 5D and 6D supply the pinned Li JSON inputs as documented in [d5](d5/README.md#replay) and [d6](d6/README.md#replay). Set `NOWICKI_ZIP` to the absolute path of the original 5D research archive. Only its data and input hashes are used. No third-party archive is redistributed.

~~~bash
export SPHERE="$(git rev-parse --show-toplevel)"
export PYTHON="$(command -v python)"
out="$(mktemp -d)"
cp -R d5 "$out/d5"
bash "$out/d5/replay.sh" "$NOWICKI_ZIP" "$SP2" "$SPHERE"
(cd "$out/d5" && A="$SP2/sprint/a44" "$PYTHON" -B crosscheck.py)
cmp d5/coverage.csv "$out/d5/coverage.csv"
"$PYTHON" -B d6/replay.py "$SP2" "$SPHERE" --logs "$out/d6"
"$PYTHON" -B d7/replay.py "$SP2" "$SPHERE" --logs "$out/d7"
~~~

The 5D replay writes extracted inputs and output files in the disposable copy. The 6D replay also checks the earlier 7D result. The final 7D replay runs independently. The exterior logs print the older density at the original local coefficient. Only the exterior fractions carry over.
