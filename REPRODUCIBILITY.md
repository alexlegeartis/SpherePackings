# Reproducing a sphere packing result

[Bounds in 1–96D](BOUNDS.md) · [Research catalog](research/CATALOG.md) · [Archive](archive/README.md)

1. Select the dimension and class in the bounds table. Follow a value to the history and its evidence. Density means occupied fraction. A general upper bound also applies to lattices.
2. Check the [counting rules](records/METHODS.md) and the date of the comparison. The four studies of 30 December use distinct checkpoints.
3. Follow the source to its verifier. The [proof instructions](README.md#reproduce) list the dependencies for each series. The [December 31 replay](research/local_density_20261231/README.md#verification) covers the latest unrestricted 5–7D endpoints. The [December 30 replay](README.md#certificates-of-30-december) separates the first study’s external inputs from the three local replays.

## Check the records offline

```sh
python -B research/local_density_20261231/verify.py
python -B records/build.py
python -B -m unittest discover -s records
python -B comparison.py
python -B research/packing_outlook_20261230/atlas.py
```

After updating the evidence, regenerate the histories with `python -B records/build.py --write`, then the research shortlist with `python -B research/packing_outlook_20261230/atlas.py --write`. The catalog marks packages cited by the last step of a record chain as current unless their role is reference material. Earlier checkpoints can remain essential inputs.

## Keeping the catalog current

Use a full Git checkout with Python 3.13, Git and assertions enabled. Run commands at the repository root. The optional documentation checker uses Markdown It to parse tables, links and headings.

```sh
python -m pip install markdown-it-py==4.0.0
python -B tools/check_docs.py
```

The check compares generated tables, research coverage, relative paths and local Markdown anchors. It reports unexpected work files and Cyrillic text in documentation and common source formats. It does not fetch external URLs or reprove mathematical claims. Run the package verifiers separately.

When adding a study, stage its files and add one row to [catalog.csv](research/catalog.csv). Give its primary dimensions as space-separated numbers or ranges, or use `Various` for broad campaigns. Choose the most useful method and a role from the [status guide](research/CATALOG.md#by-status). Use the entry document relative to the package, or `.` for a directory. Preserve the domain of every negative result. Confirm the historical source and any replacement before marking a result superseded.

```sh
python -B tools/catalog.py --write
python -B tools/check_docs.py
git diff --check
```

The catalog includes directories tracked by Git. It reads the working copies of their documents. Use a clean checkout for release checks. Keep pinned snapshots, script inputs and independent replay packages together even when some files have identical contents.
