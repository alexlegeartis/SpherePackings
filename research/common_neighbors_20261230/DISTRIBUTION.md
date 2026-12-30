# Sphere packing upper bounds, 30 December 2026

[Research note, PDF](note.pdf) · [Two-page numerical appendix](appendix.pdf) · [Consolidated bounds](bounds-1-96.csv) · [Proof and data guide](README.md)

From the top level of the unpacked distribution run the following commands with Python 3.13 and assertions enabled.

~~~bash
sha256sum --quiet -c SHA256SUMS
python -m pip install python-flint==0.9.0 numpy==2.5.4 sympy==1.14.0
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
cd research/common_neighbors_20261230
python test_moments.py
python replay.py --jobs 8
~~~

This rechecks all 300 new upper certificates, 97 dual comparisons and the combined table from local evidence. It takes the preceding tables as input. For the two preceding studies use the following commands from the same directory.

~~~bash
python ../edge_triangles_20261230/verify.py --jobs 8
python ../weighted_lines_20261230/verify.py --jobs 8
~~~

The first study has separate [external inputs and replay instructions](../natural_upper_20261230/README.md). Historical comparison against the registry requires the original project checkout. The archive includes the research data and the Python modules used for the last three replays. Historical links outside that subset refer to the full repository. Search optimizers are optional. No third-party solver binaries or downloaded proof collections are bundled.
