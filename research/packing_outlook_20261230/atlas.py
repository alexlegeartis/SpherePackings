"""Reconcile both unrestricted tables and export the research shortlist."""
import csv
from fractions import Fraction as Q
import io
import sys

from targets import HERE, RESEARCH, dens, gain, require, rows

sys.path.insert(0, str(RESEARCH / "lower_bounds_1_96_20261122"))
from verify_table import build_candidates


def plan(n):
    if n in [1, 2, 3, 4, 8, 24]:
        return "Catalog optimum", "The lower and upper bounds coincide"
    if n in [5, 6, 7, 9, 10, 12, 13, 15, 16, 17, 18]:
        return "Long term", "This survey found no verified route to a 1% gain"
    if n == 11:
        return "Secondary", "Try a different transverse code for the Witt layers"
    if n == 14:
        return "Change model", "Change the geometry of the layers or the horizontal phases"
    if 19 <= n <= 23:
        return "Long term", "Redesign the Leech projection or the layers themselves"
    if n == 26:
        return "Change model", "Change the contact pattern of the eight translates or add translates"
    if n in [25, 27, 28, 32]:
        return "Long term", "Try a new glue code or base lattice"
    if n in [29, 30, 31]:
        return "Secondary", "Vary the Vardy code and the periods of the shifts jointly"
    if n in [33, 35]:
        return "Change model", "Go beyond the tested pairs of D5 or D7 layers"
    if n in [34, 36, 37, 38]:
        return "Secondary", "Choose a different glue code for E7 blocks and optimize the exterior metric jointly"
    if n == 39:
        return "Secondary", "Test the first set of tilts with 16 masks and a target of 5814 sites"
    if 40 <= n <= 45:
        return "Long term", "Try new normals and shifts in sections of P48"
    if n in [46, 47]:
        return "Change model", "The standard simplex projection using one minimum guarantee cannot yield 1%"
    if n in [48, 72, 80, 92]:
        return "Long term", "Investigate sections and extensions of the base lattice"
    if 49 <= n <= 52:
        return "Priority", "Try one real shift of P48n and check short vectors"
    if 53 <= n <= 64:
        return "Priority", "Seek 1035 labels instead of 1024 in the common Barnes–Wall construction"
    if n in [65, 66, 67]:
        return "Secondary", "Recheck the normal layer coloring after replacing the Barnes–Wall code"
    if 68 <= n <= 70:
        return "Secondary", "Change the configuration of projected Γ72 layers"
    if n in [71, 79, 90, 91]:
        return "Change model", "The tested loss formula for a single simplex leaves less than 1%"
    if 73 <= n <= 77:
        return "Secondary", "Try shifts outside the known Γ72 phases or new transverse lattices"
    if n == 78:
        return "Secondary", "Test sparse E6* with period three and at least 553 of 729 sites"
    if n in [81, 82]:
        return "Secondary", "Seek a deeper MW80 shift and check subsequent shells"
    if n == 83:
        return "Priority", "Vary three MW80 shifts jointly with the rank-three Gram matrix"
    if n in [84, 85]:
        return "Secondary", "Uniform continuation of the known MW80 depth falls short of 1%"
    if 86 <= n <= 89:
        return "High risk", "Mix norms in MW92 and search for asymmetric or dependent choices"
    if 93 <= n <= 96:
        return "Change model", "Leave the tested MW92 plane or use partial layers"
    raise ValueError(n)


def build():
    choices = build_candidates()
    require(set(choices) == set(rows) == set(range(1, 97)), "catalog range")
    with (RESEARCH.parent / "records/upper.csv").open() as f:
        upper = {int(r["dimension"]): r for r in csv.DictReader(f)}
    out = io.StringIO()
    w = csv.writer(out, lineterminator="\n")
    w.writerow(["n", "project_credit", "reference", "occupied_lower", "occupied_upper",
                "center_squared_reference", "center_squared_times_1.01_squared", "priority", "experiment"])
    for n in range(1, 97):
        require(dens[n] == max(v[0] for v in choices[n]), "disagreement in dimension "+str(n))
        r = rows[n]
        low, high = r["occupied_lower"], upper[n]["occupied_upper"]
        require(Q(low) <= Q(high), "upper bound")
        w.writerow([n, int("Kravatskiy" in r["credit_or_inputs"]), r["method"], low, high,
                    str(dens[n]), str(gain**2*dens[n]), *plan(n)])
    return out.getvalue()


if __name__ == "__main__":
    result = build()
    path = HERE / "dimensions.csv"
    if sys.argv[1:] == ["--write"]:
        path.write_text(result)
    require(path.read_text() == result, "dimensions.csv changed")
    print("Both unrestricted lower-bound series agree in dimensions 1 to 96.")
