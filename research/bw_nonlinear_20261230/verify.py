"""Reproduce the exact results, or check a candidate list of BW labels."""
import argparse
import ast
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / "packing_outlook_20261230"
BW = HERE.parent / "bw64_layers_20261212"


def numbers(values):
    return " ".join(map(str, values)) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--search", action="store_true", help="also repeat the sampled searches")
    group.add_argument("--candidate", type=Path, help="check a JSON array of 27-bit BW labels")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Use Python without -O.")
    gens = json.loads((BW / "section-55.json").read_text())["generators"]
    graph = json.loads((OLD / "graph.json").read_text())
    basis = graph["basis_low_bit_first"]
    edges = graph["forbidden_xor"]
    assert graph["vertices"] == 65536 and len(edges) == 1919
    assert basis == gens + [1, 2, 4, 8, 16, 177561]
    if args.candidate:
        labels = json.loads(args.candidate.read_text())
        if (type(labels) is not list or not 1 <= len(labels) <= 1184
                or any(type(a) is not int or not 0 <= a < 2**27 for a in labels)):
            parser.error("Expected a JSON array with 1 to 1184 integers in [0, 2^27).")
    else:
        labels = [0]
        for x in gens:
            labels += [x ^ y for y in labels]
        print("Checking the reference sections", flush=True)
        subprocess.run([sys.executable, "-B", OLD / "chain.py"], check=True, cwd=OLD)

    env = os.environ.copy()
    env.setdefault("OMP_NUM_THREADS", str(min(24, os.cpu_count() or 1)))
    env.setdefault("OMP_STACKSIZE", "16M")
    with tempfile.TemporaryDirectory() as output:
        def run(name, *params, data=""):
            print(name, *params, flush=True)
            binary = Path(output) / name
            subprocess.run([env.get("CXX", "g++"), "-std=c++17", "-O3", "-march=native",
                            "-fopenmp", "-Wall", "-Wextra", "-Wshadow",
                            HERE / (name + ".cpp"), "-o", binary], check=True)
            status = subprocess.run([binary, *map(str, params)], input=data, text=True, env=env)
            if status.returncode:
                raise SystemExit(f"{name} exited with code {status.returncode}")

        run("geometry", data=numbers(basis + edges + [len(labels)] + labels))
        if args.candidate:
            return
        tree = ast.parse((OLD / "chain.py").read_text())
        roots = next(ast.literal_eval(stmt.value) for stmt in tree.body
                     if isinstance(stmt, ast.Assign) and isinstance(stmt.targets[0], ast.Name)
                     and stmt.targets[0].id == "ROOTS")
        assert len(roots) == 8 and all(len(row) == 8 for row in roots)
        run("symmetry", data=numbers(sum(roots, [])))
        run("overlap")
        run("subspaces")
        run("full")
        if args.search:
            run("mixed", 1000, 3000)
            run("moves", 100, 8000, data=numbers(edges))
            run("five", 131072)
            run("fresh", 50000)


if __name__ == "__main__":
    main()
