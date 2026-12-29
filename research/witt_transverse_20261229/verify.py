"""Run the exact checks without generating build products."""
from pathlib import Path
from subprocess import run
from sys import executable


if __name__ == "__main__":
    for name in ("poles", "axial", "columns", "construction", "double"):
        run([executable, "-B", name+".py"], check=True,
            cwd=Path(__file__).resolve().parent)
    print("PASS. Transverse bound and equality family in dimension 11.")
