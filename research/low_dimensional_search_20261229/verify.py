"""Replay the exact checks. The optional heuristic search runs separately."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def main():
    root = Path(__file__).resolve().parent
    env = os.environ.copy()
    env.setdefault("OMP_NUM_THREADS", "4")
    with tempfile.TemporaryDirectory() as work:
        binary = Path(work)/"layers"
        subprocess.run(["g++", "-std=c++17", "-Wall", "-Wextra", "-O3",
                        "-march=native", "-fopenmp", str(root/"layers.cpp"),
                        "-o", str(binary)], check=True)
        for script in ("sixth.py", "cross.py", "scales.py",
                       "hexagonal12.py", "section18.py"):
            subprocess.run([sys.executable, "-B", str(root/script)], check=True, env=env)
        subprocess.run([binary], check=True, env=env)
    print("All exact checks passed.")


if __name__ == "__main__":
    main()
