"""Run all integer and rational checks, building only in a temporary directory."""
from pathlib import Path
from subprocess import run
from sys import executable
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent


if __name__ == "__main__":
    for script in ("layers.py", "witt.py", "switches.py"):
        run([executable, "-B", script], cwd=HERE, check=True)
    with TemporaryDirectory() as tmp:
        binary = Path(tmp) / "glide"
        run(["g++", "-std=c++20", "-O3", "-Wall", "-Wextra", "-march=native",
             "glide.cpp", "-o", binary], cwd=HERE, check=True)
        run([binary], check=True)
