"""Replay the 7D proof against selected files from two exact Git revisions."""

import argparse
import io
import os
import subprocess
import sys
import tarfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
SP2 = "fcd7f658e7b1b15bf1811608e59fe8775300dc1a"
SP = "a02c3e5b5449c50e5ff5dd5c103c4a52074eea28"


def extract(repo, revision, target, *parts):
    data = subprocess.check_output(
        ["git", "-C", str(repo), "archive", "--format=tar", revision, "--", *parts]
    )
    with tarfile.open(fileobj=io.BytesIO(data), mode="r:") as archive:
        archive.extractall(target, filter="data")


def run(args, tmp):
    u = tmp / "sp2"
    s = tmp / "sphere"
    extract(
        args.sp2,
        SP2,
        u,
        "sprint/a45/d7",
        "sprint/a39",
    )
    extract(
        args.sphere,
        SP,
        s,
        "research/natural_upper_20261230/inputs.py",
        "research/variable_poles_20261228/exterior.py",
    )
    d7 = u / "sprint/a45/d7"
    ext = s / "research/natural_upper_20261230/inputs.py"
    env = dict(
        os.environ,
        UPSTREAM_D7=str(d7),
        OPENBLAS_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
    )
    env.pop("HESSE7_COEFF", None)
    jobs = {
        "exterior7": [ext, "7", u],
        "seven": [ROOT / "proof.py", str(args.jobs)],
    }
    out = args.logs or tmp / "record"
    out.mkdir(exist_ok=True, parents=True)

    def verify(item):
        name, cmd = item
        print(f"Checking {name}", flush=True)
        path = out / (name + ".log")
        with path.open("w") as stream:
            run = subprocess.run(
                [sys.executable, "-B", "-u", *cmd],
                cwd=tmp,
                check=False,
                env=env,
                stdout=stream,
                stderr=subprocess.STDOUT,
            )
        lines = path.read_text().splitlines()
        if run.returncode:
            raise RuntimeError(name + "\n" + "\n".join(lines[-20:]))
        print(f"{name} {lines[-1]}", flush=True)

    with ThreadPoolExecutor(max_workers=min(args.jobs, 2)) as pool:
        list(pool.map(verify, jobs.items()))
    print("ALL PASS. Unrestricted density in D7 < 0.316129774346961.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sp2", type=Path)
    parser.add_argument("sphere", type=Path)
    parser.add_argument(
        "--logs", type=Path, help="optional output directory for the logs"
    )
    parser.add_argument("--jobs", type=int, default=4)
    with TemporaryDirectory() as work:
        run(parser.parse_args(), Path(work))
