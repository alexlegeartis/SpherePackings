"""Replay both proofs against selected files from two exact Git revisions."""

import argparse
import io
import os
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
import subprocess
import sys
import tarfile
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
SP2 = "fcd7f658e7b1b15bf1811608e59fe8775300dc1a"
SP = "a02c3e5b5449c50e5ff5dd5c103c4a52074eea28"
LI = Path(
    "external/Felpix-Studios_sphere-packing/preprints/D5-D7/data/D6/D6_BONF_R8_5_2BLK.json"
)
HASH = "ea2131d8a486fb5322c920f99386dd9a5dfa2da819c32168984606687025eef1"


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
        "sprint/a44/d6",
        "sprint/a45",
        "sprint/a39",
        "flags/external/6/endpoint.log",
    )
    extract(
        args.sphere,
        SP,
        s,
        "research/natural_upper_20261230/inputs.py",
        "research/variable_poles_20261228/exterior.py",
    )
    raw = (args.li or args.sp2 / LI).read_bytes()
    if sha256(raw).hexdigest() != HASH:
        raise ValueError("Li D6 data hash mismatch")
    (u / LI).parent.mkdir(exist_ok=True, parents=True)
    (u / LI).write_bytes(raw)
    d6 = u / "sprint/a44/d6"
    d7 = u / "sprint/a45/d7"
    ext = s / "research/natural_upper_20261230/inputs.py"
    env = dict(
        os.environ,
        UPSTREAM_D6=str(d6),
        UPSTREAM_D7=str(d7),
        OPENBLAS_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
    )
    env.pop("HESSE7_COEFF", None)
    jobs = {
        "old6": [d6 / "refined/proof.py", "--full"],
        "old7": [d7 / "localized_verify.py"],
        "exterior6": [ext, "6", u],
        "exterior7": [ext, "7", u],
        "six": [ROOT / "six.py"],
        "seven": [ROOT / "seven.py"],
        "moments": [ROOT / "check_moments.py"],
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
                env=env,
                stdout=stream,
                stderr=subprocess.STDOUT,
            )
        lines = path.read_text().splitlines()
        if run.returncode:
            raise RuntimeError(name + "\n" + "\n".join(lines[-20:]))
        print(f"{name} {lines[-1]}", flush=True)

    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        list(pool.map(verify, jobs.items()))
    print(
        "ALL PASS. Unrestricted density in D6 < 0.400126728373247 and in D7 < 0.316140880000797."
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sp2", type=Path)
    parser.add_argument("sphere", type=Path)
    parser.add_argument("--li", type=Path, help="path to Li's D6 JSON if outside sp2")
    parser.add_argument(
        "--logs", type=Path, help="optional output directory for seven log files"
    )
    parser.add_argument("--jobs", type=int, default=3)
    with TemporaryDirectory() as work:
        run(parser.parse_args(), Path(work))
