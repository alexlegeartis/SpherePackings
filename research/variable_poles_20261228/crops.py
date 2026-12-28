"""Optional replay of the external crop calculations supporting EXTERIOR.md."""

import argparse
import json
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path

from exterior import CROP, SP2
from flint import arb, ctx
from flint import fmpq as Q

GAINS = {5: Q(56635306414621, 10**16), 6: Q(4360481278, 10**12)}

LI = {
    5: "c1f95d7f3f507f2fe4ab7b57f01432007da5d012d9d41c797230fc80df35b1f2",
    6: "ea2131d8a486fb5322c920f99386dd9a5dfa2da819c32168984606687025eef1",
}
SCRIPTS = [
    ("a44/audit.py",),
    ("a44/d5/proof.py",),
    ("a32/reopt_final.py",),
    ("a45/verify.py",),
    ("a44/d6/refined/proof.py", "--full"),
    ("a45/d7/localized_verify.py",),
    ("a32/local_counts.py",),
]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sp2", type=Path)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    root = args.sp2.resolve()

    def git(*args):
        return subprocess.check_output(["git", *args], cwd=root, text=True).strip()

    assert git("rev-parse", "HEAD") == SP2
    assert not git("status", "--porcelain", "--", "sprint", "flags")
    print("sp2", SP2, flush=True)
    ctx.prec = 256
    for n, digest in LI.items():
        path = root / "external/Felpix-Studios_sphere-packing/preprints/D5-D7/data"
        raw = (path / f"D{n}/D{n}_BONF_R8_5_2BLK.json").read_bytes()
        assert sha256(raw).hexdigest() == digest
        data = json.loads(raw)
        radius = Q(data["R_sq"])
        assert radius == {5: Q(169, 100), 6: Q(167, 100)}[n]
        volume = (arb.pi() * radius) ** Q(n, 2) / (1 + arb(n) / 2).gamma()
        assert volume - Q(data["M0"][-1][-1]) / 2 + GAINS[n] > CROP[n]
        print(f"Li D{n}", digest, f"crop > {CROP[n]}", flush=True)
    env = dict(
        os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1"
    )

    def check(cmd):
        script, *opts = cmd
        command = [sys.executable, "-Bu", "sprint/" + script, *opts]
        result = subprocess.run(
            command, check=True, cwd=root, env=env, text=True, stdout=subprocess.PIPE
        )
        return (
            "PASS " + " ".join(cmd) + "\n" + "\n".join(result.stdout.splitlines()[-4:])
        )

    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        for report in pool.map(check, SCRIPTS):
            print(report, flush=True)


if __name__ == "__main__":
    main()
