"""Reproduce the 16D bound with the pinned sp2 verifier sources."""

import argparse
from copy import deepcopy
from hashlib import sha256
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from check import CLAIM, HERE, flat, read, require, run
from control import check_control


def stage(upstream, tmp):
    """Run only the listed files, in an isolated copy of the upstream layout."""
    files = json.loads((HERE / "sources.json").read_bytes())
    for name, digest in files.items():
        src = upstream / name
        if name.startswith("external/alexlegeartis_SpherePackings/"):
            own = HERE.parents[1] / name.split("/", 2)[2]
            if own.is_file():
                src = own
        raw = src.read_bytes()
        require(sha256(raw).hexdigest() == digest, f"source mismatch for {src}")
        dest = tmp / name
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(raw)
    print("Matched", len(files), "source and data digests", flush=True)


def radial_test(script, doc, proposal):
    """Cross-check the replacement by Urban's recurrence and negative exponent."""
    spec = importlib.util.spec_from_file_location("radial_check", script)
    checker = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(checker)
    updated = deepcopy(doc)
    block = updated["G"][0]
    block[0] = [proposal["g"], *proposal["c"]]
    for row, value in zip(block[1:], proposal["c"], strict=True):
        row[0] = value
    # Keep the base z in the input, since it defines the long-edge comparison.
    checker.tests(proposal["z"], updated, proposal["upper"])


def execute(script, *args):
    print("Running", script.parent.name + "/" + script.name, flush=True)
    subprocess.run([sys.executable, "-B", script, *args], cwd=script.parent, check=True)


def replay(upstream, method, jobs, *, package=HERE, digest=CLAIM):
    require(__debug__, "enable Python assertions")
    require(1 <= jobs <= 64, "use between 1 and 64 workers")
    doc = read(package / "claim.json", digest)
    proposal = json.loads((package / "origin.json").read_bytes())
    ratio = run(doc, proposal)
    with TemporaryDirectory() as temp:
        tmp = Path(temp)
        stage(upstream, tmp)
        old = flat(tmp)
        require(old["caps"][0]["cap"] == doc["caps"][0]["cap"], "projection mismatch")
        require(ratio < check_control(tmp), "dual comparison failed")
        tools = tmp / "followup/solo16/universal"
        data = tmp / "followup/general16"
        execute(tools / "weights.py")
        for rule in ("varying", "trace", "flat", "diamond"):
            execute(data / rule / "check.py")
        execute(data / "diamond/table.py", tmp / "table.json")
        require((tmp / "table.json").read_bytes() == (data / "diamond/table.json").read_bytes(),
                "overlap table mismatch")
        radial_test(data / "radial/check.py", doc, proposal)
        if method == "preflight":
            print("Preflight passed. Multivariate checks skipped.")
            return ratio
        claim = tmp / "claim.json"
        claim.write_bytes((package / "claim.json").read_bytes())
        require(sha256(claim.read_bytes()).hexdigest() == digest, "input changed")
        if method in ("interval", "both"):
            execute(tools / "verify.py", "--jobs", str(jobs), claim)
        if method in ("integer", "both"):
            execute(tools / "crosscheck.py", "--jobs", str(jobs), claim)
    print("PASS", method, "16D unrestricted density <=", ratio, "<", proposal["upper"])
    return ratio


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sp2", type=Path, required=True, help="local sp2 repository root")
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--method", choices=("both", "interval", "integer", "preflight"),
                        default="both")
    args = parser.parse_args()
    replay(args.sp2, args.method, args.jobs)
