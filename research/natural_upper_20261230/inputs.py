"""Replays for the exceptional angular arguments in dimensions 5–7 and 51."""
import json
import shutil
import subprocess
import sys
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

from flint import fmpq as Q

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from variable_poles_20261228 import exterior

if not __debug__:
    raise RuntimeError("Enable assertions for the proofs.")

FROZEN = "geometry/dim51/frozen.json"
TRACE = "geometry/dim51/main_trace.bin"
HASH = "0fd59e67c3c9b213cfdb03bfd9002063405bb0640e2b785b67217fd95eb3ae5f"
TRACE_HASH = "5f9748521dfe40c9e5544330a5ac2c123bf06d6767e8618c6519aaad29b30a4d"


def power_geometry():
    """Run the archived angular certificate in isolation, including all six corners."""
    archive = HERE.parents[1] / "verifications/general51_jointp6_20261117"
    raw = (archive / FROZEN).read_bytes()
    assert sha256(raw).hexdigest() == HASH
    assert sha256((archive / TRACE).read_bytes()).hexdigest() == TRACE_HASH
    scripts = ["geometry/verify_caps.py", "replay_geometry.py"]
    with TemporaryDirectory() as tmp:
        path = Path(tmp)
        for name in [FROZEN, TRACE, "jet.py", *scripts]:
            (path / name).parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(archive / name, path / name)
        for script in scripts:
            subprocess.run([sys.executable, "-B", script, "51"], cwd=tmp, check=True,
                           stdout=subprocess.PIPE)
        corners = json.loads((path / "geometry/dim51/caps_result.json").read_bytes())
        assert corners["frozen_sha"] == HASH and len(corners["corners"]) == 6
        cover = json.loads((path / "main_independent_result.json").read_bytes())
        assert cover["input_sha"] == HASH and cover["trace_sha"] == TRACE_HASH
        assert (cover["nodes"], cover["leaves"]) == (106453, 53227)
    return json.loads(raw)


def angular_error(K, pi_upper):
    x = ((K - 1) * pi_upper / (10 * K)) ** 2
    assert 0 < x < 1
    return 1 - (1 - x / 2 + x**2 / 24 - x**3 / 720) / (1 - x / 6 + x**2 / 120)


def low(n, root):
    kernel, seven = exterior.inputs(root)
    k = Q(309016994, 10**9)
    assert 0 < k and (1 + 4 * k)**2 < 5
    seven.k = exterior.KAPPA = k
    exterior.P[n] = {5: Q(857, 100), 6: Q(1627, 20), 7: Q(1851, 2)}[n]
    if n == 7:
        counts = exterior.verify_seven(kernel, seven)
    else:
        exterior.angular_error = angular_error
        counts = exterior.verify_small(n, kernel)
    return exterior.density(n), counts


if __name__ == "__main__":
    n = int(sys.argv[1])
    if n == 51:
        assert power_geometry()["dimension"] == 51
        print("PASS 51D geometry")
    else:
        print(n, low(n, sys.argv[2]))
