"""Run the existing cap-501/1000 proof without changing its checked-in logs."""

from fractions import Fraction
from pathlib import Path
import json
import shutil
import subprocess
import sys
import tempfile


def verify_count():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    root = Path(__file__).resolve().parents[2]
    package = root / "verifications/dim16/widened_reconstruction"
    with tempfile.TemporaryDirectory() as tmp:
        target = Path(tmp) / "count"
        shutil.copytree(package / "count", target)
        check = target / "density_kissing16_independent_pair_20261111"
        reports = {}
        for script, filename in (
            ("verify.py", "result.json"),
            ("replay_chain.py", "replay_result.json"),
            ("audit_cyclic.py", "cyclic_audit_result.json"),
            ("replay_gram_integer.py", "gram_integer_replay_result.json"),
        ):
            report = check / filename
            report.unlink(missing_ok=True)
            subprocess.run(
                [sys.executable, script],
                cwd=check,
                check=True,
                stdout=subprocess.DEVNULL,
            )
            reports[script] = json.loads(report.read_text())
            assert reports[script]["status"].startswith("PASS")
        c = reports["verify.py"]
        cap = Fraction(501, 1000)
        assert c["dimension"] == 16 and Fraction(c["cap_exact"]) == cap
        assert list(map(Fraction, c["interval_exact"])) == [-1, cap]
        cyc = reports["audit_cyclic.py"]
        cover = reports["replay_gram_integer.py"]
        assert Fraction(cover["full_unit_cube_covered_exact"]) == 1
        assert (
            cover["exact_cyclic_bernstein_sha256"]
            == cyc["exact_cyclic_bernstein_sha256"]
        )
        assert cover["matches_original_partition_transcript"]
        assert cyc["independent_factor_form_matches_exact_cyclic_polynomial"]
        assert 7724 <= Fraction(c["objective_exact"]) < 7725
        assert 1 - 1 / (2 * Fraction(500, 499)) == cap


if __name__ == "__main__":
    verify_count()
    print("PASS 16D shell count")
