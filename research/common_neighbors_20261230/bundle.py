"""Write a deterministic distribution of the 30 December studies and replay code."""

import argparse
from hashlib import sha256
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

HERE = Path(__file__).resolve().parent
RESEARCH = HERE.parent
ROOT = "SpherePackings-upper-20261230"
STUDIES = (
    "common_neighbors_20261230",
    "edge_triangles_20261230",
    "weighted_lines_20261230",
    "natural_upper_20261230",
    "cyclic_lattice_20261229",
)
EXTRA = (
    "compact_profiles_20261212/verify.py",
    "two_shells_20261225/verify.py",
    "variable_poles_20261228/exterior.py",
)
ALLOWED = {
    ".csv",
    ".json",
    ".md",
    ".tex",
    ".pdf",
    ".txt",
    ".py",
    ".sh",
    ".log",
    ".toml",
}


def collect():
    files = {RESEARCH / p for p in EXTRA}
    for folder in STUDIES:
        files.update(
            p
            for p in (RESEARCH / folder).rglob("*")
            if p.is_file()
            and (p.suffix in ALLOWED or p.name == "SHA256SUMS")
            and not any(k.startswith(".") for k in p.relative_to(RESEARCH).parts)
        )
    return {
        "research/" + str(p.relative_to(RESEARCH)): p.read_bytes()
        for p in sorted(files)
    }


def build(out):
    files = collect()
    guide = (HERE / "DISTRIBUTION.md").read_text()
    for doc in ("note.pdf", "appendix.pdf", "bounds-1-96.csv", "README.md"):
        guide = guide.replace(f"]({doc})", f"](research/{HERE.name}/{doc})")
    files["README.md"] = guide.replace(
        "](../natural_upper_", "](research/natural_upper_"
    ).encode()
    lines = [
        f"{sha256(buf).hexdigest()}  {name}\n" for name, buf in sorted(files.items())
    ]
    files["SHA256SUMS"] = "".join(lines).encode()
    with ZipFile(out, mode="x") as archive:
        for name, buf in sorted(files.items()):
            info = ZipInfo(f"{ROOT}/{name}", (2026, 12, 30, 0, 0, 0))
            info.external_attr = 0o100644 << 16
            archive.writestr(info, buf, compress_type=ZIP_DEFLATED, compresslevel=9)
    with ZipFile(out) as check:
        if check.testzip() is not None:
            raise ValueError("Corrupt distribution")
    print(sha256(out.read_bytes()).hexdigest(), out.name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    build(parser.parse_args().out)
