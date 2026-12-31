"""Read only pinned JSON data from the author's ZIP and check inputs by content."""

from pathlib import Path
import sys, os, json, zipfile, hashlib

if not __debug__:
    raise RuntimeError("Enable assertions")


def digest(b):
    return hashlib.sha256(b).hexdigest()


dest = Path("nw/certificates")
dest.mkdir(parents=True, exist_ok=True)
sp2 = Path(os.environ["U"]).resolve().parents[2]
assert Path(os.environ["A"]).resolve() == sp2 / "sprint/a44"
sphere = Path(os.environ["SPHERE"]).resolve() / "research"
z = Path(sys.argv[1])
assert (
    digest(z.read_bytes())
    == "d86f01fc4f7e3d5c0b403ea11887b615b1a24f493b1a343d3564f489cbb8c8dc"
)
with zipfile.ZipFile(z) as f:
    files = json.loads(f.read("Haeuurin_II_D5/notes/upstream.json"))
    assert len(files) == 48
    for name, value in files.items():
        path = (sp2 if name.startswith(("sprint/", "flags/")) else sphere) / name
        assert digest(path.read_bytes()) == value, name
    names = [
        "tests",
        "radial",
        "fee",
        "li",
        "both44",
        "both45",
        "first43",
        "first44",
        "first45",
        "free43",
        "free44",
        "free46",
        "mixed44",
        "mixed45",
        "wide44",
        "wide45",
    ]
    for name in names:
        data = f.read("Haeuurin_II_D5/certificates/" + name + ".json")
        json.loads(data)
        (dest / (name + ".json")).write_bytes(data)
li = (
    sp2
    / "external/Felpix-Studios_sphere-packing/preprints/D5-D7/data/D5/D5_BONF_R8_5_2BLK.json"
)
assert (
    digest(li.read_bytes())
    == "c1f95d7f3f507f2fe4ab7b57f01432007da5d012d9d41c797230fc80df35b1f2"
)
assert json.loads(li.read_bytes()) == json.loads((dest / "li.json").read_bytes())
print("PASS archive SHA-256, 48 pinned inputs, Li data and 16 certificate files")
