"""Audit tracked Markdown, including links inside tables. Run from a full checkout."""
from collections import defaultdict
from html import unescape
import os
from pathlib import Path
import posixpath
import re
import subprocess
import sys
import unicodedata
from urllib.parse import unquote, urlsplit

from markdown_it import MarkdownIt

from catalog import ROOT, tracked


def slug(text):
    return "".join(c for c in text.strip().lower()
                   if c in "-_ " or unicodedata.category(c)[0] in "LMN").replace(" ", "-")


def parse(text, parser):
    anchors, links = set(), []
    tokens = parser.parse(text)
    for i, t in enumerate(tokens):
        if t.type == "heading_open":
            label = "".join(c.content for c in tokens[i+1].children if c.type in ("text", "code_inline"))
            base = slug(label)
            anchor = base
            j = 0
            while anchor in anchors:
                j += 1
                anchor = f"{base}-{j}"
            anchors.add(anchor)
        for c in [t] if t.type == "html_block" else t.children or []:
            if c.type == "link_open":
                links.append(c.attrGet("href"))
            elif c.type == "image":
                links.append(c.attrGet("src"))
            elif c.type.startswith("html"):
                for key, value in re.findall(r"""\b(id|name|href|src)\s*=\s*["']([^"']+)["']""", c.content, re.I):
                    if key.lower() in ("id", "name"):
                        anchors.add(value)
                    else:
                        links.append(unescape(value))
    return anchors, links


def target(source, url, files):
    link = urlsplit(url)
    if link.scheme or link.netloc:
        return None
    raw = unquote(link.path)
    path = posixpath.normpath(posixpath.join(posixpath.dirname(source), raw)) if raw else source
    path = path.lstrip("/")
    if path == ".":
        path = ""
    if posixpath.join(path, "README.md") in files:
        path = posixpath.join(path, "README.md")
    return path, unquote(link.fragment)


# The upstream proof snapshot is immutable. See archive/README.md for the two
# misplaced references. The third item is indicator notation parsed as a link.
STAGE = "verifications/dim4/refinement_energy20261115/vendor/D4/verify/stage1_v7/"
BASE = STAGE + "proofs/current/base/new_work/"
THEOREM = BASE + "conditional/AFFINE_LATITUDE_THEOREM.md"
SNAPSHOT_LINKS = {(THEOREM, "affine_latitude_counts.py"),
                  (THEOREM, "affine_latitude_certificates.json"),
                  (BASE+"LOCAL_ENERGY_THEOREMS.md", "r")}


def check_snapshot():
    import hashlib
    import json
    manifest = json.loads(Path(STAGE, "MANIFEST.json").read_text())
    for name in {f for f, _ in SNAPSHOT_LINKS}:
        expected = next(r["sha256"] for r in manifest["files"] if STAGE + r["path"] == name)
        if hashlib.sha256(Path(name).read_bytes()).hexdigest() != expected:
            raise SystemExit(f"Changed snapshot {name}")



def main():
    os.chdir(ROOT)
    check_snapshot()
    subprocess.run([sys.executable, "-B", "research/packing_outlook_20261230/atlas.py"], check=True)
    subprocess.run([sys.executable, "-B", "tools/catalog.py"], check=True)
    subprocess.run([sys.executable, "-B", "records/build.py"], check=True)
    files = tracked()
    folders = {str(d) for f in files for d in Path(f).parents}
    errors, links, anchors = [], set(), {}
    parser = MarkdownIt().enable("table")
    for f in sorted(files):
        if not Path(f).is_file():
            errors.append(f"Missing tracked file {f}")
            continue
        if re.search(r"(^|/)(__pycache__|\.DS_Store|\.ipynb_checkpoints)(/|$)|\.(pyc|swp|tmp|bak)$|~$", f):
            errors.append(f"Unexpected work file {f}")
        if Path(f).suffix.lower() not in {".md", ".tex", ".cff", ".py", ".csv", ".bib", ".txt"}:
            continue
        raw = Path(f).read_bytes()
        if re.search(r"[\u0400-\u04ff]", raw.decode("utf-8", errors="ignore")):
            errors.append(f"Check Cyrillic text in {f}")
        if f.lower().endswith(".md"):
            anchors[f], hrefs = parse(raw.decode("utf-8"), parser)
            links.update((f, h) for h in hrefs if h and (f, h) not in SNAPSHOT_LINKS)
    for f, h in sorted(links):
        dest = target(f, h, files)
        if dest is None:
            continue
        path, fragment = dest
        if path not in files and path not in folders:
            errors.append(f"{f} links to missing {h}")
        elif fragment and path in anchors and fragment not in anchors[path]:
            errors.append(f"{f} links to absent heading {h}")
    if errors:
        raise SystemExit("\n".join(errors))
    print(f"Checked {len(files)} tracked paths and local links in {len(anchors)} Markdown documents.")


if __name__ == "__main__":
    main()
