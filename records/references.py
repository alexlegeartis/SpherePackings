"""Cite the same arXiv revisions in the timelines, comparisons and figures."""

import re


# Revisions corresponding to the dated sources in the archive. Keep the
# original bibliographic URLs in the machine-readable history.
REVISIONS = {
    "math/0110009": "v3", "math/0403263": "v1", "1008.2862": "v1",
    "1206.2608": "v1", "1603.04246": "v1", "1603.06518": "v1",
    "2206.15373": "v1", "2505.02394": "v1", "2508.20719": "v1",
    "2512.04829": "v2", "2610.35830": "v1",
}


def reference(label, link):
    link = link.replace("https://www.arxiv.org/", "https://arxiv.org/")
    if link.startswith("https://arxiv.org/"):
        base, sep, fragment = link.partition("#")
        paper = base.split("/", 4)[-1]
        base += REVISIONS.get(paper, "")
        version = re.search(r"v\d+$", base)
        if not version:
            raise ValueError(f"Pin the cited revision of {link}")
        link = base + sep + fragment
        if label.startswith("Gabriele Nebe, "):
            label = label.replace("Nebe,", f"Nebe {version[0]},")
        elif label.endswith(" (general)"):
            label = label.removesuffix(" (general)") + f" (general, arXiv {version[0]})"
        elif not label.endswith(" " + version[0]):
            label += " " + version[0]
    return label, link


def source_link(label, link):
    label, link = reference(label, link)
    return f"[{label}]({link})"
