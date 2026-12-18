"""Build the offline app: one self-contained HTML file, web/transmeth.html.

    python web/build.py

The page is assembled from web/src (template, style, core.js, app.js) and the package data in
src/transmeth/data: the TransMeth and PMS models, the pathway members, the probe-promoter map
restricted to the model genes, the gene aliases and the example data. Nothing is copied by hand,
so the page and the Python package use the same fitted models. tests/test_web.py checks that the
committed file is up to date and that core.js gives the same results as the package on CPTAC.

The page has no ComBat (it would need the reference matrices and a second ComBat
implementation); it scores each tumor on its own, which is the package default.
"""
from __future__ import annotations

import base64
import gzip
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "src/transmeth/data"
SRC = ROOT / "web/src"
OUT = ROOT / "web/transmeth.html"


def version() -> str:
    text = (ROOT / "src/transmeth/__init__.py").read_text()
    return re.search(r'__version__ = "([^"]+)"', text).group(1)


def assets() -> dict:
    members = json.loads((DATA / "kegg186_members.json").read_text())
    genes = {g for m in members.values() for g in m}
    probes: dict[str, list[str]] = {}
    with gzip.open(DATA / "probe_gene_map.csv.gz", "rt") as fh:
        header = fh.readline().strip().split(",")
        ip, ig = header.index("probe_id"), header.index("gene_symbol")
        for line in fh:
            f = line.rstrip("\n").split(",")
            if f[ig] in genes:
                probes.setdefault(f[ig], []).append(f[ip])
    probes = {g: sorted(set(p)) for g, p in sorted(probes.items())}
    return {
        "version": version(),
        "transmeth": json.loads((DATA / "transmeth.json").read_text()),
        "pms_ovr": json.loads((DATA / "pms_ovr.json").read_text()),
        "members": members,
        "probes": probes,
        "aliases": json.loads((DATA / "gene_aliases.json").read_text()),
    }


def build() -> str:
    core = (SRC / "core.js").read_text()
    app = (SRC / "app.js").read_text()
    for name, text in (("core.js", core), ("app.js", app)):
        assert "</script" not in text.lower(), f"{name} must not contain a closing script tag"
    example_rna = (DATA / "example_rna.csv").read_text().strip()
    example_pms = base64.b64encode((DATA / "example_pms.csv.gz").read_bytes()).decode()
    example_pms = "\n".join(example_pms[i:i + 120] for i in range(0, len(example_pms), 120))
    parts = {
        "{{CSS}}": (SRC / "style.css").read_text().strip(),
        "{{ASSETS}}": json.dumps(assets(), separators=(",", ":")).replace("</", "<\\/"),
        "{{EXAMPLE_RNA}}": example_rna,
        "{{EXAMPLE_PMS}}": example_pms,
        "{{CORE}}": core.strip(),
        "{{APP}}": app.strip(),
        "{{VERSION}}": version(),
    }
    html = (SRC / "template.html").read_text()
    for key, value in parts.items():
        assert key in html, key
        html = html.replace(key, value)
    return html


if __name__ == "__main__":
    OUT.write_text(build())
    print(f"wrote {OUT.relative_to(ROOT)} ({OUT.stat().st_size / 1e6:.1f} MB)")
    sys.exit(0)
