"""Scan a local HomotopyContinuation paper catalog. Requires Python 3.11+ and PyMuPDF."""
import argparse
import collections
import csv
import json
import re
import sys
import tomllib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import pymupdf

PATTERNS = {
    "decomposition": r"numerical(?:ly)? (?:irreducible )?decompos|irreducible decomposition|\bnid\b",
    "witness": r"witness (?:point|set)|witnessset",
    "positive_dimension": r"positive[- ]dimensional|mixed[- ]dimensional",
    "components": r"irreducible components?",
    "construction": r"regenerati|cascade homotop|[uυ]-generation",
}


def scan(job):
    root, paper = job
    pymupdf.TOOLS.mupdf_display_warnings(False)
    pymupdf.TOOLS.mupdf_display_errors(False)
    with pymupdf.open(root / paper["local_pdf"]) as doc:
        pages = [page.get_text() for page in doc]
    text = " ".join(" ".join(pages).lower().replace("-\n", "").split())
    return [paper["arxiv_id"], len(pages), len(text),
            *(len(re.findall(p, text)) for p in PATTERNS.values())]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("papers", type=Path)
    args = parser.parse_args()
    catalog = json.loads((args.papers / "catalog.json").read_text())
    counts = collections.Counter()
    for filename in ["catalog.toml", "additional.toml"]:
        with Path(__file__).with_name(filename).open("rb") as f:
            counts.update(case["paper"] for case in tomllib.load(f).values())
    output = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    output.writerow(["arxiv_id", "pages", "characters", *PATTERNS, "systems"])
    with ProcessPoolExecutor(max_workers=3) as pool:
        for row in pool.map(scan, [(args.papers, paper) for paper in catalog]):
            output.writerow([*row, counts[row[0]]])
