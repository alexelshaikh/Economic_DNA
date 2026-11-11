"""Compare regenerated panels with private LaTeX assets and PDF drawing streams.

Requires the optional requirements-validation.txt. Never writes private inputs.
Raster equality is stricter than scientific equivalence; differences need review.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pymupdf

ROOT = Path(__file__).resolve().parents[1]
PANELS = {
    "F1": (1, 4), "F2a": (2, 5), "F2b": (2, 5), "F2c": (2, 5),
    "F3a": (3, 6), "F3b": (3, 6), "F3c": (3, 6),
    "M1": (4, 8), "S2": (4, 8), "S4": (5, 9),
    "S4c": (6, 10), "S4d": (6, 10), "S10": (6, 10), "S11": (6, 10),
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manuscript", type=Path, default=ROOT / ".agent-input/current_manuscript.pdf")
    parser.add_argument("--assets", type=Path, default=ROOT / ".agent-input/ACM_TOS__An_Economic_Analysis_of_DNA_based_Data_Storage_Systems/figures")
    parser.add_argument("--generated", type=Path, default=ROOT / "paper/figures/generated")
    parser.add_argument("--report", type=Path, default=ROOT / ".tmp/figure-comparison.json")
    args = parser.parse_args()
    rows = []
    with pymupdf.open(args.manuscript) as manuscript:
        for stem, (figure, _) in PANELS.items():
            with pymupdf.open(args.assets / f"{stem}.pdf") as reference, pymupdf.open(args.generated / f"{stem}.pdf") as generated:
                # Pagination changes when the manuscript is revised. Locate each
                # embedded drawing rather than assuming the supplied PDF's pages.
                drawing = reference[0].read_contents().strip()
                pages = [page.number + 1 for page in manuscript
                         if drawing in [manuscript.xref_stream(xref).strip()
                                        for xref, _, parent, _ in page.get_xobjects() if parent == 0]]
                a, b = reference[0].get_pixmap(dpi=100), generated[0].get_pixmap(dpi=100)
                same_shape = (a.width, a.height) == (b.width, b.height)
                row = {"figure": figure, "panel": stem, "pdf_pages": pages,
                       "asset_drawing_embedded_in_pdf": bool(pages),
                       "reference_points": list(reference[0].rect), "generated_points": list(generated[0].rect),
                       "raster_equal_100dpi": same_shape and a.samples == b.samples}
                if same_shape:
                    row["mean_absolute_rgb_difference"] = float(np.abs(
                        np.frombuffer(a.samples, dtype=np.uint8).astype(float) -
                        np.frombuffer(b.samples, dtype=np.uint8).astype(float)).mean())
                rows.append(row)
    report = {"manuscript_sha256": hashlib.sha256(args.manuscript.read_bytes()).hexdigest(),
              "method": "PDF drawing-stream membership and RGB rendering at 100 dpi; no rescaling", "panels": rows}
    args.report.parent.mkdir(parents=True, exist_ok=True)
    args.report.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    for row in rows:
        print(row["panel"], "embedded:", row["asset_drawing_embedded_in_pdf"], "raster equal:", row["raster_equal_100dpi"])
    if not all(row["asset_drawing_embedded_in_pdf"] and row["raster_equal_100dpi"] for row in rows):
        raise SystemExit("Figure validation failed; inspect the comparison report")


if __name__ == "__main__":
    main()
