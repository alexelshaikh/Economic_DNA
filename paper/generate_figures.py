"""Export the current manuscript panels from the saved author notebook."""
import argparse
import os
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
os.environ.setdefault("MPLBACKEND", "Agg")

from paper.scripts.paper_results_export import export_results_figures


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=ROOT / "paper/figures/generated")
    args = parser.parse_args()
    frame = export_results_figures(output_dir=args.output_dir,
                                  notebook_path=ROOT / "Figures_Paper_2026.ipynb")
    frame.to_csv(args.output_dir / "exports.csv", index=False)


if __name__ == "__main__":
    main()
