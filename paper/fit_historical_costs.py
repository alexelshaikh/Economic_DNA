"""Recalculate historical fits; --write updates model parameters and diagnostics."""
from pathlib import Path
import argparse
import hashlib
import json
import math
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from economic_dna.assumptions import load_assumptions
from paper.fitting import fit_synthesis, fit_sequencing


def calculate():
    return {
        "synthesis": fit_synthesis(), "sequencing": fit_sequencing(),
        "input_sha256": {name: hashlib.sha256((ROOT / "data" / name).read_bytes()).hexdigest()
                         for name in ("Synthesis_Cost_Observations.csv", "Sequencing_Cost_Data_Table_May2022.csv")},
        "sequencing_date_convention": "calendar year + (day of year - 1) / 365.25",
        "synthesis_exclusion": "2023, USD 0.09/base: author-confirmed invalid observation, excluded on 2026-11-11",
    }


def parameter_updates(results):
    s, q = results["synthesis"], results["sequencing"]
    return {
        "editable_synthesis_usd_per_mb": s["cost_2026_usd_per_logical_mb"],
        "editable_sequencing_usd_per_mb": q["cost_2026_usd_per_logical_mb"],
        "synthesis_baseline_usd_per_base": s["amplitude"],
        "synthesis_historical_decay_coefficient": s["lambda_per_year"],
        "sequencing_baseline_usd_per_mb_coefficient": q["amplitude"],
        "sequencing_historical_decay_coefficient": q["lambda_per_year"],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="update assumptions.yaml and the versioned diagnostic report")
    args = parser.parse_args()
    result = calculate()
    updates = parameter_updates(result)
    if args.write:
        path = ROOT / "assumptions.yaml"
        text = path.read_text(encoding="utf-8")
        for key, value in updates.items():
            text, count = re.subn(rf"(?m)^  {key}: .*$", f"  {key}: {value!r}", text)
            if count != 1:
                raise ValueError(f"Expected exactly one parameter {key}, found {count}")
        path.write_text(text, encoding="utf-8")
        (ROOT / "paper/validation/historical-fits.json").write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
    else:
        dna = load_assumptions()["dna"]
        for key, value in updates.items():
            if not math.isclose(dna[key], value, rel_tol=1e-10, abs_tol=1e-14):
                raise SystemExit(f"Stale model parameter: {key}; inspect the fit, then run with --write")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
