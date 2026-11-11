# An Economic Analysis of DNA-based Data Storage Systems

This repository accompanies **An Economic Analysis of DNA-based Data Storage Systems**
by Alex El-Shaikh, Bernhard Seeger, and Thomas Heinis.

The manuscript is being prepared for submission to ACM Transactions on Storage (TOS).
[Preprint](https://arxiv.org/abs/2608.26342) ·
[Interactive website](https://dna-economics.el-shaikh.com/)

The lifecycle model compares writing, retrieval, maintenance, and media replacement
for DNA, tape, Amazon S3 Glacier Deep Archive, and Azure Blob Archive. Deployment
year, retention, workload, and assumed price declines determine cost and parity.
Future trajectories are scenarios, not forecasts.

## Two components

- **Reproducible research:** [paper/README.md](paper/README.md) maps the revised
  manuscript's six figures to their 14 notebook panels, inputs, and exports.
- **Interactive website:** [website/README.md](website/README.md) covers local use,
  native Ubuntu deployment (preferred for the existing 1-vCPU/1-GB VPS), and Docker.

Both use `economic_dna/` and `assumptions.yaml`. The old symbolic model remains an
independent regression reference. The revised figures supersede the preprint's
figure numbering; the old notebooks are retained for traceability.

## Quick starts

Use Python **3.13** (validated locally with 3.13.2). From the repository root:

```bash
python3.13 -m venv .venv
source .venv/bin/activate
# Windows PowerShell: .venv\Scripts\Activate.ps1
python -m pip install -r paper/requirements.txt
python paper/fit_historical_costs.py
python paper/report_results.py
python paper/generate_figures.py
```

Outputs: `paper/figures/generated/`. Research requirements do not install Streamlit.
For the website, in the same environment or a separate virtual environment:

```bash
python -m pip install -r website/requirements.txt
python -m streamlit run website/app.py
```

The existing `streamlit run streamlit_app.py` command remains supported. Run from
the repository root so Streamlit loads `.streamlit/config.toml`.

## Directory map

```text
paper/                  reproduction CLI, figure comparison, research support scripts
website/                Streamlit app, assets, checks, Docker and native deployment
economic_dna/          shared calculations and chart utilities
assumptions.yaml        dated price anchors and model assumptions
data/                  NHGRI data, 12 synthesis observations and provenance
Figures_Paper_2026.ipynb author-maintained current figure source (stable root path)
Figures*.ipynb          historical and sensitivity notebooks
preamble.py             legacy plotting helpers used by the notebooks
storage_service.py      independent symbolic reference model
models/                 symbolic cost equations
tests/                  formulas, parity, figures, UI, regression tests
docs/                   audit and historical assumption review
```

The notebooks and legacy helpers keep their original paths to preserve the
existing authoring workflow. Generated outputs, local environments, and private
manuscript inputs are ignored. Do not publish `.agent-input/` or the duplicate
manuscript/LaTeX files at the repository root.

## Validation and known discrepancies

```bash
python -m pip install -r requirements-dev.txt
python -m unittest discover -v
python paper/scripts/validate_paper_notebook.py
```

The author-authorized scientific correction replaces the historical DNA fits,
updates the latest private ACM manuscript, and aligns its cloud equations with
the implemented 2026 anchors and decimal units. The invalid 2023 synthesis
observation is excluded. See [the scientific correction report](docs/scientific-corrections.md)
for derivations, before/after results, validation and remaining source-attribution
limitations. [Phase 1 review](docs/phase1-review.md) records the earlier structural
cleanup, deployment verification limits and safe Git preparation.

## Citation and license

```bibtex
@misc{elshaikh2026economic,
  title = {An Economic Analysis of DNA-based Data Storage Systems},
  author = {El-Shaikh, Alex and Seeger, Bernhard and Heinis, Thomas},
  year = {2026},
  eprint = {2608.26342},
  archivePrefix = {arXiv},
  primaryClass = {cs.ET},
  doi = {10.48550/arXiv.2608.26342},
  url = {https://arxiv.org/abs/2608.26342}
}
```

Code is distributed under the existing [MIT License](LICENSE), copyright 2025
Alex El-Shaikh. External source data retain their original provenance; this does
not assert a new license for third-party data or the private manuscript.
