# Reproducing the revised manuscript

The author-authorized scientific correction updates the latest local ACM TOS
manuscript, not the older arXiv preprint. The original 19-page PDF (SHA-256
`5fa960c5c522c4c716235f5d2df81c9d024ad24c18a2214c3660cb5657f09b0b`)
and source are preserved privately in `.agent-input/before-scientific-corrections/`.
The corrected PDF is `.agent-input/current_manuscript.pdf`, mirrored at the root.
The private source is in
`.agent-input/ACM_TOS__An_Economic_Analysis_of_DNA_based_Data_Storage_Systems/`.
The rebuilt PDF hash and panel pages are in `validation/figure-comparison.json`.
Private manuscript files are ignored and are not needed for figure generation.

The four notebooks are saved without cached outputs or execution counts. Their
cell sources, IDs, metadata and structure are preserved. Regenerate results with
the commands below; publication figures are also in the rebuilt private PDF.

## Commands

From the repository root, with Python 3.13:

```bash
python -m pip install -r paper/requirements.txt
python paper/fit_historical_costs.py
python paper/verify_figure2_costs.py
python paper/report_results.py
python paper/generate_figures.py
# Optional destination, relative to the caller's working directory:
python paper/generate_figures.py --output-dir .tmp/review-figures
```

The command locates the saved `Figures_Paper_2026.ipynb` independently of the
working directory, executes its two setup cells and selected figure cells, and
exports PDF/EPS plus `exports.csv`. Defaults retain the authored figure sizes.
The 14 manuscript panels and the retained auxiliary `S10_S11` composite are
exported. EPS cannot represent transparency; PDF is the comparison format.
The original notebook export function delegates to this same implementation and
now defaults to `paper/figures/generated/`, rather than an author's absolute path.
No web server, private manuscript, downloads, browser, or LaTeX is needed.

For CSV tables, scenario metadata, PNG/SVG/PDF, and a combined PDF for all 40
research panels:

```bash
python paper/scripts/validate_paper_notebook.py
```

This independently executes each figure with fresh setup state and writes to
`.tmp/paper_notebook_validation/`. It checks nonempty exports, table registries,
and the original sensitivity notebook's numerical comparisons. Alternatively,
open the author notebook, run both setup cells, then the desired figure cell with
`SAVE = True`; this writes to `figs/paper_2026/`. Set `DNA_PAPER_FIGURE_OUTPUT` to
choose another directory. Metadata records scenarios, versions, source hashes,
and timestamps; timestamp metadata is not byte-reproducible.

The obsolete notebook-construction script was removed because it overwrote
later manual revisions. The saved notebook is the authoritative figure source.

## PDF inventory and generating cells

Caption openings below identify the current PDF's figures. Filenames refer both
to private LaTeX `figures/<name>.pdf` and generated `<name>.pdf`/`.eps`.
All cells are in `../Figures_Paper_2026.ipynb`; their `record()` identifiers are
stable selectors used by `scripts/paper_results_export.py`.

| PDF figure / page | Caption opening or subpanel caption | File → record identifier | Inputs beyond baseline |
|---|---|---|---|
| 1 / 4 | DNA synthesis and sequencing costs per logical MB | F1 → F1_dna_trajectories | 1995–2100; historical observations; corrected fits |
| 2a / 5 | Synthesis versus Amazon upload costs | F2a → F2a_unit_costs | Synthesis 15.56%, 53.55%, 60%, 70%, 80%; years 2026–2100 |
| 2b / 5 | Sequencing versus Amazon retrieval costs | F2b → F2b_unit_costs | Sequencing 53.55%, 60%, 70%, 80% |
| 2c / 5 | Sequencing versus Amazon retrieval plus allocated storage costs | F2c → F2c_unit_costs | Same sequencing rates; annual storage allocated over 1% retrieval; inset is a backward scenario extension |
| 3a / 7 | Total lifecycle cost | F3a → F3a_lifecycle_components | Deployments 2026, 2050, 2100 |
| 3b / 7 | Writing plus running and maintenance costs | F3b → F3b_lifecycle_components | Same deployments; component selection only |
| 3c / 7 | Retrieval plus running and maintenance costs | F3c → F3c_lifecycle_components | Same deployments; excludes writing |
| 4a / 9 | Sensitivity of DNA lifecycle cost | M1 → M1_dna_cost_sensitivity | One-at-a-time ±50%; deployments 2026, 2050, 2100 |
| 4b / 9 | Break-even synthesis prices and retrieval frequency | S2 → S2_retrieval_vs_synthesis_threshold | Retrieval sweep; three deployments, all three comparators |
| 5 / 10 | Joint sensitivity of DNA and Amazon lifecycle costs for deployment in 2050 | S4 → S4_joint_decline_sensitivity | Synthesis 0–70%, Amazon 0–20%, fitted sequencing |
| 6a / 11 | Synthesis and Amazon price declines | S4c → S4c_deployment_year_parity | First feasible year 2027, then 2032/2037/2047; synthesis below 100% |
| 6b / 11 | Synthesis and sequencing declines | S4d → S4d_dna_declines_deployment_parity | Amazon 10%; labelled years 2032/2037/2047; 2027 limit unlabelled |
| 6c / 11 | Sequencing improvements at parity | S10 → S10_sequencing_parity_by_synthesis | 2050; synthesis 50/55/60/65%; sequencing 0–80%; Amazon parity 0–30% |
| 6d / 11 | Retention at parity | S11 → S11_retention_parity_by_synthesis | 2050; same synthesis rates; retention 1–10,000 years; replacement writes |

Figure 2's main caption is “DNA and Amazon Deep Archive unit-cost comparisons.”
Figure 3 compares lifecycle costs across the four technologies. Figure 4 is
“DNA cost sensitivity and break-even synthesis prices.” Figure 6 is
“DNA/Amazon lifecycle parity by deployment year” and combines four panels.
The private source's unused `S10_S11.pdf` is not a seventh manuscript figure.

Figure 4 uses deployment year $y_0$ consistently in all six plot titles; the
LaTeX subfigures supply the (a)/(b) labels. Its caption explains truncated
retrieval curves, leaving the legend to identify curves. With free synthesis,
the 2026 feasibility boundaries are 63.6771% annual retrieval against Amazon
and 4.2626% against tape; beyond them sequencing alone exceeds the comparator's
lifecycle cost. Figure 6c's annotation stays inside the axes and points to the
unchanged baseline star. These presentation changes preserve the exact numerical
tables and scenario inputs; see [layout validation](validation/figures4-6-layout.json).

The revised paper reorganises the earlier figures and uses the 2026 calculator
baseline: internal F4–F6 and other sensitivity identifiers do **not** denote the
current PDF's Figures 4–6. Encoding/addressing and historical-refit panels remain
available as auxiliary research, not current manuscript targets. The old
`Figures.ipynb` and `Figures_Supplementary.ipynb` are historical references;
`Figures_Sensitivity_Paper.ipynb` also supplies independent validation checks.

## Model, baseline and data

`economic_dna/` is the shared numerical implementation; `assumptions.yaml` holds
price anchors. The symbolic reference now shares the corrected DNA fits and
cloud tariffs. Its legacy tape and horizon conventions remain explicit in
comparison tests; it is not the current manuscript's default scenario.

- Archive: 1 TB, 1,000 objects of 1,000 decimal MB; annual retrieval 1% (10 GB).
- Start: 2026; retention: exactly 100 charged years, 2026–2125 inclusive.
- No discounting, inflation or PPP adjustment. DNA density: two bits/base.
- DNA anchors: 15,627.745107759172 USD/MB synthesis and
  0.00010568051340555252 USD/MB sequencing, in 2026.
- Continuous coefficients 0.16907831183634944 and 0.766731963346881 become annual declines via
  `100 * (1 - exp(-coefficient))`, approximately 15.56% and 53.55%.
- Amazon/Azure annual decline: 10%; tape media/hardware/energy: 20%/10%/15%.
- DNA/tape durability: 1,000/30 years. Rewrite at elapsed multiples of durability
  strictly inside the retention horizon. Read and maintenance costs sum over all
  charged years. Baseline DNA maintenance and tape retrieval costs are zero.
- Cloud capacity prices convert provider GiB to decimal MB with `1e6 / 2**30`.
  All exact tariffs and source URLs are in `assumptions.yaml`.

The inputs are `data/Synthesis_Cost_Observations.csv` (12 accepted observations,
1995–2017) and `data/Sequencing_Cost_Data_Table_May2022.csv` (78 NHGRI observations,
2001–2022). The invalid 2023 synthesis point is excluded. Both are loaded by
`economic_dna/historical.py`. [Data provenance](../data/README.md) records source
URLs, checksums, units, verification and unresolved per-point synthesis attribution.

`fitting.py` performs unweighted nonlinear least squares in USD/base for synthesis
and unweighted natural-log OLS in USD/million bases for sequencing. Conversion
factors to logical MB are 4,000,000 and 4. Dates use calendar year plus
`(dayofyear-1)/365.25`. The fitted parameters are stored in `assumptions.yaml`, so
the website does not need SciPy. `fit_historical_costs.py` recalculates and checks
them; `--write` deliberately updates them and `validation/historical-fits.json`.
`report_results.py` writes lifecycle totals, thresholds, before/after results and
`validation/manuscript-values.tex` for the private LaTeX manuscript.

`python paper/investigate_sequencing_fit.py` reproduces date/method/window checks.
Optional `--official-xls <file.xls>` verifies all CSV columns against a local
NHGRI spreadsheet. See [scientific corrections](../docs/scientific-corrections.md)
for interpretation. Cloud/tape reference tariffs were not refreshed to new market
prices. Selected manuscript figures are deterministic; the website uncertainty
calculation retains its existing default seed of zero.

## Validation and manuscript discrepancies

```bash
python -m pip install -r paper/requirements-validation.txt
python paper/compare_figures.py --manuscript .agent-input/review/corrected_manuscript.pdf
python -m unittest tests.test_manuscript_results tests.test_simulation tests.test_reference_model -v
```

Comparison requires the private files and writes `.tmp/figure-comparison.json`.
All 14 corrected panels are checked for drawing-stream membership in the rebuilt
manuscript and equal RGB rendering against its assets at 100 dpi. The script
locates pages dynamically and fails on a mismatch. This is not a claim of matching
the superseded PDF. PDF/EPS bytes may differ through timestamps.

Corrected baseline totals round to $15.6 billion DNA, $111 Amazon, $225 Azure and
$8.41 tape; 2050 synthesis-decline parity is 58.82%. Tests independently verify
the OLS solution, synthesis optimum, input integrity, annual reductions, lifecycle
formulas, thresholds, sensitivity, whole-year retention and edge cases.

For the private LaTeX build, copy generated PDFs to the project's `figures/` and
`validation/manuscript-values.tex` to `corrected-values.tex`. From that directory:

```bash
pdflatex -interaction=nonstopmode -halt-on-error acmmanuscript.tex
bibtex acmmanuscript
pdflatex -interaction=nonstopmode -halt-on-error acmmanuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error acmmanuscript.tex
```

These commands were used locally with MiKTeX. `latexmk -pdf` is an alternative
where Perl is installed. Bibliography metadata warnings and provenance gaps are
recorded in the correction report. Source and PDF remain private and ignored.
The latest PDF is 21 pages after the Figure 2 clarification; Figures 1–6 are at
the pages listed above. [Figure 2's audit](../docs/figure2-review.md) explains its
restored arrows/insets and the distinction between retrieval-only and allocated
storage costs. The review copy is `.agent-input/review/corrected_manuscript.pdf`.

The 2026 cloud anchors, GiB conversion, request-count explanation and write-total
notation have been corrected. The old audit's claim of a 1,074-fold maintenance
error was wrong: the original PDF did contain `/1024`. The unit-only discrepancy
was +4.8576%, before the separate anchor-year effect. Publication status remains
“being prepared for submission.”
