# Scientific correction record — 2026-11-11

The author authorized corrected historical fits, all dependent calculations and
figures, the latest private ACM TOS manuscript, and shared website defaults.
The older arXiv preprint was not edited. No website performance/cache changes,
commits, pushes, history rewrites or live-server changes were made.

The subsequent [Figure 2 visual and calculation review](figure2-review.md) retains
these numerical results, restores readable crossing annotations, and adds scope
clarifications. Its latest private manuscript is 21 pages; build/test records
below describe the preceding scientific-correction and output-cleanup stages.

## Why the sequencing coefficients differed

The immediate, verifiable cause is a mismatch between two code paths: the
historical notebook performed log-linear regression, while the economic model
used separately hard-coded constants that were not the output of that regression.
The exact upstream origin of the hard-coded pair cannot be established from the
available history; attributing it definitively to another dataset or fitting
method would be speculation.

Evidence:

1. The initial commit `8749182` already contains the pair 35.036 and 0.4791 in
   `preamble.py` and `storage_service.py`. Its sequencing notebook cell
   `c4e15e5fdad8d31e` instead runs `np.polyfit(x, np.log(y), 1)` on elapsed days.
   The same fitting procedure exists on both original branches.
2. The initial-commit CSV and current CSV contain identical observations; byte
   differences are formatting. All 78 dates and both cost columns match the
   official NHGRI May 2022 XLS downloaded for verification on 2026-11-11.
   No missing values, duplicate observation dates or nonpositive costs occur.
3. Running the original elapsed-day log fit gives 0.7667265268/year after
   multiplying its daily slope magnitude by 365.25. The current fractional-year
   convention gives 0.7667319633/year. The tiny difference is calendar arithmetic,
   not the explanation for 0.4791.
4. Unweighted original-scale nonlinear fitting gives approximately 0.48717/year
   and an amplitude of 45.784 at 2011.5. That is closer to the old coefficient,
   but does not reproduce either old constant. It weights large early dollar
   residuals more strongly than log regression. Similarity alone is not proof
   that this method produced the old pair.
5. Integer-year and month-fraction log fits give approximately 0.76839 and
   0.76629. Fitting the Cost per Genome column gives 0.67096, not 0.4791; that
   column also incorporates coverage conventions inappropriate for per-base costs.
6. A search of all 2,701 contiguous windows containing at least six observations
   finds no match to both rounded old constants. The closest slope is 0.4790118
   for 2009-01-31–2018-08-31, but its amplitude is 0.213797, not 35.036. There is
   no evidence that this subset was used. Undocumented subsets or an external
   dataset cannot be ruled out, but none is supplied or identified in Git.
7. Multiplying costs by a unit conversion or shifting the reference year changes
   the intercept/amplitude, not the decay coefficient. A base-10 regression,
   converted with `ln(10)`, gives the same natural-log coefficient. Treating
   0.4791 as an annual fractional decline would be another quantity and would
   still not explain the recorded log-regression result.

Reproduce these checks:

```bash
python paper/investigate_sequencing_fit.py
# Optional independent dataset verification:
python paper/investigate_sequencing_fit.py --official-xls .tmp/NHGRI_May2022_source.xls
```

The full results are in [sequencing-method-audit.json](../paper/validation/sequencing-method-audit.json).
The CSV is an offline input; the optional XLS path is local and not shipped.
[NHGRI documentation](https://www.genome.gov/about-genomics/fact-sheets/DNA-Sequencing-Costs-Data)
defines Mb as one million bases and describes the 2008 technology transition.

## Exact selected regression conventions

**Sequencing:** all 78 observations, 2001-09-30–2022-05-31, nominal USD per million
sequenced bases. Let `x = calendar_year + (dayofyear-1)/365.25 - 2011.5` and
`z = ln(cost)`. Use unweighted OLS:

```text
b = sum((x - mean(x)) * (z - mean(z))) / sum((x - mean(x))**2)
alpha = mean(z) - b * mean(x)
lambda = -b
cost_per_million_bases(y) = exp(alpha) * exp(-lambda * (y - 2011.5))
```

This gives amplitude 1.7793160835779038 and lambda 0.766731963346881/year.
Centered closed-form OLS agrees with `numpy.linalg.lstsq` and
`scipy.stats.linregress`; tests verify residual orthogonality and invariance to
reference year, cost units and logarithm base. Each observation gets equal weight;
there is no time weighting, annual aggregation or inflation adjustment. No
smearing correction is applied: exponentiation yields a geometric trend, not
an arithmetic conditional-mean estimate under a lognormal error model.

**Synthesis:** unweighted nonlinear least squares on nominal USD/base, using only
the 12 accepted observations in [the CSV](../data/Synthesis_Cost_Observations.csv).
The author-confirmed invalid 2023 observation is absent from every fitting input.
The model `a * exp(-lambda * (year-1995))` is fitted using SciPy `curve_fit`, a
positive parameter domain, analytic Jacobian and tolerances of `1e-13`.
Re-expressing its amplitude at 2000 gives 0.31696444722179834, with lambda
0.16907831183634944/year. An independent one-dimensional minimisation eliminates
the amplitude analytically and confirms the optimum. Earlier default-tolerance
estimates around 0.169078225 differ only in numerical convergence; the tighter
solver settings and pinned SciPy version are documented and tested.

Both fits are implemented in [paper/fitting.py](../paper/fitting.py). Recompute
and verify them with `python paper/fit_historical_costs.py`; the explicit
`--write` option updates [assumptions.yaml](../assumptions.yaml) and
[historical-fits.json](../paper/validation/historical-fits.json).
`economic_dna/scenario.py` derives annual defaults from those coefficients, so the
website and paper use one parameter source without a runtime SciPy dependency.
Historical loaders, legacy symbolic helpers and auxiliary fit panels use the same
accepted inputs and parameters. Old coefficients remain only in explicit audit
and before/after comparisons, not as active model defaults.

Code locations in this corrected working tree:

| Responsibility | File and line |
|---|---|
| Twelve-point synthesis fit and diagnostics | `paper/fitting.py:46` |
| NHGRI log-OLS fit and diagnostics | `paper/fitting.py:68` |
| Accepted synthesis observations loader | `economic_dna/historical.py:20` |
| NHGRI observations loader and units | `economic_dna/historical.py:30` |
| Annual decline conversion shared with the website | `economic_dna/scenario.py:13` |
| DNA anchors and fitted coefficients | `assumptions.yaml:25` |
| Amazon/Azure 2026 anchors and decimal-MB tariffs | `assumptions.yaml:44` |
| Shared Amazon/Azure lifecycle equations | `economic_dna/simulation.py:57`, `:76` |
| Legacy Amazon/Azure helpers, now using shared tariffs | `storage_service.py:135`, `:94` |
| Before/after scenario and threshold calculations | `paper/report_results.py:43`, `:51` |

For `C(y)=A exp(-lambda*(y-y_ref))`, the annual reduction is
`r = 1 - exp(-lambda)`. In particular, **lambda = 0.766732/year corresponds to
53.5471% annual reduction, not 76.6732%**. Synthesis and sequencing multiply their
raw fitted costs by 4,000,000 and 4 respectively to obtain USD per logical MB.

## Before and after

The old column describes the pre-correction economic implementation, already
using corrected 2026 cloud tariffs. It does not apply the erroneous printed
cloud Methods equations. Both columns use a 1-TB archive, 1,000-MB objects,
1% annual retrieval and 100-year retention without discounting.

| Quantity | Before | Corrected |
|---|---:|---:|
| Synthesis amplitude, USD/base at 2000 | 0.3193 | 0.3169644472 |
| Synthesis lambda, per year | 0.1671 | 0.1690783118 |
| Synthesis annual reduction | 15.3885% | 15.5557% |
| Sequencing amplitude, USD/million bases at 2011.5 | 35.036 | 1.7793160836 |
| Sequencing lambda, per year | 0.4791 | 0.7667319633 |
| Sequencing annual reduction | 38.0659% | 53.5471% |
| Synthesis anchor, USD/logical MB in 2026 | 16,573.838544 | 15,627.745108 |
| Sequencing anchor, USD/logical MB in 2026 | 0.134757349 | 0.0001056805134 |
| DNA lifecycle total, deployment 2026 | $16,573,842,083.84 | $15,627,745,109.73 |
| DNA lifecycle total, deployment 2050 | $300,419,772.99 | $270,135,493.80 |
| DNA lifecycle total, deployment 2100 | $70,663.98 | $57,556.29 |
| DNA retrieval total, deployment 2026 | $3,540.1025 | $1.973598 |
| DNA retrieval total, deployment 2050 | $0.0359190 | $2.01168e-8 |
| 2050 synthesis annual reduction for Amazon lifecycle parity | 58.9258% | 58.8181% |
| 2026 Amazon-parity synthesis price at deployment, USD/MB | No nonnegative solution | 0.0001089499094 |
| 2050 Amazon-parity synthesis price at deployment, USD/MB | 0.000008812055 | 0.000008847974 |
| First integer baseline-rate Amazon lifecycle parity year | 2331 | 2321 |
| First integer baseline-rate Azure lifecycle parity year | 2320 | 2310 |

Baseline tape parity does not occur through 2350 in either version. These distant
years are mathematical consequences of indefinite exponential declines, not
commercial adoption forecasts. Amazon/Azure/tape lifecycle totals are unchanged
by the DNA refits; their 2026 values are $110.923507, $225.434075 and $8.412666.
Exact results and scenario inputs are in
[corrected-results.json](../paper/validation/corrected-results.json), regenerated
by `python paper/report_results.py`.

Diagnostics compare curves against the same accepted historical observations:

| Diagnostic | Before | Corrected |
|---|---:|---:|
| Synthesis original-scale R², 12 observations | 0.9848867172 | 0.9849526153 |
| Synthesis RMSE, USD/logical MB | 94,907.93708 | 94,700.79874 |
| Sequencing original-scale R², 78 observations | 0.8900224817 | 0.6399729959 |
| Sequencing RMSE, USD/logical MB | 1,242.476941 | 2,248.039398 |
| Sequencing natural-log-scale R² | 0.2794621500 | 0.8737847842 |
| Sequencing natural-log-scale RMSE | 4.048153630 | 1.694277109 |

The original-scale sequencing diagnostics worsen because the corrected fit
minimises log residuals. This is disclosed in Figure 1 and Methods; it must not
be hidden by quoting only an improved statistic. The log fit matches the stated
method and is independently reproducible, but is not uniquely the best economic
forecast. Restricting observations to 2015 onward gives lambda 0.2177797/year
(19.57% annual reduction), illustrating substantial fitting-window dependence.

## Propagation and scientific interpretation

- All current manuscript panels and 40 research figure cells were regenerated.
  Figure 1's synthesis/sequencing gap changes from about 5/8 orders of magnitude
  in 2026/2050 to about 8/14 orders. Both fitted amplitudes and slopes changed.
- Figure 2a's synthesis trajectory matching sequencing reaches upload-price
  parity around 2066 rather than 2097. Baseline sequencing reaches retrieval-only
  parity around 2032 rather than 2055. With allocated annual storage included,
  sequencing is already cheaper at the 2026 anchor; Figure 2c has no future
  crossing. The subsequent [Figure 2 review](figure2-review.md) restores a clearly
  labelled backward-extension inset; it does not fabricate a future crossing.
- Figure 4 now admits positive synthesis budgets at 1% retrieval for deployment
  in 2026 against all three alternatives. Free-synthesis infeasibility remains
  possible for higher sequencing costs or sufficiently intensive retrieval.
- Figure 6a's first feasible year over its extreme-rate search domain changes
  from 2029 to 2027; later curves are 2032/2037/2047. Under the 60% synthesis
  decline scenario, the 2050 sequencing decline needed for Amazon parity falls
  from 25.711949% to 5.737222%. These are conditional boundaries, not forecasts.
- The main conclusion survives: synthesis dominates the baseline DNA lifecycle
  cost, and substantially faster synthesis improvement is needed for parity.
  Claims that sequencing alone prevents 2026 parity even with free synthesis
  were removed. The Abstract, Results, Methods, Discussion and added Conclusion
  use corrected values. The Introduction's qualitative hypotheses remain valid.

The private LaTeX uses the generated `corrected-values.tex` for fit parameters,
diagnostics and the main parity threshold. A private backup preserves the exact
supplied PDF/source. Both private source locations and PDF mirrors are kept
consistent after final validation. The old arXiv preprint is unchanged.

## Cloud equations and notation

The manuscript now uses `(1-r)^(y-2026)` and
`G = 2^30 / 10^6 = 1073.741824` decimal MB/GiB. Volume tariffs divide by G;
monthly storage tariffs also multiply by 12. Request tariffs remain per request.
The exact parameters are in `assumptions.yaml`; `economic_dna/simulation.py`
uses them, and `storage_service.py` now shares the cloud tariffs/anchors.
Writing charges n requests; annual retrieval charges k requests. Cloud writes
occur only at initial deployment, with provider-managed migration represented
by M=0. The text after the write equation now says `C_write_total`.

Correction to the earlier audit: the supplied PDF **did contain /1024 for
maintenance**. There was no 1,074-fold omission. Relative to correct decimal MB,
division by 1024 alone increases volume charges by 4.8576%. The old 2025 anchor
then multiplies 2026 charges by 0.9, yielding 0.9437184 for volume charges and
0.9 for requests. With the old printed equations, 2026 Amazon/Azure totals would
be $104.678260/$212.743662, versus implemented $110.923507/$225.434075.
This manuscript correction does not itself change current shared cloud results.

## Remaining evidence and submission issues

1. **Synthesis source attribution:** identify a primary source, table/figure/page,
   product/quantity context and transcription method for each accepted observation.
   The 12-point series is reproducible but not independently authenticated.
   Broad Carlson/Carr/Kosuri citations are insufficient point-level attribution.
2. **Historical cloud/media quotations:** retain dated snapshots supporting the
   AWS/Azure tariffs and HPE $104.14 quote if available. They are now described as
   reference inputs adopted at the 2026 anchor, not verified new 2026 quotations.
   The original NHGRI download date remains unknown, but the official XLS match
   and checksums now establish the observations used.
3. **Old sequencing provenance:** its exact upstream derivation remains unknown.
   That does not block reproducing the corrected analysis; it prevents a stronger
   historical explanation than the documented notebook/model mismatch.
4. **Forecast/model limitations:** the 2008 sequencing regime change, later
   slowdown, absence of price floors and unpriced end-to-end retrieval overheads
   prevent treating the extrapolations as validated forecasts. These limitations
   are explicit in the manuscript; the requested corrections do not add a new
   forecasting model or silently change coverage/density assumptions.
5. **Bibliography metadata:** BibTeX reports nine existing warnings for missing
   publisher/address/page fields in `appuswamy2019oligoarchive`, `berman2022xrootd`,
   `cao2024efficient`, `li2023dp` and `li2020can`. Complete these from authoritative
   publication records before submission. No metadata was invented.

## Validation and repository hygiene

The 40-cell independent rendering workflow passed its numerical checks. The
publication exporter produced 15 PDF/EPS files; the 14 manuscript panels matched
their embedded assets at 100 dpi. MiKTeX `pdflatex`, `bibtex`, and two further
`pdflatex` passes produced a 20-page PDF without undefined references or overfull
boxes. Underfull vertical-box spacing warnings remain. `latexmk` could not run
because Perl is absent; the direct compilation sequence succeeded.
The private draft retains the ACM review format with the `nonacm` class option
to suppress the template's premature submission/publication boilerplate. The
repository and manuscript continue to say that submission is being prepared.
The supplementary sensitivity notebook also completed all 12 figure sections
and its numerical checks with the corrected shared baseline.
The IDE notebook runner completed execution but failed when serializing table
outputs. With the author's explicit approval, stale saved outputs and execution
counts were cleared from all four notebooks. Full structural comparisons and
nbformat validation confirm that cell source, cell IDs, metadata, ordering and
notebook structure are unchanged. SHA-256 checks confirm that scientific code,
parameters, datasets and private manuscript files are unchanged by this cleanup.
The final [notebook integrity record](../paper/validation/notebook-cleanup.json)
records all four validations. The two legacy notebooks executed all 15 and 19
code cells in fresh IDE kernels; the sensitivity notebook completed all 12
figures and nine numerical checks. Legacy exports used ignored temporary
directories. The current-paper workflow independently executed all 40 figure
cells and exported the combined PDF. The publication exporter regenerated its
15 figures into `.tmp/final-phase1-publication/`; all 14 manuscript panels again
passed the drawing-stream and 100-dpi raster comparison. The private manuscript
was unchanged, so recompilation was unnecessary for this output-only cleanup.

The native app passed the broad headless Edge check with corrected defaults,
controls, downloads, light/dark themes and mobile layouts. The complete suite
passed **178 tests in 261.142 seconds** after the final notebook cleanup
(`python -m unittest discover -v`; `.tmp/final-phase1-tests.log`). The earlier
focused historical-fit/manuscript checks also passed all 10 tests.
The updated tests retain explicit unreachable-parity cases using high sequencing
costs, while baseline checks now expect positive synthesis budgets.
Candidate-file and 180 reachable historical text/source-blob scans found no
private-key, AWS access-key-ID, GitHub/Slack token or credential-URL patterns.
No private manuscript paths were tracked or found in local history. These are
pattern-based checks, not a guarantee that every possible secret is detectable.
The working-tree secret-pattern and private-path checks were repeated after
clearing notebook outputs, again without findings. Both staged and unstaged
`git diff --check` passed. Existing Windows line-ending warnings are informational.
Docker Compose configuration parsed successfully; runtime/build verification
remains unavailable without a daemon.

The unused `nbclient` requirement and obsolete notebook-construction script were
removed. Unused `tkinter`/`jupyter_server` imports were removed from legacy notebooks.
Six `.idea` files were removed from the Git index while preserving local files;
these are the only deliberately staged deletions. Private manuscript/source
directories and backups remain ignored. No commit, push or history rewrite occurred.
The app's cache decorators, algorithms, rendering strategy and settings are unchanged.

Native Ubuntu/systemd/Caddy and Docker deployment remain as documented in
`website/README.md`; no live deployment was attempted. Docker runtime testing
requires a running daemon. Phase 2 profiling and cache tuning remain deferred.
