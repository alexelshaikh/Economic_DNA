# Figure 2 calculation and presentation review

The author requested restored arrows, calendar-year labels and an inset, with an
independent audit before changing Figure 2c. The arithmetic matches the corrected
shared model. All original 2026–2100 plotted values and endpoint-gap tables were
compared exactly before and after the visual change: none changed. No historical
fit, model parameter, website computation or cache setting was modified.

## The important distinction

Figure 2b compares DNA sequencing with Amazon retrieval-volume and bulk-restore
request charges. Figure 2c additionally allocates **the entire annual archive
storage bill** across that year's retrieved volume. It is an allocated operating
cost per retrieved MB, not a marginal reading-price comparison. Both use decimal
logical MB and the same calendar year, 1-TB archive, 1,000-MB objects, and 1%
annual retrieval: 10,000 MB in ten object requests.

## Independent derivation

`python paper/verify_figure2_costs.py` re-estimates sequencing directly from all
78 raw NHGRI CSV observations with a least-squares design matrix. It independently
reconstructs the adopted cloud tariffs, checks yearly model streams at four
calendar years, and solves crossings both with Brent's method and analytically.
Its machine-readable output is
[figure2-cost-audit.json](../paper/validation/figure2-cost-audit.json).

With `y` a calendar year, sequencing USD per logical MB is

```text
D(y) = 4 × 1.7793160835779038 × exp[-0.766731963346881 × (y − 2011.5)]
     = 0.00010568051340555252 × exp[-0.766731963346881 × (y − 2026)]
```

The factor four converts USD per million sequenced bases to USD per logical MB
at two bits/base. It does not add redundant coverage. The annual reduction is
`1 − exp(−0.766731963346881) = 53.547131%`, not 76.67%.

For Amazon, `G = 2^30 / 10^6 = 1073.741824` decimal MB/GiB:

```text
A_read(y) = [0.0025/G + (0.025/1000)/1000] × 0.9^(y−2026)
          = 0.0000023533064365386965 × 0.9^(y−2026)
A_storage_allocated(y) = [12 × 0.00099/G / 0.01] × 0.9^(y−2026)
                      = 0.0011064112186431885 × 0.9^(y−2026)
A_combined(y) = A_read(y) + A_storage_allocated(y)
```

The request term is USD 0.025 per 1,000 restores, divided by 1,000 MB/object.
No GiB conversion applies to a per-request fee. The annual storage conversion
multiplies the monthly charge by twelve before allocating it over retrieval.
These are the existing reference tariffs anchored in 2026, not newly verified
2026 quotations. [AWS documents binary GB/GiB billing](https://aws.amazon.com/s3/pricing/).

## Numerical comparison

All costs below are nominal USD per decimal logical/retrieved MB.

| Calendar year | DNA sequencing | Amazon retrieval only | Amazon retrieval + allocated storage |
|---|---:|---:|---:|
| 2022.445899 (backward combined-cost crossing) | 1.612375e-3 | 3.422199e-6 | 1.612375e-3 |
| 2026 | 1.056805e-4 | 2.353306e-6 | 1.108765e-3 |
| 2030 | 4.920906e-6 | 1.544004e-6 | 7.274604e-4 |
| 2031.752591 (retrieval-only crossing) | 1.283673e-6 | 1.283673e-6 | 6.048048e-4 |
| 2040 | 2.302345e-9 | 5.383610e-7 | 2.536498e-4 |
| 2050 | 1.077199e-12 | 1.877149e-7 | 8.844220e-5 |

DNA sequencing is **44.91 times more expensive than retrieval alone in 2026**.
It is about **10.49 times cheaper than retrieval plus allocated storage** in the
same year. The latter comparison already favors sequencing at the start of the
main figure. Its mathematical equality at 2022.45 is obtained by extending the
2026-anchored scenarios backward; it is not an observed historical crossover.

The alternative 60%/70%/80% sequencing scenarios cross retrieval alone at
2030.691648/2029.463095/2028.529524. Their backward combined-cost crossings are
2023.101377/2023.860409/2024.437194. Figure labels round to the nearest whole
calendar year. Point positions, crossing calculations and exported numerical
tables retain full precision; equal rounded labels can denote distinct crossings.

## Scope and realism

The code prices DNA reading only through the sequencing-production proxy. It
adds no separate DNA-storage-specific selection, PCR amplification, sample/access
preparation, library preparation, redundant coverage or decoding charges. Do not
infer that every preparatory laboratory expense is absent from the underlying
dataset: [NHGRI includes general production labor, reagents, equipment and initial
processing](https://www.genome.gov/about-genomics/fact-sheets/DNA-Sequencing-Costs-Data).
The baseline also sets DNA maintenance to zero. The cloud model is simplified:
egress, temporary restored-copy storage, additional GET fees and object-metadata
storage overhead are not added. [AWS describes these additional charge categories](https://aws.amazon.com/s3/pricing/).
Neither curve represents a complete end-to-end quotation.

The baseline retrieval-only crossing depends strongly on continuing the full-series
53.55% annual sequencing decline versus Amazon's assumed 10%. Holding the same
2026 anchor fixed but using the 2015-onward fitted decline of 19.57% moves the
crossing to 2059.84. This is an isolated slope check, not a replacement fit. With
no further sequencing decline there is no future retrieval-only crossing.

Even the 2026 DNA anchor is a fitted extrapolation, not an observation. On
2022-05-31 the recorded sequencing cost converts to USD 0.02331665/logical MB,
whereas the full-series fit gives USD 0.00165651/logical MB at that date, about
14 times lower. Consequently, the early allocated-cost advantage and backward
inset are not evidence of measured near-term DNA retrieval competitiveness.
Extremely small 2040/2050 values reflect exponential extrapolation without a floor.
Full lifecycle competitiveness still depends on the very large synthesis bill.

## Visual revision and validation

The original private manuscript's F2c asset was used as the visual reference.
The revised panels retain the full 2026–2100 curves and their original data. They
use wider layouts, external legends, magnified details, arrows and whole-year
labels. Panel c labels its inset as a backward extension and explicitly states
that it has no future crossing. It does not fabricate a future intersection or
reinstate the old sequencing fit. Main-panel endpoint-gap labels remain in (a).

`paper/figure2_plotting.py` handles presentation and root annotations; the three
notebook cells still construct the same scientific cost tables. The independent
audit and tests verify units, raw tariffs, workload normalization and crossing
directions. Current manuscript captions, Results and Discussion explain the two
different retrieval comparisons and the extrapolation limitations.

The private project and review PDF remain under `.agent-input/`, excluded from
Git. A pre-visual-change backup is retained at
`.agent-input/before-figure2-visual-review/`. The older arXiv preprint was not edited.

Verification before the final label-only revision: the complete suite passed **181 tests** using
`python -m unittest discover -v` (`.tmp/figure2-full-tests.log`). All 15 publication
assets regenerated. All 14 manuscript panels passed embedded-drawing and 100-dpi
raster comparisons, including the three revised panels on page 5. The rebuilt
manuscript is now **21 pages**, reflecting the expanded explanation; the final
LaTeX log has no undefined references, overfull boxes or oversized floats.
Underfull spacing warnings remain. The review PDF is
`.agent-input/review/corrected_manuscript.pdf`; its hash and the model/notebook
integrity checks are in
[figure2-visual-review.json](../paper/validation/figure2-visual-review.json).
All four notebooks remain valid and saved without outputs. No Phase 2 work,
commits, pushes, history rewrites or live deployment changes were performed.

After the author's final formatting request, Figure 2 labels round to whole
years while every arrow endpoint and exported intersection retains full precision.
The five focused Figure 2/audit tests passed, including integer x-axis ticks and
exact arrow-coordinate checks for all three panels. The three assets and private
PDF were rebuilt, visually reviewed, and all 14 embedded panels compared again.
No decimal calendar-year labels remain on the Figure 2 page. Pre-2026 crossings
remain explicitly identified as mathematical backward extrapolations.
