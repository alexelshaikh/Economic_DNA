# Historical inputs and provenance

`Sequencing_Cost_Data_Table_May2022.csv` contains all 78 observations from
2001-09-30 through 2022-05-31, with the original Date, Cost per Mb and Cost per
Genome columns. The regression uses **Cost per Mb**, in nominal USD per million
sequenced bases; it does not use Cost per Genome. No rows are removed, interpolated,
averaged by year or inflation-adjusted. Numeric dates are calendar year plus
`(dayofyear - 1) / 365.25`.

On 2026-11-11, all three columns were checked against the [official NHGRI XLS](https://www.genome.gov/sites/default/files/media/files/2023-05/Sequencing_Cost_Data_Table_May2022.xls)
and matched. The same observation values exist in the repository's initial commit
`8749182`; CSV formatting differs. The original repository download date is unknown.

| File | SHA-256 |
|---|---|
| Repository CSV | `69a998b33ca098fd5309f138e58aada4a00edf5759bdb1b641a9a072458fa73a` |
| Official XLS downloaded for verification | `b65205dd4df72f9032b1ca3cd94cc329d8d1f5ee5eb9994a2a51d4e9aa6a5fbd` |

NHGRI describes these as production sequencing costs, including specified labor,
equipment and production-related costs, rather than complete DNA-storage retrieval
prices. It identifies the 2008 transition from Sanger to next-generation sequencing.
See the [NHGRI dataset documentation](https://www.genome.gov/about-genomics/fact-sheets/DNA-Sequencing-Costs-Data).
The XLS is an optional verification download; figure generation runs offline.

`Synthesis_Cost_Observations.csv` contains the 12 accepted observations used for
the original-scale nonlinear fit. Values were preserved from the author's notebook:

| Year | Nominal USD/base |
|---|---|
| 1995 | 0.75 |
| 2000 | 0.30 |
| 2003 | 0.15 |
| 2006 | 0.10 |
| 2009 | 0.08 |
| 2010 | 0.07 |
| 2011 | 0.07 |
| 2012 | 0.06 |
| 2013 | 0.06 |
| 2014 | 0.06 |
| 2016 | 0.05 |
| 2017 | 0.05 |

**Exclusion:** the former thirteenth observation (2023, USD 0.09/base) was declared
incorrect by the author on 2026-11-11. It is absent from the authoritative CSV and
all fitting inputs. This paragraph records the exclusion, not an additional datum.
The old rounded economic-model coefficients closely match fitting the former
13-point series; the corrected model is fitted to the 12 accepted observations.

Per-observation external sources, product specifications, quantity scales, and
whether values were transcribed or digitized are not recoverable from the local
material. The manuscript cites Carlson, Carr/Church and Kosuri/Church, but those
citations do not establish the provenance of every number in this table. Resolve
that attribution before submission or explicitly retain this limitation; do not
invent source dates or claim that these are independently verified vendor quotes.

Fit derivations and historical-method comparisons are in
[the correction report](../docs/scientific-corrections.md). Reproduce with
`python paper/fit_historical_costs.py`; use `--write` only to deliberately update
`assumptions.yaml` and the diagnostic record after reviewing changed input data.
