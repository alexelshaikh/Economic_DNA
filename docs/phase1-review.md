# Phase 1 review — 2026-11-11

Historical structural-cleanup record. The later author-authorized scientific
corrections supersede its fit values and manuscript-discrepancy status; see
[scientific-corrections.md](scientific-corrections.md). The original manuscript
is retained in a private backup for before/after comparison.


## Scope and source of truth

Only Phase 1 was implemented. No performance/cache settings, scientific formulas,
price assumptions, sampling resolutions, tab strategy or server calculations were
changed. No commit, branch switch, merge, remote operation, push, history rewrite,
or production deployment was performed.

Starting branch: `website`, `d74d5a3`; local/remote-tracking `master`: `4097e36`.
`master` is an ancestor of `website`; the current tree already contains its
functionality. Only the supplied manuscript inputs were initially untracked.
No tracked user edits were overwritten. Git needed a per-command safe.directory
exception because the sandbox user differs from the repository owner; global Git
configuration was not changed.

The supplied 19-page manuscript was read, including Methods, Results, captions
and figure artwork. The [paper guide](../paper/README.md) records the PDF hash and
six-figure/14-panel inventory. The arXiv page was consulted only for citation
metadata, never as the target for revised figure reproduction.

## Migration and deletion inventory

| Original location | New location / disposition | Reason |
|---|---|---|
| `streamlit_app.py` implementation | `website/app.py`; small root compatibility launcher retained | Separate app from research; preserve native command |
| `economic_dna/ui.css`, `form_controls.js` | `website/assets/` | Website-only assets; byte content preserved |
| `Dockerfile`, `compose.yaml` | `website/` | Website deployment; corrected build context/COPY paths |
| `Caddyfile` | `website/deployment/Caddyfile.docker` | Identify container upstream separately from native upstream |
| `.env.example` | `website/.env.example` | Compose-specific settings |
| `.streamlit/config.toml` | Retained; identical `website/config.toml` deployment template added | Streamlit requires working-directory config; tested for drift |
| `scripts/browser_check.py`, `browser_navigation_check.py`, `visual_check.py` | `website/scripts/` | Website validation |
| `scripts/build_paper_notebook.py`, `validate_paper_notebook.py` | `paper/scripts/` | Research authoring/validation; root discovery updated |
| All 12 `scripts/paper_*.py` files | `paper/scripts/` | Figure construction/export support retained |
| Notebook's duplicated export implementation | Wrapper calling `paper/scripts/paper_results_export.py` | One exporter; removes machine-specific destination and obsolete saved error output in that cell |
| `preamble.py` imports `tkinter.getint`, `jupyter_server.ensure_async`, repeated inset import | Removed | Unused; avoid GUI/Jupyter-server requirement for offline figures |
| Root requirements files | Compatibility includes for separate paper and website sets | Scientific installs no longer pull Streamlit/Plotly/Kaleido |
| `jupyter-server` direct requirement | Removed | No remaining use; notebook kernel tools retained |
| `kaleido` research/runtime requirement | Development requirements only | Existing image-export tests use it; website downloads use browser exports |
| Original root README | Replaced by concise overview and component guides | Remove duplicated instructions and obsolete publication/figure claims |
| Private input files | Untouched; all supplied locations ignored | Prevent private manuscript publication or Docker build-context inclusion |

Preserved: every source dataset, all four notebooks, symbolic models, barcoding
PDFs, all auxiliary figure support modules and historical price review. The
notebook builder is retained but is not the reproduction entrypoint; it can
replace manual edits and should only be run deliberately by an author.
The active `.venv`, ignored local screenshots/research caches, and IDE settings
were not deleted: they are local tooling or potentially useful prior evidence,
not public cleanup targets. No scientific source/data was classified obsolete
without evidence. The large generated audit outputs remain ignored.

New files include the reproduction/comparison CLIs, optional PDF-reader
requirements, four focused manuscript/configuration tests, sample native service
and proxy configs, component READMEs and a non-private comparison report.

## Validation evidence

Local interpreter: Python 3.13.2; existing numerical package pins retained.

| Command/check | Actual outcome |
|---|---|
| `python -m unittest discover -v` | **172 tests passed**, 295.201 s; includes Streamlit AppTest, reference-model comparisons, paper exports and Plotly image exports |
| `python paper/generate_figures.py` | 15 PDF/EPS pairs (14 manuscript panels plus auxiliary composite), exports manifest |
| `python paper/compare_figures.py` | All 14 assets' drawing streams embedded on expected PDF pages; all 14 regenerated RGB renders identical at 100 dpi |
| `python paper/scripts/validate_paper_notebook.py` | **40/40 independent renders**, per-figure PDF/SVG/PNG/CSV/JSON, combined PDF and numerical checks passed |
| Native `python -m streamlit run website/app.py --server.address=127.0.0.1 --server.port=8517` | Started; `/_stcore/health` returned HTTP 200 and `ok` |
| `python website/scripts/browser_navigation_check.py --url http://127.0.0.1:8517 --channel msedge --output .tmp/phase1-navigation` | Passed: overlapping-session isolation, desktop/mobile, light/dark, retained charts, zero-request navigation and signed range controls |
| `python website/scripts/browser_check.py --url http://127.0.0.1:8517 --channel msedge --output .tmp/phase1-browser` | Passed: controls, calculation, presets, themes, charts/downloads and desktop/mobile layouts |
| `docker compose -f website/compose.yaml config --quiet` and production profile | Both passed; Docker emitted local config-access warnings |
| Docker build/run | Not tested: installed client cannot connect to a running daemon |
| Ubuntu, systemd, Caddy, public DNS/TLS | Documented samples only; not executed on this Windows host or the live VPS |
| `git diff --check` | Passed |
| Documentation links / private input ignores | Local links resolve; all supplied reference locations and generated outputs are ignored |
| `python -m pip check` | Two pre-existing IDE stub issues: pandas-stubs lacks types-pytz; scipy-stubs lacks optype. Neither stub is a project dependency; environment was not silently repaired |

The initial sandbox full-suite baseline did not complete (two support-module
imports became stale during relocation; the later browser image-export stage stalled).
It is not claimed as a passing baseline. The completed post-change suite was run
with browser subprocess access. Figure preservation is supported independently:
all 42 setup/figure cells are text-identical to the starting commit; shared model,
assumptions, and symbolic reference files are unchanged; the app AST differs only
in import bootstrap and asset paths. Every cache decorator is unchanged. UI asset
contents are unchanged. The root compatibility launcher is exercised by AppTest.

The broad browser suite initially contained stale 2025 prices, start year and
three-crossover expectations. These assertions now reflect the unchanged 2026
model: Amazon/Azure crossings at 2331/2320 and no tape crossing through 2350.
One theme-transition assertion also needed to await completion of the rerender.
After those test-only fixes the complete suite passed, including 320-pixel
mobile layouts. No application logic was changed to make these tests pass.

The [comparison report](../paper/validation/figure-comparison.json)
contains only hashes, geometry and comparison results, not manuscript content.
Local detailed logs/screenshots are in `.tmp/phase1-*`; generated publication
panels are in `paper/figures/generated/`. PDF comparison concerns the figure
artwork; it is not a full typeset-manuscript rebuild or a claim of identical PDF
file bytes across platforms.

The source scan found no PEM private-key, AWS access-key-ID or GitHub-token
patterns in candidate text/source files. Raw notebook PNG base64 produced false
positives; checking notebook source separately resolved those. This was a limited
working-tree hygiene check, not a complete secret-history audit. Docker's context
uses an allowlist excluding manuscripts, environments and secrets.

F1's fit metrics also agree with the PDF's rounded caption: synthesis R²
0.9848867172, RMSE 94,907.93708 USD/logical MB (12 observations); sequencing R²
0.8900224817, RMSE 1,242.476941 USD/logical MB (78 observations).

## Decisions and discrepancies

1. **Manuscript correction (now implemented):** Methods retained 2025 cloud
   anchors and `/1024` MB conversions, while the implementation used 2026 and
   `1e6 / 2**30`. Correction to the initial audit: maintenance did contain
   `/1024`; the earlier claim of 1,074-fold inflation was wrong. The unit-only
   discrepancy was +4.8576%; the 2025 anchor adds a factor of 0.9, giving a
   combined volume-price factor of 0.9437184 in 2026. The current manuscript
   equations have been corrected with explicit author authorization.
2. **Editorial corrections:** prose after Equation 2 labels the write total as
   the running total. The ACM template prints submission/publication language;
   actual submission is unconfirmed, so repository status remains preparation.
3. **Data provenance:** synthesis observations lack per-point primary-source
   attribution; NHGRI's original download date was not recorded. Existing values
   and source references were retained without invented metadata.
4. **Deployment verification:** test on an Ubuntu staging host before rollout;
   Docker daemon/build, systemd, Caddy and HTTPS remain unverified here.
5. **License:** existing MIT license preserved. No new licensing decision was
   imposed on code, third-party data or the private manuscript.
6. **Local tooling:** optional IDE stub dependency repair is separate from the
   declared project environment. Active local environments/caches were retained.

## Phase 2 backlog — not implemented

1. Measure cold start, first calculation, parameter changes, uncertainty and
   several concurrent sessions on the target 1-vCPU/1-GB class of machine.
2. Measure cache object sizes and reuse. Existing result caches already have
   eight-entry/600-second bounds; several analysis caches allow 32 entries.
   Choose any new TTL/limits from measurements, including recomputation cost.
3. Profile the existing eager tab calculations and chart construction. Evaluate
   lazy work or fewer copies only if measured gains justify UI/CPU tradeoffs.
4. Check native/Docker numerical-library thread behavior; preserve precision,
   seeds and discretization. Run numerical, figure and browser regressions.
5. Record RAM/latency methodology and results. Do not infer concurrency capacity
   from this Windows run, and do not claim a measured Docker overhead.

## Safe future Git preparation

The working tree remains on `website`, ready for review; relocated paths appear
as deletions/untracked additions until staged. Git can detect the renames after
staging. No remote state was refreshed or changed. Ordinary history-preserving
consolidation is recommended. Commands below are for the owner **after review**,
not actions performed by this task. Use a terminal under the repository owner.

First create a history backup, and separately back up any wanted untracked or
ignored local work (a Git bundle does not include it):

```bash
git bundle create ../Economic_DNA-before-phase1.bundle --all
git status --short
git diff --check
git check-ignore .agent-input/current_manuscript.pdf current_manuscript.pdf
# Review all intended additions/deletions; ignored reference inputs stay private.
git add -A
git diff --cached --stat
git diff --cached --name-only
# Inspect for private inputs and secrets before this local commit.
git commit -m "Organize research reproduction and website deployment"
git switch master
git merge --ff-only website
git bundle create ../Economic_DNA-reviewed.bundle --all
```

If master moved or the fast-forward fails, inspect divergence rather than forcing
it. After a separate decision to publish, an ordinary `git push origin master`
keeps the repository URL and preserves history. Keep the website branch until the
consolidated master has been reviewed and deployment verified; no remote branch
removal is needed for this workflow. The subsequent final cleanup has already
staged removal of six `.idea` files from the index; their local files are preserved.

A fresh initial commit is optional and riskier: old commit links, open work and
collaborator clones retain a different history. If still wanted, build it in a
**separate local clone of the reviewed master**, retaining both bundles:

```bash
git clone --no-hardlinks --branch master <LOCAL_REPOSITORY_PATH> ../Economic_DNA-publication
cd ../Economic_DNA-publication
git checkout --orphan publication-root
git add -A
git commit -m "Research code and interactive DNA economics explorer"
git branch -M master
git remote set-url origin https://github.com/alexelshaikh/Economic_DNA.git
```

This prepares orphan history only in the separate clone. Inspect `git log` and
`git ls-tree -r --name-only HEAD`. Publishing it would require a separately
approved history replacement; record the current remote master SHA first, then
use an explicit lease, never an unconditional force:

```bash
# ONLY after separate approval and verifying the expected remote SHA:
git push --force-with-lease=refs/heads/master:<EXPECTED_REMOTE_MASTER_SHA> origin master:master
```

Do not delete/recreate the GitHub repository. Keep its URL unchanged. None of
these Git commands deploy the app or authorize deletion of remote branches.
