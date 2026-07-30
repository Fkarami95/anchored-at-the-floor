# Anchored at the Floor — v12 replication pipeline

Two files, same content:

- `anchored_at_the_floor_v12_full_pipeline.ipynb` — 45 cells, *Run All*.
- `anchored_v12.py` — the identical pipeline in `# %%` cell format, for `python anchored_v12.py`
  or CI. The notebook is generated from it, so they cannot drift apart.

Both were executed end-to-end in synthetic mode before delivery (all smoke assertions pass;
57 tables and 28 figure files written).

## Running

```bash
python anchored_v12.py                              # full universe (default) — downloads from TLC
ANCHORED_RUN_MODE=sample    python anchored_v12.py  # 5% deterministic hash sample, fast rehearsal
ANCHORED_RUN_MODE=synthetic python anchored_v12.py  # no-network self-test on fabricated data
ANCHORED_SAMPLE_FRAC=0.20   python anchored_v12.py  # any sampling fraction
TLC_CACHE=/mnt/big/tlc      python anchored_v12.py  # relocate the raw download directory
```

Full universe: ~25–40 GB free disk, 1–3 h download, 20–40 min compute after caching.
Cleaned caches are keyed by `RUN_MODE`, `SAMPLE_FRAC` and `SHARED_DEF`, so switching any of those
builds a separate cache instead of silently reusing the wrong one.

## Outputs (`outputs_v12/`)

| file | contents |
|---|---|
| `tables/tab1…tab10*.csv/.tex` | every numbered table in the paper, LaTeX included |
| `figures/fig1…fig8*.png/.pdf` | figure files **named to the paper's figure numbers** (`fig1_` = paper Fig. 1); `figA–figE` are the supporting figures the draft does not number |
| `tables/tab_paper_crosscheck.csv` | **read this first** — every headline number vs. the number printed in draft v12, with tolerances and an OK / CHECK / n/a status |
| `results.json` | machine-readable mirror of every number the paper quotes |
| `manifest.json`, `environment.json` | run provenance, timings, package versions |

## Bugs fixed relative to `anchored_at_the_floor_v11_full_universe.ipynb`

1. **Duplicate §8b cell.** Cells 20 and 36 were both the headline block. Cell 20 carried the
   *unguarded* log-form, which is the degenerate regressor the paper's §5 explicitly warns about
   ("coefficients in the hundreds"). Only the guarded version survives, and it now prints
   `sd[Δlog floor]` so the non-identification is visible rather than asserted.
2. **RD-in-time window.** §12a used `RULE_MONTHS` rather than `RULE_MONTHS_AVAIL`, so the daily
   panel could reference a month that was never downloaded. Now uses the probed list.
3. **Availability probe** covered only the 2026 post span; 2024 and the rule window could crash on
   an unpublished file. All spans are probed.
4. **Figure 4 marker colours** — `mfc=[...][0]` applied one platform's colour to every marker.
5. **CGM two-way covariance** could return `NaN` silently when non-PSD. `fit_cov` now checks the
   diagonal, falls back to the widest one-way clustered variance, and every fallback is printed in
   the final summary.
6. `conley_se` was defined and never called; the paper never uses spatial HAC. Removed.
7. `plt.show()` blocked in script mode. Matplotlib now switches to Agg outside a kernel.
8. Offline failure produced "event 2024 has no data on one side"; it now distinguishes
   *TLC has not published it* from *this machine cannot reach the CDN* and says which.

## Objects the paper needs that v11 did not produce

- Table 5 with the two-way SE column and per-regression trip coverage, as the draft prints them.
- Table 2 in the draft's layout (trips m / miles / min / fare / pay / tips / cushion mean + median).
- The abstract's "post-event pay medians pinned at the formula" as an explicit diagnostic table
  (`tab10b_pinning_diagnostic`), not just implied by the bunching table.
- `tab_paper_crosscheck.csv` and `results.json`.

## Analytical additions

The draft's central claim in §6 is *dose-proportional absorption above the floor*, but v11 measured
it with a single hard split at a $0.50 cushion. Three specifications turn the reading into a
measurement (all in §8b of the new file):

1. **Threshold sensitivity** across $0.25 / $0.50 / $0.75 / $1.00 — the slack–bound gap should not
   depend on where the line is drawn.
2. **Continuous interaction**: `Δpay = α + ρ·dose + γ·(dose × cushion_pre) + δ·cushion_pre`.
   γ < 0 *is* the paper's sentence, estimated without discretising.
3. **Δcushion on the dose**, with the dollar decomposition separating the dose-proportional
   clawback from the uniform level shift the intercept absorbs — this is what makes Lyft's large
   *uniform* 2026 cushion cut and Uber's *dose-scaled* one distinguishable rather than a footnote.
   Plus a binscatter of ρ̂ by pre-event cushion octile (`figC`).

Also added: `MIN_CELL_N` halve/double sensitivity, raw-vs-controlled fare coefficients side by
side, VIF alongside the condition number in the per-attribute failure table, RD refusal to report a
one-sided "discontinuity", and pre-period RMSPE for the synthetic control.

## Performance

The full-universe run is download-bound, so month *k+1* is now fetched on a background thread while
month *k* is cleaned (`PREFETCH_WORKERS`). With `DELETE_RAW_AFTER_CLEAN` that still caps raw files
on disk at two. Downloads are atomic, retried with backoff, and verified against `Content-Length`.

## One thing to decide before the next draft

`SHARED_DEF` is now an explicit switch. The paper says "non-shared", and the code implements that as
`shared_match_flag = 'Y'` — a trip requested as shared but never matched stays in the analysis
sample. That is defensible (TLC's shared floor formula keys off the match), but it is a choice the
draft does not state. Setting `SHARED_DEF="request_or_match"` rebuilds the cache under the other
convention; worth reporting as a one-line robustness note either way.
