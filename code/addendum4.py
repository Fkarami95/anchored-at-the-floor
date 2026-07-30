# %%
# ============================================================================
# ADDENDUM 4 — the calibration test, and separating resolution from selection.
#
# WHAT ADDENDUM 3 SETTLED. lambda went 1.101 -> 1.068 -> 1.017 -> 1.004 -> 1.001 and mean
# within-cell duration drift went 0.136 -> 0.006 minutes. The composition drift is gone. The
# test was valid on its own terms.
#
# WHAT IT DID NOT SETTLE. rho did not converge to anything:
#
#   2024 Uber   1.026  0.981  0.939  0.965  1.048     range 0.109, non-monotone
#   2024 Lyft   0.877  0.819  0.762  0.794  0.915     range 0.153, non-monotone
#   2026 Uber   0.780  0.803  0.770  0.674  0.619     range 0.184, falling
#   2026 Lyft   0.978  1.026  1.027  1.045  1.103     range 0.125, rising
#
# (The "Reading:" heuristic printed by addendum 3 compared only the endpoints and therefore
# called three of these "drift was harmless". That was too crude. Read the whole path.)
#
# THE DIAGNOSTIC NUMBER. In the same table, at the finest grid, BOUND cells give
# rho = 0.890 (Uber) and 0.932 (Lyft). Bound cells are those where pre-event pay already sat
# at the floor. Where pay equals the formula, Delta-pay equals Delta-floor by accounting, so
# rho on bound cells must be 1. It is not a behavioural quantity and no platform decision can
# move it. Measuring 0.890 means roughly -0.11 of the estimate at that grid is coming from
# the design rather than from the platforms.
#
# That reframes everything. Bound cells are not just a subsample: they are an INTERNAL
# CALIBRATION, a placebo whose true value is known a priori. Two consequences:
#
#   1. rho_bound - 1 measures the bias at each grid, directly.
#   2. the slack-bound GAP differences that bias out, which is why the Uber gap is stable
#      (+0.26, +0.41, +0.25, +0.29, +0.30, with t rising 2.6 -> 6.8) while the levels wander.
#      The paper's central statistic is the robust one, and now there is a reason why rather
#      than a hope.
#
# THE OTHER CONFOUND. Trip coverage falls as the grid refines: 34.9 -> 22.3 m (2024 Uber),
# 14.4 -> 7.9 m (2026 Lyft). At the finest grid only 52-64% of trips clear MIN_CELL_N = 500 in
# both windows, and the survivors are the dense cells — common trip lengths on busy borough
# pairs. So "refinement" and "selection toward dense trip types" are moving together and
# addendum 3 cannot tell them apart.
#
# THIS ADDENDUM. (A) calibrate on progressively tighter bound cells, where the answer is known;
# (B) re-run the grid holding trip coverage roughly fixed, so resolution moves and selection
# does not; (C) report the calibrated gap.
# ============================================================================

_ensure_con()

# --- (A) calibration: rho on cells where pay is pinned to the floor ---------
# As the cushion threshold goes to zero the subsample becomes mechanically pinned and rho
# must approach 1. Whatever it approaches instead is the design's bias at that grid.
CAL_THRESH = [0.50, 0.25, 0.10, 0.05, 0.02]
cal_rows = []
for label, mw, nw in [("paper bins", None, None), ("0.5 mi /  2 min", 0.5, 2.0)]:
    for e in EVENTS:
        pre  = cell_pull(win_sql(e, "pre"))  if mw is None else cell_pull_grid(win_sql(e, "pre"),  mw, nw)
        post = cell_pull(win_sql(e, "post")) if mw is None else cell_pull_grid(win_sql(e, "post"), mw, nw)
        cg = build_cells(pre, post, e)
        for plat in PLATFORMS:
            cc = cg[cg.platform == plat]
            for thr in CAL_THRESH:
                sub = cc[cc.cushion_pre.abs() <= thr]
                if len(sub) < 12 or float(sub.dose_total.std()) < 1e-6:
                    cal_rows.append((label, e, plat, thr, len(sub), np.nan, np.nan, np.nan,
                                     np.nan)); continue
                r = fit_cov(sub.d_driver_pay, sub[["dose_total"]], sub.w, cov="HC1")
                b, se = float(r.params["dose_total"]), float(r.bse["dose_total"])
                cal_rows.append((label, e, plat, thr, len(sub),
                                 round(float(sub.w.sum()) / 1e6, 2), round(b, 3), round(se, 3),
                                 round((b - 1) / se, 2)))
cal = pd.DataFrame(cal_rows, columns=["grid", "event", "platform", "cushion_max", "cells",
                                      "trips_m", "rho", "se", "t_vs_1"])
print("CALIBRATION — rho on cells where pay is pinned to the floor.")
print("True value is 1 by accounting. Deviation = the design's bias at that grid.\n")
display(cal.pivot_table(index=["grid", "event", "platform"], columns="cushion_max",
                        values="rho", sort=False).round(3))
save_tab(cal, "tab6j_bound_cell_calibration", latex=True)
record("calibration", cal.to_dict(orient="records"))

tightest = (cal[cal.rho.notna()].sort_values("cushion_max")
              .groupby(["grid", "event", "platform"], as_index=False).first())
print("\nbias at the tightest estimable cushion threshold (rho - 1):")
for _, r in tightest.iterrows():
    print(f"  {r.grid:<16} {r.event} {r.platform:<5} cushion <= ${r.cushion_max:.2f}  "
          f"rho = {r.rho:.3f}  bias = {r.rho - 1:+.3f}  (t vs 1 = {r.t_vs_1:+.2f}, {int(r.cells)} cells)")
print("\nIf this is near zero, the level estimates can be read as behaviour.")
print("If it is not, the levels carry that bias and only differences against it are safe.")

# %%
# --- (B) refinement at (roughly) constant trip coverage ---------------------
# Lower MIN_CELL_N as the grid narrows so that the same trips stay in the sample. Then any
# remaining movement in rho is resolution, not selection.
# always include the run's own MIN_CELL_N so the paper's specification is the baseline
MINN_SWEEP = sorted({MIN_CELL_N, 500, 250, 100, 50, 25}, reverse=True)
cov_rows = []
for label, mw, nw in GRIDS:
    for e in EVENTS:
        pre  = cell_pull(win_sql(e, "pre"))  if mw is None else cell_pull_grid(win_sql(e, "pre"),  mw, nw)
        post = cell_pull(win_sql(e, "post")) if mw is None else cell_pull_grid(win_sql(e, "post"), mw, nw)
        for mn in MINN_SWEEP:
            cg = build_cells(pre, post, e, min_n=mn)      # one SQL pull, cheap re-filtering
            for plat in PLATFORMS:
                cc = cg[cg.platform == plat]
                if len(cc) < 20: continue
                r = fit_cov(cc.d_driver_pay, cc[["dose_total"]], cc.w, cov="HC1")
                cov_rows.append((label, e, plat, mn, len(cc), round(float(cc.w.sum()) / 1e6, 1),
                                 round(float(r.params["dose_total"]), 3),
                                 round(float(r.bse["dose_total"]), 3)))
cov = pd.DataFrame(cov_rows, columns=["grid", "event", "platform", "min_cell_n", "cells",
                                      "trips_m", "rho", "se"])
save_tab(cov, "tab5h_grid_x_support", latex=True)

# for each event-platform, find the (grid, min_n) whose coverage best matches the paper's
matched_rows = []
for e in EVENTS:
    for plat in PLATFORMS:
        base = cov[(cov.grid == "paper bins") & (cov.event == e) & (cov.platform == plat)
                   & (cov.min_cell_n == MIN_CELL_N)]
        if not len(base): continue
        target = float(base.trips_m.iloc[0])
        for label, *_ in GRIDS:
            sub = cov[(cov.grid == label) & (cov.event == e) & (cov.platform == plat)]
            if not len(sub): continue
            pick = sub.iloc[(sub.trips_m - target).abs().argsort().iloc[0]]
            matched_rows.append((e, plat, label, int(pick.min_cell_n), int(pick.cells),
                                 float(pick.trips_m), round(float(pick.trips_m) / target, 2),
                                 float(pick.rho), float(pick.se)))
matched = pd.DataFrame(matched_rows, columns=["event", "platform", "grid", "min_cell_n_used",
                                              "cells", "trips_m", "coverage_vs_paper",
                                              "rho", "se"])
print("\n\nRefinement at MATCHED trip coverage — support held fixed, only resolution changes:")
display(matched.pivot_table(index=["event", "platform"], columns="grid", values="rho",
                            sort=False).round(3))
print("\ncoverage actually achieved (1.00 = same trips as the paper's specification):")
display(matched.pivot_table(index=["event", "platform"], columns="grid",
                            values="coverage_vs_paper", sort=False).round(2))
save_tab(matched, "tab5i_coverage_matched_refinement", latex=True)
print("\nIf rho is flat across this row, addendum 3's wandering was selection and the paper's")
print("estimate is fine. If rho still moves with coverage held fixed, pass-through genuinely")
print("differs across trip types and no single number is 'the' pass-through — the regression")
print("returns a weighted average whose weights are an artefact of the cell definition.")

# %%
# --- (C) the calibrated gap: the paper's statistic, bias differenced out ----
gap_rows = []
for label, mw, nw in GRIDS:
    pre  = cell_pull(win_sql("2026", "pre"))  if mw is None else cell_pull_grid(win_sql("2026", "pre"),  mw, nw)
    post = cell_pull(win_sql("2026", "post")) if mw is None else cell_pull_grid(win_sql("2026", "post"), mw, nw)
    cg = build_cells(pre, post, "2026")
    for plat in PLATFORMS:
        cc = cg[cg.platform == plat]
        res = {}
        for lab, sub in (("bound", cc[cc.cushion_pre <= SLACK_THRESH]),
                         ("slack", cc[cc.cushion_pre > SLACK_THRESH])):
            if len(sub) < 12 or float(sub.dose_total.std()) < 1e-6:
                res[lab] = (np.nan, np.nan, len(sub)); continue
            r = fit_cov(sub.d_driver_pay, sub[["dose_total"]], sub.w, cov="HC1")
            res[lab] = (float(r.params["dose_total"]), float(r.bse["dose_total"]), len(sub))
        b, s = res["bound"], res["slack"]
        bias = b[0] - 1.0                       # what the pinned subsample says the design costs
        slack_cal = s[0] - bias                 # slack estimate net of it
        gap = b[0] - s[0]
        se_gap = math.sqrt(b[1] ** 2 + s[1] ** 2) if np.isfinite(b[1]) and np.isfinite(s[1]) else np.nan
        gap_rows.append((label, plat, b[2], s[2], round(b[0], 3), round(s[0], 3),
                         round(bias, 3), round(slack_cal, 3), round(gap, 3),
                         round(se_gap, 3),
                         round(gap / se_gap, 2) if np.isfinite(se_gap) and se_gap > 0 else np.nan))
calgap = pd.DataFrame(gap_rows, columns=[
    "grid", "platform", "bound_cells", "slack_cells", "rho_bound", "rho_slack",
    "design_bias", "rho_slack_calibrated", "gap", "se_gap", "t_gap"])
print("\n\n2026 slack vs bound, with the bound cells used to calibrate the level:")
display(calgap)
save_tab(calgap, "tab6k_calibrated_gap", latex=True)
record("calibrated_gap", calgap.to_dict(orient="records"))

print("\nreading:")
for plat in PLATFORMS:
    s = calgap[(calgap.platform == plat) & calgap.gap.notna()]
    if not len(s):
        print(f"  {plat}: no grid has both subsamples estimable in this run"); continue
    print(f"  {plat}: gap ranges [{s.gap.min():+.3f}, {s.gap.max():+.3f}], "
          f"|t| ranges [{s.t_gap.abs().min():.1f}, {s.t_gap.abs().max():.1f}]; "
          f"calibrated slack rho ranges [{s.rho_slack_calibrated.min():.3f}, "
          f"{s.rho_slack_calibrated.max():.3f}]")
print("\nA gap that holds its sign and significance across every grid is a finding. A gap that")
print("changes sign is not, and Lyft's does — +0.005 at the paper's bins, -0.216 at the finest.")
print("Whatever is written about Lyft should be written about a specific grid, or not at all.")
