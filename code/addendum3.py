# %%
# ============================================================================
# ADDENDUM 3 — the control-free adjudication: refine the cells until the drift
# has nowhere to hide.
#
# WHERE WE ARE. Three estimates of the same object now exist and they disagree:
#
#              raw (paper)   rho/lambda   composition-controlled
#   2024 Uber      1.026        0.932            0.878
#   2024 Lyft      0.877        0.804            0.776
#   2026 Uber      0.780        0.770            0.733
#   2026 Lyft      0.978        0.980            0.948
#
# My earlier decision rule said: if the ratio and the control disagree, trust the control.
# That rule was wrong, and the data show why. The control moves 2026 as well — by -0.047
# (Uber) and -0.030 (Lyft) — in the very event where lambda = 1.013 and 0.997, i.e. where
# there is no dose-correlated drift left to remove. A correction that fires when there is
# nothing to correct is over-control, not correction. The likely cause is visible in the
# coefficients: beta_minutes runs 0.61-1.26 $/minute against per-minute FLOOR rates of only
# 0.583-0.681, so d_minutes_c is absorbing the pay-length relationship above the floor, not
# just the mechanical floor-length relationship.
#
# Net that over-control out, using the faithful event as a placebo for the control itself:
#
#   2024 Uber:  0.878 + 0.047 = 0.925   vs  rho/lambda 0.932   (gap 0.007)
#   2024 Lyft:  0.776 + 0.030 = 0.806   vs  rho/lambda 0.804   (gap 0.002)
#
# Two corrections built on different assumptions land within 0.01 of each other. That is
# reassuring, but it is still an argument, and arguments about exclusion restrictions are
# exactly what a referee will not want to adjudicate.
#
# THE TEST. The drift exists because a cell is coarse: 7 miles-bins x 5 minutes-bins leaves
# room for composition to move inside a cell between the January-February and March windows.
# Shrink that room and the problem disappears by construction, with no controls at all:
# lambda must go to 1 mechanically as bins narrow, and whatever rho converges to is the
# answer that does not depend on anyone's exclusion restriction.
#
#   * if rho stays near the paper's value as bins narrow, the raw estimate was fine and the
#     drift was harmless;
#   * if rho falls toward ~0.93 / ~0.81 as lambda -> 1, the corrections were right and the
#     draft's 2024 numbers need revising;
#   * if rho keeps falling past them with no sign of settling, something other than
#     composition is going on and none of the three estimates should be reported yet.
#
# Cost: this re-aggregates the clean cache a few times. No re-download. Expect a few minutes
# at the full universe, and expect cell counts to fall and standard errors to widen as the
# grid gets finer — that is the price of the test, not a defect in it.
# ============================================================================

_ensure_con()   # defined in addendum 2; no-op if the connection is already live

def cell_pull_grid(where_sql, mile_w, min_w, platform=None):
    """Cell means on an arbitrary regular miles x minutes grid, same keys otherwise."""
    plat = f" AND platform = '{platform}'" if platform else ""
    return con.execute(f"""
      SELECT platform,
             (FLOOR(miles   / {mile_w}) * {mile_w})::DOUBLE AS miles_bin,
             (FLOOR(minutes / {min_w})  * {min_w})::DOUBLE  AS min_bin,
             boro_pair, how,
             COUNT(*) AS n, AVG(miles) AS miles, AVG(minutes) AS minutes,
             AVG(driver_pay) AS driver_pay, AVG(fare) AS fare, AVG(take) AS take,
             AVG(tips) AS tips, AVG(excess_pay) AS cushion,
             AVG(CASE WHEN ABS(excess_pay) <= 0.10 THEN 1.0 ELSE 0 END) AS at_formula
      FROM trips WHERE boro_pair IS NOT NULL AND ({where_sql}){plat}
      GROUP BY 1,2,3,4,5""").df()

# (label, mile width, minute width) — the paper's irregular bins are roughly 1-7 mi / 10-15 min
GRIDS = [("paper bins", None, None),
         ("2.0 mi / 10 min", 2.0, 10.0),
         ("1.0 mi /  5 min", 1.0, 5.0),
         ("0.5 mi /  2 min", 0.5, 2.0),
         ("0.25 mi / 1 min", 0.25, 1.0)]

grid_rows = []
for label, mw, nw in GRIDS:
    for e in EVENTS:
        pre  = cell_pull(win_sql(e, "pre"))  if mw is None else cell_pull_grid(win_sql(e, "pre"),  mw, nw)
        post = cell_pull(win_sql(e, "post")) if mw is None else cell_pull_grid(win_sql(e, "post"), mw, nw)
        cg = build_cells(pre, post, e)
        for plat in PLATFORMS:
            cc = cg[cg.platform == plat].copy()
            if len(cc) < 20:
                grid_rows.append((label, e, plat, len(cc), np.nan, np.nan, np.nan, np.nan,
                                  np.nan, np.nan)); continue
            cc["d_floor_realized"] = cc.d_driver_pay - cc.d_cushion
            r_rho = fit_cov(cc.d_driver_pay,     cc[["dose_total"]], cc.w, cov="HC1")
            r_lam = fit_cov(cc.d_floor_realized, cc[["dose_total"]], cc.w, cov="HC1")
            rho, se = float(r_rho.params["dose_total"]), float(r_rho.bse["dose_total"])
            lam     = float(r_lam.params["dose_total"])
            # how much composition room is left inside a cell?
            drift_min = float(np.average((cc.minutes_post - cc.minutes_pre).abs(), weights=cc.w))
            grid_rows.append((label, e, plat, len(cc), round(float(cc.w.sum()) / 1e6, 1),
                              round(rho, 3), round(se, 3), round((rho - 1) / se, 2),
                              round(lam, 3), round(drift_min, 3)))

grid = pd.DataFrame(grid_rows, columns=["grid", "event", "platform", "cells", "trips_m",
                                        "rho", "se", "t_vs_1", "lambda", "mean_abs_d_minutes"])
print("Pass-through and dose fidelity as the cell grid is refined:\n")
display(grid)
save_tab(grid, "tab5f_grid_refinement", latex=True)
record("grid_refinement", grid.to_dict(orient="records"))

print("\nrho by grid (rows) and event-platform (columns):")
display(grid.pivot_table(index="grid", columns=["event", "platform"], values="rho",
                         sort=False).round(3))
print("\nlambda by grid — this is the column that must approach 1.000 for the test to be valid:")
display(grid.pivot_table(index="grid", columns=["event", "platform"], values="lambda",
                         sort=False).round(3))

# %%
# --- verdict: what does rho converge to, and does it match the corrections? --
targets = {("2024", "Uber"): 0.932, ("2024", "Lyft"): 0.804,
           ("2026", "Uber"): 0.770, ("2026", "Lyft"): 0.980}
conv_rows = []
for (e, plat), tgt in targets.items():
    sub = grid[(grid.event == e) & (grid.platform == plat) & grid.rho.notna()]
    if len(sub) < 2: continue
    coarse = sub.iloc[0]
    finest = sub.iloc[-1]
    lam_ok = abs(float(finest["lambda"]) - 1) < 0.02
    conv_rows.append((e, plat, float(coarse.rho), float(finest.rho), float(finest.se),
                      float(finest["lambda"]), lam_ok, tgt,
                      round(float(finest.rho) - tgt, 3), round(float(finest.t_vs_1), 2),
                      "complete" if abs(float(finest.t_vs_1)) < 1.96 else "below one"))
conv = pd.DataFrame(conv_rows, columns=[
    "event", "platform", "rho_paper_bins", "rho_finest", "se_finest", "lambda_finest",
    "lambda_reached_1", "correction_target", "finest_minus_target", "t_vs_1_finest",
    "verdict_finest"])
print("\nConvergence check — does refinement land where the corrections said it would?")
display(conv)
save_tab(conv, "tab5g_grid_convergence", latex=True)

print("\nReading:")
for _, r in conv.iterrows():
    if not r.lambda_reached_1:
        note = f"lambda still {r.lambda_finest:.3f} at the finest grid — refine further before concluding"
    elif abs(r.finest_minus_target) < 0.03:
        note = f"lands on the corrected value ({r.correction_target:.3f}); corrections vindicated"
    elif r.rho_finest < r.correction_target - 0.03:
        note = "overshoots the corrections — something beyond composition is moving"
    else:
        note = f"stays near the paper's {r.rho_paper_bins:.3f}; drift was harmless"
    print(f"  {r.event} {r.platform:<5} {r.rho_paper_bins:.3f} -> {r.rho_finest:.3f} "
          f"(lambda {r.lambda_finest:.3f})  {note}")

# %%
# --- the central result under refinement -----------------------------------
# Whatever happens to the levels, the paper's contribution is a GAP between slack and bound
# cells within 2026. A gap is far more robust to a common bias than a level is. Check it.
gap_rows = []
for label, mw, nw in GRIDS:
    pre  = cell_pull(win_sql("2026", "pre"))  if mw is None else cell_pull_grid(win_sql("2026", "pre"),  mw, nw)
    post = cell_pull(win_sql("2026", "post")) if mw is None else cell_pull_grid(win_sql("2026", "post"), mw, nw)
    cg = build_cells(pre, post, "2026")
    for plat in PLATFORMS:
        cc = cg[cg.platform == plat]
        out = {}
        for lab, sub in (("bound", cc[cc.cushion_pre <= SLACK_THRESH]),
                         ("slack", cc[cc.cushion_pre > SLACK_THRESH])):
            if len(sub) < 12 or float(sub.dose_total.std()) < 1e-6:
                out[lab] = (np.nan, np.nan, len(sub)); continue
            r = fit_cov(sub.d_driver_pay, sub[["dose_total"]], sub.w, cov="HC1")
            out[lab] = (float(r.params["dose_total"]), float(r.bse["dose_total"]), len(sub))
        b, s = out.get("bound", (np.nan,) * 3), out.get("slack", (np.nan,) * 3)
        gap = b[0] - s[0]
        se_gap = math.sqrt(b[1] ** 2 + s[1] ** 2) if np.isfinite(b[1]) and np.isfinite(s[1]) else np.nan
        gap_rows.append((label, plat, b[2], s[2], round(b[0], 3), round(s[0], 3),
                         round(gap, 3), round(se_gap, 3),
                         round(gap / se_gap, 2) if np.isfinite(se_gap) and se_gap > 0 else np.nan))
gaps = pd.DataFrame(gap_rows, columns=["grid", "platform", "bound_cells", "slack_cells",
                                       "rho_bound", "rho_slack", "gap", "se_gap", "t_gap"])
print("\nThe 2026 slack-bound gap — the paper's central result — under grid refinement:")
display(gaps)
save_tab(gaps, "tab6i_central_gap_grid_refinement", latex=True)
print("\nLevels can move under a common bias while a within-event gap survives it. If the Uber")
print("gap holds at roughly +0.2 with t > 2 across every grid, the paper's contribution is")
print("independent of everything argued about above, and only the level statements in the")
print("abstract need revisiting.")
