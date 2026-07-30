# %%
# ============================================================================
# ADDENDUM 5 — the last loose end, then stop.
#
# The coverage-matched refinement converged cleanly:
#
#   2024 Uber  1.026  0.977  0.935  0.925  0.926     (coverage 1.00 -> 0.93)
#   2024 Lyft  0.877  0.812  0.773  0.769  0.763     (coverage 1.00 -> 0.88)
#   2026 Uber  0.780  0.806  0.788  0.754  0.729     (coverage 1.00 -> 0.93)
#   2026 Lyft  0.978  1.017  1.008  0.988  0.992     (coverage 1.00 -> 0.90)
#
# Last two grids agree to within 0.025 in every row. So addendum 3's wandering WAS selection,
# and with support held fixed the estimates settle. They settle close to what the corrections
# predicted: 2024 Uber at 0.926 against rho/lambda 0.932 and control+over-control 0.925;
# 2026 Uber at 0.729 against the controlled 0.733. Three routes, one answer.
#
# THE ONE THING STILL UNRESOLVED. The calibration (bound-cell rho, true value 1) behaves
# differently at coarse and fine grids:
#
#              paper   2.0/10   1.0/5   0.5/2   0.25/1
#   2026 Uber  +0.051   +0.210  +0.016  -0.052  -0.110
#   2026 Lyft  +0.011   +0.190  +0.105  -0.052  -0.068
#
# At the paper's own grid the calibration PASSES: +0.051 (t = +0.57) and +0.011 (t = +0.12).
# No detectable design bias where the paper actually estimates. It only goes negative at fine
# grids — and those fine-grid numbers came from the DEFAULT MIN_CELL_N = 500, i.e. from the
# 52-64% selected subsample, not from the coverage-matched one. So the apparent bias may be
# the same selection artefact that made rho wander, showing up in the placebo.
#
# That matters because Lyft's gap sign flip lives entirely at those two fine grids, and
# arrives exactly when the calibration turns negative. If both are selection, both go away.
#
# This addendum re-runs the calibration and the gap with support held fixed. It is the last
# diagnostic I would run before writing.
# ============================================================================

_ensure_con()

# min_cell_n that reproduced the paper's coverage, per event / platform / grid
MATCH = {(r.event, r.platform, r.grid): int(r.min_cell_n_used) for _, r in matched.iterrows()}

final_rows = []
for label, mw, nw in GRIDS:
    for e in EVENTS:
        for plat in PLATFORMS:
            mn = MATCH.get((e, plat, label), MIN_CELL_N)
            pre  = (cell_pull(win_sql(e, "pre"), plat) if mw is None
                    else cell_pull_grid(win_sql(e, "pre"), mw, nw, plat))
            post = (cell_pull(win_sql(e, "post"), plat) if mw is None
                    else cell_pull_grid(win_sql(e, "post"), mw, nw, plat))
            cc = build_cells(pre, post, e, min_n=mn)
            if len(cc) < 20: continue
            r_all = fit_cov(cc.d_driver_pay, cc[["dose_total"]], cc.w, cov="HC1")
            out = {}
            for lab, sub in (("bound", cc[cc.cushion_pre <= SLACK_THRESH]),
                             ("slack", cc[cc.cushion_pre > SLACK_THRESH])):
                if len(sub) < 12 or float(sub.dose_total.std()) < 1e-6:
                    out[lab] = (np.nan, np.nan, len(sub)); continue
                r = fit_cov(sub.d_driver_pay, sub[["dose_total"]], sub.w, cov="HC1")
                out[lab] = (float(r.params["dose_total"]), float(r.bse["dose_total"]), len(sub))
            b, s = out["bound"], out["slack"]
            bias = b[0] - 1.0
            gap = b[0] - s[0]
            se_gap = (math.sqrt(b[1] ** 2 + s[1] ** 2)
                      if np.isfinite(b[1]) and np.isfinite(s[1]) else np.nan)
            final_rows.append((
                label, e, plat, mn, len(cc), round(float(cc.w.sum()) / 1e6, 1),
                round(float(r_all.params["dose_total"]), 3), round(float(r_all.bse["dose_total"]), 3),
                b[2], round(b[0], 3), round(b[1], 3), round(bias, 3),
                round(bias / b[1], 2) if np.isfinite(b[1]) and b[1] > 0 else np.nan,
                s[2], round(s[0], 3), round(s[0] - bias, 3),
                round(gap, 3), round(se_gap, 3),
                round(gap / se_gap, 2) if np.isfinite(se_gap) and se_gap > 0 else np.nan))

final = pd.DataFrame(final_rows, columns=[
    "grid", "event", "platform", "min_cell_n", "cells", "trips_m", "rho_all", "se_all",
    "bound_cells", "rho_bound", "se_bound", "design_bias", "t_bias",
    "slack_cells", "rho_slack", "rho_slack_calibrated", "gap", "se_gap", "t_gap"])
save_tab(final, "tab6l_calibration_and_gap_matched_coverage", latex=True)
record("final_calibrated", final.to_dict(orient="records"))

print("CALIBRATION with support held fixed — does the fine-grid bias survive?\n")
display(final.pivot_table(index=["event", "platform"], columns="grid",
                          values="design_bias", sort=False).round(3))
print("\nt-statistic on the bias (|t| < 1.96 = the design recovers the mechanical 1):")
display(final.pivot_table(index=["event", "platform"], columns="grid",
                          values="t_bias", sort=False).round(2))
print("\nslack-cell rho, calibrated against the bound cells:")
display(final.pivot_table(index=["event", "platform"], columns="grid",
                          values="rho_slack_calibrated", sort=False).round(3))
print("\nthe gap (bound - slack), the paper's central statistic:")
display(final.pivot_table(index=["event", "platform"], columns="grid",
                          values="gap", sort=False).round(3))
print("\nt on the gap:")
display(final.pivot_table(index=["event", "platform"], columns="grid",
                          values="t_gap", sort=False).round(2))

# %%
# --- verdict ---------------------------------------------------------------
print("\n" + "=" * 78)
print("WHAT SURVIVES".center(78))
print("=" * 78)
for e in EVENTS:
    for plat in PLATFORMS:
        s = final[(final.event == e) & (final.platform == plat)]
        if not len(s): continue
        cal_ok = s.t_bias.abs() < 1.96
        n_ok, n_test = int(cal_ok.sum()), int(s.t_bias.notna().sum())
        gaps = s.gap.dropna()
        sign_stable = (len(gaps) > 0) and (gaps.gt(0).all() or gaps.lt(0).all())
        sig = s.t_gap.abs() > 1.96
        print(f"\n{e} {plat}")
        print(f"  level rho across grids : [{s.rho_all.min():.3f}, {s.rho_all.max():.3f}]  "
              f"(settles near {s.rho_all.iloc[-1]:.3f})")
        print(f"  calibration            : passes on {n_ok}/{n_test} grids "
              f"(bias range [{s.design_bias.min():+.3f}, {s.design_bias.max():+.3f}])")
        if len(gaps):
            print(f"  slack-bound gap        : [{gaps.min():+.3f}, {gaps.max():+.3f}], "
                  f"sign {'STABLE' if sign_stable else 'FLIPS'}, "
                  f"significant on {int(sig.sum())}/{int(s.t_gap.notna().sum())} grids")
        else:
            print("  slack-bound gap        : not estimable (one subsample too thin)")
print("\n" + "=" * 78)
print("Rule of thumb for the rewrite: report a level only where the calibration passes on")
print("that grid, and report a gap only where its sign is stable across grids. Everything")
print("that clears both bars is defensible; everything else needs a caveat or a cut.")
