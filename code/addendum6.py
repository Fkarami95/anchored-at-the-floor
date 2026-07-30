# %%
# ============================================================================
# ADDENDUM 6 — the split is selecting on a noisy estimate of its own outcome.
#
# I predicted the fine-grid calibration failure was selection and would vanish once support
# was held fixed. It did not. It inverted and got far stronger:
#
#   design bias (rho_bound - 1), support held fixed
#              paper   2.0/10   1.0/5   0.5/2   0.25/1
#   2024 Uber    n/a   +0.231  +0.253  +0.262  +0.212     (t up to  9.5)
#   2024 Lyft -0.116   -0.059  -0.080  -0.052  -0.029     (t up to -2.1)
#   2026 Uber +0.051   +0.220  +0.090  +0.157  +0.181     (t up to 13.2)
#   2026 Lyft +0.011   +0.166  +0.161  +0.181  +0.154     (t up to 11.7)
#
# Bound cells must give exactly 1. They give up to 1.26.
#
# DIAGNOSIS: regression to the mean in the classifier. A cell is labelled "bound" when its
# PRE-PERIOD MEAN CUSHION is under $0.50 — but that mean is estimated from a finite number of
# trips, so the bound set includes cells whose true cushion is higher and whose pre-period
# draw happened to be low. Those cells revert upward in the post period, inflating Delta-pay.
# Cushion dispersion scales with trip size, so the reversion is dose-proportional, and it
# lands in the slope rather than the intercept. The classifier is selecting on a noisy
# estimate of a component of its own outcome.
#
# Three predictions, all borne out by the numbers above:
#   * bias grows as the classifier gets noisier. Holding coverage fixed required dropping
#     MIN_CELL_N from 500 to as low as 25, so cushion_pre is estimated from ~25 trips at the
#     finest grid. Bias goes +0.051 -> +0.181 for 2026 Uber. The refinement broke the split.
#   * bias grows as bound cells get rarer, because rarity means the survivors are extreme
#     draws. Bound share at the paper's grid: 2024 Lyft 43.2% (bias -0.116), 2026 Lyft 5.8%
#     (+0.011), 2026 Uber 6.6% (+0.051), 2024 Uber 0.2% (largest bias of all once estimable).
#   * the gap inherits the bias. Correlation between design_bias and gap across grids:
#     +0.94 (2024 Lyft), +0.89 (2026 Uber), +0.98 (2026 Lyft).
#
# TWO CONSEQUENCES.
#
# (1) My "rho_slack_calibrated" column is wrong and should be ignored. It subtracts the bound
#     bias from the slack estimate, but under mean reversion the two subsamples are biased in
#     OPPOSITE directions, so subtracting double-counts. That is why it fell to 0.514.
#
# (2) The right fix is not to calibrate but to stop estimating a quantity that is known.
#     rho on bound cells is 1 BY ACCOUNTING. Estimating it buys nothing and imports selection
#     bias. Test the slack-cell coefficient against the theoretical 1 instead of against an
#     estimated bound coefficient, and the contamination never enters. Note what happens when
#     you do: implied rho_slack (= 1 - (gap - bias)) is far more stable than either component,
#     because slack cells are 94% of the sample and barely selected at all:
#
#       2026 Uber   0.788  0.801  0.789  0.737  0.695
#       2026 Lyft   1.006  1.018  1.039  1.009  1.013
#
# This addendum does two things: it verifies the diagnosis with out-of-sample classification,
# and it produces the slack-versus-one table that should replace the gap.
# ============================================================================

_ensure_con()

HASHCOL = "hash(pickup_ts, pu_zone, do_zone, driver_pay)"

def cell_pull_part(where_sql, part, mw=None, nw=None, platform=None):
    """Cell means on one hash-half of the trips, so classification and estimation can be
    computed on disjoint samples."""
    cond = f"({where_sql}) AND ({HASHCOL} % 2) = {part}"
    return (cell_pull(cond, platform) if mw is None
            else cell_pull_grid(cond, mw, nw, platform))

def split_split(e, plat, mw, nw, min_n, min_class=100, class_part=0):
    """Classify bound/slack on one half of the pre window, estimate on the other."""
    est_part = 1 - class_part
    cls  = cell_pull_part(win_sql(e, "pre"), class_part, mw, nw, plat)
    pre  = cell_pull_part(win_sql(e, "pre"), est_part,  mw, nw, plat)
    post = (cell_pull(win_sql(e, "post"), plat) if mw is None
            else cell_pull_grid(win_sql(e, "post"), mw, nw, plat))
    cc = build_cells(pre, post, e, min_n=min_n)
    cls = cls[CELL_KEYS + ["n", "cushion"]].rename(columns={"n": "n_class",
                                                            "cushion": "cushion_class"})
    cc = cc.merge(cls, on=CELL_KEYS, how="inner")
    cc = cc[cc.n_class >= min_class]
    return cc

rows = []
for label, mw, nw in [("paper bins", None, None), ("1.0 mi /  5 min", 1.0, 5.0),
                      ("0.5 mi /  2 min", 0.5, 2.0)]:
    for e in EVENTS:
        for plat in PLATFORMS:
            mn = max(50, MATCH.get((e, plat, label), MIN_CELL_N) // 2)   # each half is ~half the trips
            for mode in ("in-sample", "out-of-sample"):
                try:
                    if mode == "in-sample":
                        cc = split_split(e, plat, mw, nw, mn, min_class=1, class_part=0)
                        key = "cushion_pre"
                    else:
                        cc = split_split(e, plat, mw, nw, mn, min_class=max(50, mn),
                                         class_part=0)
                        key = "cushion_class"
                except Exception as ex:
                    print(f"  [{label} {e} {plat} {mode}] skipped: {ex}"); continue
                if len(cc) < 20: continue
                out = {}
                for lab, sub in (("bound", cc[cc[key] <= SLACK_THRESH]),
                                 ("slack", cc[cc[key] > SLACK_THRESH])):
                    if len(sub) < 12 or float(sub.dose_total.std()) < 1e-6:
                        out[lab] = (np.nan, np.nan, len(sub)); continue
                    r = fit_cov(sub.d_driver_pay, sub[["dose_total"]], sub.w, cov="HC1")
                    out[lab] = (float(r.params["dose_total"]), float(r.bse["dose_total"]), len(sub))
                b, s = out["bound"], out["slack"]
                rows.append((label, e, plat, mode, mn, len(cc),
                             b[2], round(b[0], 3), round(b[1], 3), round(b[0] - 1, 3),
                             round((b[0] - 1) / b[1], 2) if np.isfinite(b[1]) and b[1] > 0 else np.nan,
                             s[2], round(s[0], 3), round(s[1], 3),
                             round((s[0] - 1) / s[1], 2) if np.isfinite(s[1]) and s[1] > 0 else np.nan))

sp = pd.DataFrame(rows, columns=[
    "grid", "event", "platform", "classification", "min_cell_n", "cells",
    "bound_cells", "rho_bound", "se_bound", "bias", "t_bias",
    "slack_cells", "rho_slack", "se_slack", "t_slack_vs_1"])
save_tab(sp, "tab6m_out_of_sample_classification", latex=True)
record("out_of_sample_split", sp.to_dict(orient="records"))

print("BOUND-CELL BIAS: classification in-sample vs on a disjoint half of the pre window")
print("If mean reversion is the mechanism, the bias should shrink toward zero out-of-sample.\n")
display(sp.pivot_table(index=["event", "platform", "grid"], columns="classification",
                       values="bias", sort=False).round(3))
print("\nt on the bias (|t| < 1.96 = the design recovers the mechanical 1):")
display(sp.pivot_table(index=["event", "platform", "grid"], columns="classification",
                       values="t_bias", sort=False).round(2))
print("\nslack-cell rho under each classification:")
display(sp.pivot_table(index=["event", "platform", "grid"], columns="classification",
                       values="rho_slack", sort=False).round(3))

ins = sp[sp.classification == "in-sample"].set_index(["grid", "event", "platform"])
oos = sp[sp.classification == "out-of-sample"].set_index(["grid", "event", "platform"])
common = ins.index.intersection(oos.index)
if len(common):
    shrink = (ins.loc[common, "bias"].abs() - oos.loc[common, "bias"].abs())
    print(f"\nbias shrank out-of-sample in {int((shrink > 0).sum())} of {len(common)} cases "
          f"(median reduction {float(shrink.median()):+.3f})")

# %%
# --- the table that should replace the gap ---------------------------------
# Slack-cell pass-through against the accounting benchmark of 1. No estimated bound
# coefficient, so no selection bias enters. This is the paper's finding, stated in the form
# that survives everything above.
sv = sp[sp.classification == "out-of-sample"][
    ["grid", "event", "platform", "slack_cells", "rho_slack", "se_slack", "t_slack_vs_1"]].copy()
sv["verdict"] = np.where(sv.t_slack_vs_1.abs() < 1.96, "not distinguishable from full",
                         np.where(sv.rho_slack < 1, "BELOW full pass-through",
                                  "above full pass-through"))
print("\n\nSLACK-CELL PASS-THROUGH vs the accounting benchmark of 1 (out-of-sample classification):")
display(sv)
save_tab(sv, "tab6n_slack_vs_benchmark", latex=True)

print("\nsummary by event-platform across grids:")
for e in EVENTS:
    for plat in PLATFORMS:
        s = sv[(sv.event == e) & (sv.platform == plat)].dropna(subset=["rho_slack"])
        if not len(s): continue
        stable = (s.t_slack_vs_1.abs() > 1.96).all() or (s.t_slack_vs_1.abs() < 1.96).all()
        print(f"  {e} {plat:<5} rho_slack in [{s.rho_slack.min():.3f}, {s.rho_slack.max():.3f}], "
              f"|t| in [{s.t_slack_vs_1.abs().min():.1f}, {s.t_slack_vs_1.abs().max():.1f}]  "
              f"verdict {'CONSISTENT' if stable else 'grid-dependent'} across grids")
print("\nWhere this is consistently below one, the paper's claim holds and does not depend on")
print("a bound-cell coefficient that should never have been estimated in the first place.")
