# %%
# ============================================================================
# ADDENDUM 2 — composition-controlled pass-through.
# Paste after Addendum 1. Uses objects already in memory; runs in seconds.
#
# WHY. Addendum 1 established that in 2024 the cells assigned a larger dose also drifted
# toward longer trips between the January–February and March windows (λ = 1.101 Uber,
# 1.091 Lyft, both t > 4), while in 2026 they did not (λ = 1.013, 0.997, both ns).
#
# The ratio ρ/λ is one way to handle that, but it is not the best way, for two reasons.
# First, its standard error has to be assembled by delta method from two regressions that
# share a regressor, so it is only approximate. Second — and this is the substantive point —
# ρ/λ implicitly treats the assigned dose as an instrument for the realized floor change,
# which requires the dose to affect pay ONLY through the floor. That exclusion restriction
# is not credible here: dose_c is a deterministic function of cell trip length, so high-dose
# cells are long-trip cells, and if long-trip cells lengthened further between windows then
# their pay rose for a purely mechanical reason that has nothing to do with the rate change.
#
# The clean specification adds the drift directly:
#
#     Δpay_c = α + ρ·dose_c + β₁·Δminutes_c + β₂·Δmiles_c + ε_c
#
# Note that dose_c is built from composition LEVELS at the pre/post midpoint while the controls
# are composition CHANGES, so there is no mechanical collinearity and ρ stays identified.
#
# This is not a new idea imported from outside the paper — it is the specification §9 ALREADY
# applies to fares, where "the apparent fare response vanishes once cell composition controls
# (miles, minutes) are added". The draft never applies the same control to driver pay. Addendum 1
# says why that asymmetry matters: the drift the fare regression is protected against is present,
# significant, and event-specific.
# ============================================================================

comp_rows = []
for e, c in cells_by_event.items():
    for plat in PLATFORMS:
        cc = c[c.platform == plat].copy()
        cc["d_minutes_c"] = cc.minutes_post - cc.minutes_pre
        cc["d_miles_c"]   = cc.miles_post - cc.miles_pre
        g = two_way_groups(cc)

        r_raw  = fit_cov(cc.d_driver_pay, cc[["dose_total"]], cc.w, cov="HC1")
        r_ctrl = fit_cov(cc.d_driver_pay, cc[["dose_total", "d_minutes_c", "d_miles_c"]],
                         cc.w, cov="HC1")
        r_ctrl2 = fit_cov(cc.d_driver_pay, cc[["dose_total", "d_minutes_c", "d_miles_c"]],
                          cc.w, groups=g, cov="cluster", label=f"pay+controls {e} {plat}")

        b_raw  = float(r_raw.params["dose_total"])
        b, se  = float(r_ctrl.params["dose_total"]), float(r_ctrl.bse["dose_total"])
        se2    = float(r_ctrl2.bse["dose_total"])
        lam    = float(fid.query("event == @e and platform == @plat")["lambda"].iloc[0])
        comp_rows.append((e, plat, round(b_raw, 3), round(b, 3), round(se, 3), round(se2, 3),
                          round((b - 1) / se, 2), round(b - b_raw, 3), round(b_raw / lam, 3),
                          round(float(r_ctrl.params["d_minutes_c"]), 3),
                          round(float(r_ctrl.bse["d_minutes_c"]), 3),
                          round(float(r_ctrl.params["d_miles_c"]), 3),
                          round(float(r_ctrl.bse["d_miles_c"]), 3),
                          round(float(r_ctrl.rsquared), 3)))

compc = pd.DataFrame(comp_rows, columns=[
    "event", "platform", "rho_raw", "rho_ctrl", "HC1_se", "two_way_se", "t_vs_1_ctrl",
    "shift", "rho_over_lambda", "beta_minutes", "se_min", "beta_miles", "se_miles", "R2"])
print("Pass-through with cell-composition controls — the specification §9 already uses for fares:")
print("  Δpay_c = α + ρ·dose_c + β₁·Δminutes_c + β₂·Δmiles_c\n")
display(compc)
save_tab(compc, "tab5d_composition_controlled_passthrough", latex=True)
record("composition_controlled",
       {f"{r.event}|{r.platform}": dict(rho_raw=float(r.rho_raw), rho_ctrl=float(r.rho_ctrl),
                                        se=float(r.HC1_se), t_vs_1=float(r.t_vs_1_ctrl))
        for _, r in compc.iterrows()})

print("\nThree estimates of the same object, per event-platform:")
print(f"{'':14}{'raw (paper)':>13}{'ratio rho/lambda':>19}{'composition-controlled':>25}")
for _, r in compc.iterrows():
    print(f"  {r.event} {r.platform:<7}{r.rho_raw:>13.3f}{r.rho_over_lambda:>19.3f}"
          f"{r.rho_ctrl:>19.3f}  (t vs 1 = {r.t_vs_1_ctrl:+.2f})")
print("\nIf the ratio and the controlled estimate agree, the correction is real and the choice")
print("between them is cosmetic. If they disagree, the exclusion restriction behind the ratio")
print("is doing work and the controlled estimate is the one to report.")

# %%
# --- verdict table: which abstract claims are estimand-dependent? ------------
verdict_rows = []
for _, r in compc.iterrows():
    h = head.query("event == @r.event and platform == @r.platform").iloc[0]
    def _v(rho, t):
        return "complete" if abs(t) < 1.96 else ("below one" if rho < 1 else "above one")
    v_raw  = _v(r.rho_raw, h.t_vs_1)
    v_ctrl = _v(r.rho_ctrl, r.t_vs_1_ctrl)
    verdict_rows.append((r.event, r.platform, r.rho_raw, h.t_vs_1, v_raw,
                         r.rho_ctrl, r.t_vs_1_ctrl, v_ctrl,
                         "SAME" if v_raw == v_ctrl else "*** CHANGES ***"))
verd = pd.DataFrame(verdict_rows, columns=[
    "event", "platform", "rho_raw", "t_raw", "verdict_raw",
    "rho_ctrl", "t_ctrl", "verdict_ctrl", "stability"])
print("\nDoes the paper's verdict survive the control?")
display(verd)
save_tab(verd, "tab5e_verdict_stability", latex=True)

n_flip = int((verd.stability != "SAME").sum())
print(f"\n{n_flip} of {len(verd)} event-platform verdicts change under composition controls.")
if n_flip:
    for _, r in verd[verd.stability != "SAME"].iterrows():
        print(f"  {r.event} {r.platform}: '{r.verdict_raw}' -> '{r.verdict_ctrl}'  "
              f"(ρ {r.rho_raw:.3f} -> {r.rho_ctrl:.3f})")
    print("\nThe abstract's count of 'complete in N of four' depends on this. Report whichever")
    print("specification you prefer, but report that the other exists.")

# %%
# --- does the CENTRAL result move? slack/bound with the same controls -------
# The §6 finding lives entirely inside the 2026 event, where λ ≈ 1, so it should be
# untouched. Confirming that is worth more than assuming it.
sb_rows = []
for e, c in cells_by_event.items():
    for plat in PLATFORMS:
        cc = c[c.platform == plat].copy()
        cc["d_minutes_c"] = cc.minutes_post - cc.minutes_pre
        cc["d_miles_c"]   = cc.miles_post - cc.miles_pre
        for lab, sub in (("bound", cc[cc.cushion_pre <= SLACK_THRESH]),
                         ("slack", cc[cc.cushion_pre > SLACK_THRESH])):
            if len(sub) < 12 or float(sub.dose_total.std()) < 1e-6:
                sb_rows.append((e, plat, lab, len(sub), np.nan, np.nan, np.nan)); continue
            r0 = fit_cov(sub.d_driver_pay, sub[["dose_total"]], sub.w, cov="HC1")
            r1 = fit_cov(sub.d_driver_pay, sub[["dose_total", "d_minutes_c", "d_miles_c"]],
                         sub.w, cov="HC1")
            sb_rows.append((e, plat, lab, len(sub), round(float(r0.params["dose_total"]), 3),
                            round(float(r1.params["dose_total"]), 3),
                            round(float(r1.bse["dose_total"]), 3)))
sb = pd.DataFrame(sb_rows, columns=["event", "platform", "subsample", "cells",
                                    "rho_raw", "rho_ctrl", "se_ctrl"])
print("\nSlack vs bound, with and without composition controls (paper Table 6):")
display(sb)
save_tab(sb, "tab6g_slack_bound_composition_controlled", latex=True)

def _pick(e, p, s, col):
    q = sb.query("event==@e and platform==@p and subsample==@s")
    return float(q[col].iloc[0]) if len(q) and pd.notna(q[col].iloc[0]) else np.nan
g_raw  = _pick("2026", "Uber", "bound", "rho_raw")  - _pick("2026", "Uber", "slack", "rho_raw")
g_ctrl = _pick("2026", "Uber", "bound", "rho_ctrl") - _pick("2026", "Uber", "slack", "rho_ctrl")
print(f"\n2026 Uber slack-bound gap:  raw {g_raw:+.3f}   composition-controlled {g_ctrl:+.3f}")
print("The central result of the paper sits inside the event where the dose is faithful,")
print("so it should barely move. That is the claim being checked, not assumed.")
record("central_result_gap", dict(raw=None if not np.isfinite(g_raw) else round(g_raw, 3),
                                  controlled=None if not np.isfinite(g_ctrl) else round(g_ctrl, 3)))

# %%
# --- (D) the decisive test: measure the drift with NO rate change at all -----
# Everything above infers composition drift from a window that also contains a rate change.
# The §9 placebo windows contain no rate change at all: both halves sit inside January–February
# under one set of rates, so the "realized floor change" in those cells is composition and
# nothing else. Running lambda there isolates the drift with the treatment removed.
#
# It also settles whether the drift may be controlled for. A control is only legitimate if it
# is not itself a response to the treatment. Two pieces of evidence say it is not:
#   (i) if lambda deviates from 1 in a window with no rate change, the drift is seasonal;
#  (ii) both events are same-signed rate increases (2024: +0.0197/min, +0.0459/mile;
#       2026: +0.0220/min, +0.0421/mile) yet composition moved in OPPOSITE directions
#       (+0.13 minutes in 2024, -0.07 in 2026). A behavioural response to a rate increase
#       cannot change sign when the rate change does not.
# Part (D) is the only block here that needs SQL, and §14 of the notebook closes the DuckDB
# connection at the end of the run. Re-open it against the existing clean cache if needed —
# this re-reads nothing, it just re-creates the two views over cached Parquet.
def _ensure_con():
    global con
    try:
        con.execute("SELECT 1").fetchone()
        return
    except Exception:
        pass
    con = duck_con()
    _f = "[" + ", ".join(f"'{p}'" for p in CLEAN_FILES) + "]"
    con.execute(f"CREATE OR REPLACE VIEW trips_all AS "
                f"SELECT * FROM read_parquet({_f}, union_by_name=true)")
    con.execute("CREATE OR REPLACE VIEW trips AS SELECT * FROM trips_all WHERE seg = 'standard'")
    print("re-opened the DuckDB connection over the existing clean cache (no re-download)")

_ensure_con()

lam_plc_rows = []
for e in EVENTS:
    lo, mid, hi = placebo_split(e)
    w1 = f"date BETWEEN DATE '{lo}' AND DATE '{mid}'"
    w2 = f"date > DATE '{mid}' AND date <= DATE '{hi}'"
    pc = placebo_cells(e, w1, w2)
    for plat in PLATFORMS:
        cc = pc[pc.platform == plat].copy()
        if len(cc) < 12: continue
        cc["d_floor_realized"] = cc.d_driver_pay - cc.d_cushion   # pure composition here
        r = fit_cov(cc.d_floor_realized, cc[["dose_total"]], cc.w, cov="HC1")
        lam_p, se_p = float(r.params["dose_total"]), float(r.bse["dose_total"])
        lam_event = float(fid.query("event == @e and platform == @plat")["lambda"].iloc[0])
        lam_plc_rows.append((e, plat, len(cc), round(lam_p, 3), round(se_p, 3),
                             round(lam_p / se_p, 2), round(lam_event - 1, 3),
                             round(float(np.average(cc.minutes_post - cc.minutes_pre,
                                                    weights=cc.w)), 3)))
lam_plc = pd.DataFrame(lam_plc_rows, columns=[
    "event", "platform", "cells", "lambda_placebo", "se", "t_vs_0",
    "lambda_event_minus_1", "mean_d_minutes_placebo"])
print("\nDrift measured inside a window with NO rate change (the §9 placebo split):")
print("lambda_placebo is composition drift alone. It should be ~0 if the design is clean,")
print("and it should have the same sign as (lambda_event - 1) if the 2024 gap is seasonal.\n")
display(lam_plc)
save_tab(lam_plc, "tab6h_drift_placebo", latex=True)
record("drift_placebo", {f"{r.event}|{r.platform}": dict(lam=float(r.lambda_placebo),
                                                         se=float(r.se), t=float(r.t_vs_0))
                         for _, r in lam_plc.iterrows()})
print("A non-zero lambda_placebo means cell composition drifts within a fixed-formula window in a")
print("dose-correlated way — the driver-pay analogue of the fare/take drift the paper already")
print("documents in Table 8 panel A. That is a finding about the design, not about the platforms.")
