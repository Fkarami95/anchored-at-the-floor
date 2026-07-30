# %%
# ============================================================================
# ADDENDUM to anchored_v12 — paste this into the live kernel after §8b.
# It uses only objects already in memory (cells_by_event, head, fit_cov,
# save_tab, record, PLATFORMS, EVENTS) — no re-download, no re-ETL, seconds to run.
#
# Two things: (A) a Windows encoding fix for save_tab, and (B) the dose-fidelity
# diagnostic that the §8b Δcushion column turned out to be pointing at.
# ============================================================================

# --- (A) fix: LaTeX/CSV export died on Windows for tables containing "Δ" -----
# cp1252 is the default text encoding on Windows, and it has no Δ. Every table
# whose column labels came from the drift diagnostic silently lost its .tex file
# ("charmap codec can't encode character '\u0394'"). Force UTF-8 on both writers.
def save_tab(df, name, latex=False, **lx):
    """CSV is the canonical output; .tex is best-effort sugar. UTF-8 on both."""
    global _LATEX_WARNED
    df.to_csv(TAB_DIR / f"{name}.csv", index=False, encoding="utf-8")
    if latex:
        try:
            (TAB_DIR / f"{name}.tex").write_text(
                df.to_latex(index=False, float_format="%.3f", **lx), encoding="utf-8")
        except Exception as e:
            if not _LATEX_WARNED:
                print(f"[save_tab] LaTeX export skipped ({type(e).__name__}: {e}). CSVs still written.")
                _LATEX_WARNED = True
    return df

# re-export the two tables that lost their .tex on the first pass
save_tab(drift, "tab8a_placebo_fare_take_drift", latex=True)
print("re-exported tab8a with UTF-8 encoding")


# %%
# --- (B) dose fidelity: does the constructed dose track the REALIZED floor change? ---
#
# Why this exists. In §8b, ρ_cushion should be ρ_pay − 1 if the constructed dose and the
# realized change in the formula floor moved together one-for-one. In the full-universe run
# they do not, and the gap differs across events:
#
#     2024 Uber  ρ_pay 1.026,  ρ_cushion −0.075  ->  gap 1.101
#     2024 Lyft  ρ_pay 0.877,  ρ_cushion −0.214  ->  gap 1.091
#     2026 Uber  ρ_pay 0.780,  ρ_cushion −0.232  ->  gap 1.012
#     2026 Lyft  ρ_pay 0.978,  ρ_cushion −0.019  ->  gap 0.997
#
# The identity is cushion_c = pay_c − floor_c, so
#     Δcushion_c = Δpay_c − Δfloor_c^realized
# and regressing each side on the constructed dose gives
#     λ ≡ ρ_pay − ρ_cushion = cov(Δfloor^realized, dose) / var(dose).
#
# λ is therefore a measurable property of the design, not a nuisance: it asks whether a cell
# assigned a $1 larger mandated increase actually experienced a $1 larger floor. λ = 1 means the
# dose is faithful. λ = 1.10 means realized floors rose 10% faster than the assigned dose, in a
# way that is correlated with the dose itself — within-cell composition drifted between the
# January–February and March windows, and drifted more in the cells that were dosed harder.
#
# This is estimated directly below rather than inferred from the subtraction, with the
# composition channel decomposed into its minutes and miles parts so the source is visible.
#
# Reading discipline. λ ≠ 1 does NOT mean ρ_pay is "wrong". The paper deliberately evaluates the
# dose at fixed pre/post-midpoint composition precisely so the regressor is not contaminated by
# endogenous trip-mix responses; that is the right choice for a reduced form. What λ does say is
# that ρ_pay answers "pay response per dollar of ASSIGNED dose", and ρ_pay/λ answers "per dollar
# of REALIZED floor increase" — and that the two questions have the same answer in 2026 (λ ≈ 1.0)
# but not in 2024 (λ ≈ 1.10). Since the paper's headline compares 2024 against 2026, that
# asymmetry belongs in the text.

fid_rows = []
for e, c in cells_by_event.items():
    for plat in PLATFORMS:
        cc = c[c.platform == plat].copy()
        # floor_c = pay_c - cushion_c, so the realized floor change needs no new SQL
        cc["d_floor_realized"] = cc.d_driver_pay - cc.d_cushion
        r = fit_cov(cc.d_floor_realized, cc[["dose_total"]], cc.w, cov="HC1")
        lam, se_lam = float(r.params["dose_total"]), float(r.bse["dose_total"])
        t_vs_one = (lam - 1) / se_lam

        # where does the drift come from: minutes or miles?
        dmin, dmile = EVENTS[e]["d_min"], EVENTS[e]["d_mile"]
        d_minutes = cc.minutes_post - cc.minutes_pre
        d_miles   = cc.miles_post - cc.miles_pre
        # realized floor change = (assigned dose) + (rate_post x composition drift)
        drift_min  = float(np.average(EVENTS[e]["post"][0] * d_minutes, weights=cc.w))
        drift_mile = float(np.average(EVENTS[e]["post"][1] * d_miles,   weights=cc.w))

        rho_pay = float(head.query("event == @e and platform == @plat").rho.iloc[0])
        fid_rows.append((e, plat, round(lam, 3), round(se_lam, 3), round(t_vs_one, 2),
                         rho_pay, round(rho_pay / lam, 3),
                         round(drift_min, 3), round(drift_mile, 3),
                         round(float(np.average(d_minutes, weights=cc.w)), 3),
                         round(float(np.average(d_miles, weights=cc.w)), 3)))

fid = pd.DataFrame(fid_rows, columns=[
    "event", "platform", "lambda", "se", "t_vs_1", "rho_pay", "rho_per_realized_dollar",
    "drift_from_minutes_$", "drift_from_miles_$", "mean_d_minutes", "mean_d_miles"])
print("Dose fidelity: regression of the REALIZED cell floor change on the ASSIGNED dose")
print("λ = 1 means the dose is faithful; λ > 1 means dosed-harder cells also drifted longer.\n")
display(fid)
save_tab(fid, "tab6e_dose_fidelity", latex=True)
record("dose_fidelity", {f"{r.event}|{r.platform}":
                         dict(lam=float(r["lambda"]), se=float(r.se), t_vs_1=float(r.t_vs_1),
                              rho_per_realized=float(r.rho_per_realized_dollar))
                         for _, r in fid.iterrows()})

print("\nInterpretation:")
for _, r in fid.iterrows():
    verdict = ("faithful" if abs(r.t_vs_1) < 1.96 else
               f"drifts {'up' if r['lambda'] > 1 else 'down'}")
    print(f"  {r.event} {r.platform:<5} λ = {r['lambda']:.3f} (SE {r.se:.3f}, t vs 1 = {r.t_vs_1:+.2f})  "
          f"{verdict:<12} ρ per assigned $ = {r.rho_pay:.3f}, per realized $ = "
          f"{r.rho_per_realized_dollar:.3f}")

# %%
# --- (C) does the 2024/2026 comparison survive the fidelity correction? ------
# The paper's structure is a comparison: complete pass-through in 2024 Uber and 2026 Lyft,
# incomplete in 2024 Lyft and 2026 Uber. If lambda differs across events, that comparison is
# partly a comparison of dose fidelity. This prints both versions side by side so the sentence
# in the draft can be written with the correction acknowledged rather than discovered later.
cmp_rows = []
for _, r in fid.iterrows():
    h = head.query("event == @r.event and platform == @r.platform").iloc[0]
    # delta-method SE for rho/lambda, treating the two regressions as independent
    # (conservative here: they share the same regressor, so this over-states the variance)
    ratio = r.rho_per_realized_dollar
    se_ratio = abs(ratio) * math.sqrt((h.HC1_se / h.rho) ** 2 + (r.se / r["lambda"]) ** 2)
    cmp_rows.append((r.event, r.platform, h.rho, h.HC1_se, round(h.t_vs_1, 2),
                     ratio, round(se_ratio, 3), round((ratio - 1) / se_ratio, 2)))
cmp = pd.DataFrame(cmp_rows, columns=["event", "platform", "rho_assigned", "se_assigned",
                                      "t_vs_1_assigned", "rho_realized", "se_realized",
                                      "t_vs_1_realized"])
print("\nHeadline per assigned dose (the paper) vs per realized floor change (the correction):")
display(cmp)
save_tab(cmp, "tab6f_headline_fidelity_corrected", latex=True)
print("\nIf the 'realized' column moves a cell across the t = ±1.96 line that the 'assigned'")
print("column places on the other side, that cell's verdict in the abstract depends on which")
print("estimand is intended, and the draft should say which.")
