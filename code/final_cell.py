# %%
# ============================================================================
# FINAL SPECIFICATION — paste as one cell. This is what goes in the paper.
#
# The literature name for the bug: ENDOGENOUS STRATIFICATION (Abadie, Chingos and West,
# "Endogenous Stratification in Randomized Experiments," REStat 100(4), 2018). Sorting units
# into groups using an index estimated from the outcome biases the group-specific estimates;
# their fix is leave-one-out or repeated-split-sample estimation. Adjacent framings a referee
# may expect: regression to the mean under selection on a noisy pre-period outcome
# (Chay, McEwan and Urquiola 2005 AER; Daw and Hatfield 2018 HSR), the Ashenfelter dip
# (Ashenfelter 1978; Ashenfelter and Card 1985), and winner's-curse selective inference
# (Andrews, Kitagawa and McCloskey 2024 QJE), where sample splitting is a recognised cure.
#
# TWO CHANGES, AND ONLY TWO. Everything else in the paper stays as it is.
#
#   1. Stop estimating the bound-cell coefficient. It is 1 by accounting: where pay equals the
#      formula, Delta-pay equals Delta-floor. Estimating a known constant bought nothing and
#      imported the bias (it came back as high as 1.26, t = 13). The headline test becomes
#      slack-cell pass-through against 1, which is what the paper actually claims anyway.
#
#   2. Classify bound/slack out of sample, averaged over repeated random splits (the RSS
#      estimator of Abadie-Chingos-West). Split-sample classification has a long applied
#      pedigree — Angrist and Krueger (1995 JBES) split-sample IV, and the cross-fitting of
#      Chernozhukov et al. (2018) — so this reads as routine, not as machinery.
#
# Deliberately NOT added, because they are over-engineering here: empirical-Bayes shrinkage of
# the classifier, instrumenting the classifier, and formal bounds. The two changes above
# already remove the bias, as the diagnostics showed.
#
# Robustness rows: classification on an EARLIER, non-adjacent window (November-December of the
# preceding year), which is the minimum-wage literature's standard device for measuring "bite"
# from a pre-determined period rather than a realised outcome (Card 1992 fraction-affected;
# Harasztosi and Lindner 2019 AER pre-reform fraction affected).
#
# Runtime: a few minutes at the full universe. No re-download.
# ============================================================================

_ensure_con()

RSS_B          = 10        # number of random splits (Abadie-Chingos-West repeated split sample)
CLASS_MIN_N    = max(50, MIN_CELL_N // 2)     # support required in each half
PREFERRED_THR  = SLACK_THRESH                 # $0.50, as in the draft

PRE_COLS = ["platform", "miles_bin", "min_bin", "boro_pair", "how", "n", "miles", "minutes",
            "driver_pay", "fare", "take", "tips", "cushion", "at_formula"]

def pull_halves(e, seed):
    """One query returning cell means separately for each hash-half of the pre window."""
    return con.execute(f"""
      SELECT platform, miles_bin, min_bin, boro_pair, how,
             (hash(pickup_ts, pu_zone, do_zone, driver_pay, {seed}) % 2) AS part,
             COUNT(*) AS n, AVG(miles) AS miles, AVG(minutes) AS minutes,
             AVG(driver_pay) AS driver_pay, AVG(fare) AS fare, AVG(take) AS take,
             AVG(tips) AS tips, AVG(excess_pay) AS cushion,
             AVG(CASE WHEN ABS(excess_pay) <= 0.10 THEN 1.0 ELSE 0 END) AS at_formula
      FROM trips WHERE boro_pair IS NOT NULL AND ({win_sql(e, 'pre')})
      GROUP BY 1,2,3,4,5,6""").df()

def slack_fit(cc, key, thr):
    """Slack-cell pass-through, tested against the accounting benchmark of 1."""
    sub = cc[cc[key] > thr]
    if len(sub) < 12 or float(sub.dose_total.std()) < 1e-6:
        return None
    r = fit_cov(sub.d_driver_pay, sub[["dose_total"]], sub.w, cov="HC1")
    b, se = float(r.params["dose_total"]), float(r.bse["dose_total"])
    return b, se, len(sub), float(sub.w.sum())

# --- assemble the pieces once ------------------------------------------------
POST, PREFULL, EARLIER, HALVES = {}, {}, {}, {}
for e in EVENTS:
    POST[e]    = cell_pull(win_sql(e, "post"))
    PREFULL[e] = cell_pull(win_sql(e, "pre"))
    EARLIER[e] = cell_pull(f"date BETWEEN DATE '{int(e)-1}-11-01' AND DATE '{int(e)-1}-12-31'")
    HALVES[e]  = [pull_halves(e, s) for s in range(RSS_B)]
    print(f"  event {e}: pulled post, pre, earlier-window, and {RSS_B} random splits")

def cells_with_classifier(e, mode, seed=0, min_n=None):
    """Return event cells with a `cush_class` column built the requested way."""
    min_n = min_n or MIN_CELL_N
    if mode == "in-sample":
        cc = build_cells(PREFULL[e], POST[e], e, min_n=min_n)
        cc["cush_class"] = cc.cushion_pre
        return cc
    if mode == "earlier-window":
        cc = build_cells(PREFULL[e], POST[e], e, min_n=min_n)
        cls = (EARLIER[e][CELL_KEYS + ["n", "cushion"]]
               .rename(columns={"n": "n_class", "cushion": "cush_class"}))
        cc = cc.merge(cls, on=CELL_KEYS, how="inner")
        return cc[cc.n_class >= CLASS_MIN_N]
    # out-of-sample: classify on one half, estimate on the other
    d = HALVES[e][seed % RSS_B]
    p_est, p_cls = (seed % 2), 1 - (seed % 2)
    pre = d[d.part == p_est][PRE_COLS].reset_index(drop=True)
    cls = (d[d.part == p_cls][CELL_KEYS + ["n", "cushion"]]
           .rename(columns={"n": "n_class", "cushion": "cush_class"}).reset_index(drop=True))
    cc = build_cells(pre, POST[e], e, min_n=max(1, min_n // 2))
    cc = cc[cc.n_post >= min_n]                       # post window is never split
    cc = cc.merge(cls, on=CELL_KEYS, how="inner")
    return cc[cc.n_class >= CLASS_MIN_N]

# --- the headline: slack-cell pass-through, RSS-averaged ---------------------
# Point estimates and variances are combined across splits with Rubin's rules: the total
# variance is the mean within-split variance plus (1 + 1/B) times the between-split variance,
# so the extra noise the splitting introduces is carried into the standard error rather than
# ignored. (Chernozhukov et al. 2018 use a median-based combination; both are reported.)
head_rows = []
for e in EVENTS:
    for plat in PLATFORMS:
        ests = []
        for b in range(RSS_B):
            cc = cells_with_classifier(e, "out-of-sample", seed=b)
            out = slack_fit(cc[cc.platform == plat], "cush_class", PREFERRED_THR)
            if out: ests.append(out)
        if not ests: continue
        bs   = np.array([x[0] for x in ests]); ses = np.array([x[1] for x in ests])
        nc   = int(np.median([x[2] for x in ests])); tr = float(np.median([x[3] for x in ests]))
        theta = float(bs.mean())
        within, between = float((ses ** 2).mean()), float(bs.var(ddof=1)) if len(bs) > 1 else 0.0
        se_tot = math.sqrt(within + (1 + 1 / len(bs)) * between)
        med_se = float(np.sqrt(np.median(ses ** 2 + (bs - np.median(bs)) ** 2)))
        t = (theta - 1) / se_tot
        head_rows.append((e, plat, nc, round(tr / 1e6, 1), round(theta, 3), round(se_tot, 3),
                          round(med_se, 3), round(theta - 1.96 * se_tot, 3),
                          round(theta + 1.96 * se_tot, 3), round(t, 2),
                          round(2 * (1 - stats.norm.cdf(abs(t))), 4), round(float(bs.std()), 3)))

final = pd.DataFrame(head_rows, columns=[
    "event", "platform", "slack_cells", "trips_m", "rho_slack", "se_rubin", "se_dml_median",
    "ci_lo", "ci_hi", "t_vs_1", "p_vs_1", "sd_across_splits"])
print("\n" + "=" * 92)
print("HEADLINE — slack-cell pass-through vs the accounting benchmark of 1".center(92))
print(f"out-of-sample classification, {RSS_B} repeated splits (Abadie, Chingos and West 2018)".center(92))
print("=" * 92)
display(final)
save_tab(final, "tabF1_headline_slack_vs_benchmark", latex=True)
record("final_headline", final.to_dict(orient="records"))

# %%
# --- robustness: the three classifiers side by side -------------------------
rob_rows = []
for e in EVENTS:
    for plat in PLATFORMS:
        for mode in ("in-sample", "earlier-window", "out-of-sample"):
            if mode == "out-of-sample":
                r = final[(final.event == e) & (final.platform == plat)]
                if len(r):
                    rr = r.iloc[0]
                    rob_rows.append((e, plat, "out-of-sample (RSS)", int(rr.slack_cells),
                                     float(rr.rho_slack), float(rr.se_rubin), float(rr.t_vs_1)))
                continue
            cc = cells_with_classifier(e, mode)
            out = slack_fit(cc[cc.platform == plat], "cush_class", PREFERRED_THR)
            if out:
                b, se, n, _ = out
                rob_rows.append((e, plat, mode, n, round(b, 3), round(se, 3), round((b - 1) / se, 2)))
rob = pd.DataFrame(rob_rows, columns=["event", "platform", "classifier", "slack_cells",
                                      "rho_slack", "se", "t_vs_1"])
print("\nRobustness — how the bound/slack classifier is built:")
display(rob.pivot_table(index=["event", "platform"], columns="classifier",
                        values=["rho_slack", "t_vs_1"], sort=False).round(3))
save_tab(rob, "tabF2_classifier_robustness", latex=True)
print("\nin-sample classification is the draft's specification and is the one contaminated by")
print("endogenous stratification; the other two are the fix, built two different ways.")

# %%
# --- specification curve (Simonsohn, Simmons and Nelson 2020) ---------------
# Every defensible combination of classifier, cushion threshold and support requirement.
# The claim is not that any single number is right; it is that the shortfall below one is
# there across the whole curve.
spec_rows = []
for e in EVENTS:
    for plat in PLATFORMS:
        for mode in ("in-sample", "earlier-window", "out-of-sample"):
            for thr in SLACK_GRID:
                for mn in (MIN_CELL_N // 2, MIN_CELL_N, MIN_CELL_N * 2):
                    cc = cells_with_classifier(e, mode, seed=0, min_n=mn)
                    out = slack_fit(cc[cc.platform == plat], "cush_class", thr)
                    if not out: continue
                    b, se, n, _ = out
                    spec_rows.append((e, plat, mode, thr, mn, n, round(b, 3), round(se, 3),
                                      round((b - 1) / se, 2)))
spec = pd.DataFrame(spec_rows, columns=["event", "platform", "classifier", "threshold",
                                        "min_cell_n", "cells", "rho_slack", "se", "t_vs_1"])
save_tab(spec, "tabF3_specification_curve", latex=False)

fig, axes = plt.subplots(2, 2, figsize=(13, 8), sharey=True)
for ax, (e, plat) in zip(axes.ravel(), [(e, p) for e in EVENTS for p in PLATFORMS]):
    s = spec[(spec.event == e) & (spec.platform == plat)].sort_values("rho_slack").reset_index(drop=True)
    if not len(s): continue
    colours = {"in-sample": "0.6", "earlier-window": "C1", "out-of-sample": "C2"}
    for mode, col in colours.items():
        m = s[s.classifier == mode]
        ax.errorbar(m.index, m.rho_slack, yerr=1.96 * m.se, fmt="o", ms=4, lw=0.8,
                    capsize=2, color=col, label=mode, alpha=0.85)
    ax.axhline(1, ls="--", color="k", alpha=0.8)
    ax.axhspan(0, 1, color="tab:red", alpha=0.04)
    ax.set_title(f"{e} {plat}   ({len(s)} specifications)")
    ax.set_xlabel("specification, ordered by estimate"); ax.grid(alpha=0.25)
    n_below = int((s.rho_slack + 1.96 * s.se < 1).sum())
    ax.text(0.02, 0.04, f"{n_below}/{len(s)} significantly below 1",
            transform=ax.transAxes, fontsize=9)
axes[0, 0].set_ylabel(r"slack-cell $\hat\rho$"); axes[1, 0].set_ylabel(r"slack-cell $\hat\rho$")
axes[0, 0].legend(fontsize=8, loc="upper left")
fig.suptitle("Specification curve: slack-cell pass-through against full pass-through")
fig.tight_layout(); save_fig(fig, "figF1_specification_curve")

# %%
# --- text for the paper ------------------------------------------------------
print("\n" + "=" * 92); print("DRAFT TEXT".center(92)); print("=" * 92)
for _, r in final.iterrows():
    verdict = ("below full pass-through" if r.t_vs_1 < -1.96 else
               "above full pass-through" if r.t_vs_1 > 1.96 else
               "not distinguishable from full pass-through")
    print(f"\n{r.event} {r.platform}: rho_slack = {r.rho_slack:.3f} (SE {r.se_rubin:.3f}), "
          f"CI [{r.ci_lo:.3f}, {r.ci_hi:.3f}], t vs 1 = {r.t_vs_1:+.2f} -> {verdict}")
    print(f"    {r.slack_cells} slack cells, {r.trips_m:.1f} m trips, "
          f"sd across the {RSS_B} splits = {r.sd_across_splits:.3f}")
for e in EVENTS:
    for plat in PLATFORMS:
        s = spec[(spec.event == e) & (spec.platform == plat)]
        if not len(s): continue
        print(f"\n{e} {plat} specification curve: rho_slack in "
              f"[{s.rho_slack.min():.3f}, {s.rho_slack.max():.3f}] across {len(s)} specifications; "
              f"{int((s.rho_slack + 1.96*s.se < 1).sum())} significantly below 1.")

print("""
Suggested methods paragraph
---------------------------
Cells are split by pre-event cushion into those where pay already sat at the floor and those
where it sat above it. Classifying on the same trips used to estimate the response would sort
cells on a noisy estimate of a component of the outcome, and the resulting regression to the
mean is dose-proportional, so it loads onto the slope: this is endogenous stratification in the
sense of Abadie, Chingos and West (2018), and in our data it pushes the coefficient on cells at
the floor as high as 1.26 against a value that accounting fixes at exactly one. We therefore
classify on one random half of the pre-window and estimate on the disjoint half, averaging over
ten random splits and combining the split-specific estimates by Rubin's rules; classification on
an earlier, non-adjacent window gives the same answer. We report the pass-through on above-floor
cells against the benchmark of one rather than against an estimated coefficient for cells at the
floor, since the latter is known a priori and estimating it only reintroduces the selection.
""")
