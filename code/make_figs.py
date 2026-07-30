"""
Generate the paper's figures from the estimates reported by the replication notebook.

Every number below is transcribed from the full-universe run (26 months, 413.0m analysis
trips). Nothing is simulated. Annotated deltas and ratios are the values PRINTED IN THE
PAPER'S TABLES, not recomputed from the rounded series, so figure and table always agree.

Two figures in the paper -- the weekly compliance series and the daily RD around the
August 2025 rule -- need trip-level data and are produced by the notebook itself.

    python make_figs.py        ->  figures/*.pdf and figures/*.png
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

OUT = Path("figures"); OUT.mkdir(exist_ok=True)

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["DejaVu Serif"],
    "mathtext.fontset": "dejavuserif",
    "font.size": 9,
    "axes.labelsize": 9,
    "axes.titlesize": 9.5,
    "legend.fontsize": 8,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.7,
    "xtick.major.width": 0.7,
    "ytick.major.width": 0.7,
    "figure.dpi": 150,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.03,
})
U, L = "#1f4e79", "#a4303f"
GREY, GOLD, GREEN = "#8c8c8c", "#d9a13b", "#2e7d5b"
CELLS = [("2024", "Uber"), ("2024", "Lyft"), ("2026", "Uber"), ("2026", "Lyft")]
LBL = [f"{e}\n{p}" for e, p in CELLS]
COL = [U, L, U, L]
SERIES_STYLE = {("2024", "Uber"): (U, ":"), ("2024", "Lyft"): (L, ":"),
                ("2026", "Uber"): (U, "-"), ("2026", "Lyft"): (L, "-")}


def save(fig, name):
    fig.savefig(OUT / f"{name}.pdf")
    fig.savefig(OUT / f"{name}.png", dpi=200)
    plt.close(fig)
    print("wrote", name)


def figure_legend(fig, ax, ncol=4, y=-0.02):
    """One shared legend below the panels, so it never sits on top of the data."""
    h, l = ax.get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", bbox_to_anchor=(0.5, y),
               ncol=ncol, frameon=False, columnspacing=1.8, handletextpad=0.5)


# ------------------------------------------------- Fig: compliance + sigma collapse
def fig_compliance():
    pre, post = [0.570, 0.272, 0.607, 0.668], [0.596, 0.676, 0.678, 0.811]
    dpp = ["+2.5 pp", "+40.4 pp", "+7.1 pp", "+14.3 pp"]        # Table 3, as printed
    sig_pre, sig_post = [2.67, 1.39, 2.65, 1.97], [1.59, 1.39, 1.80, 1.04]
    ratio = [r"1.68$\times$", r"1.00$\times$", r"1.47$\times$", r"1.90$\times$"]  # Table 4

    fig, (a, b) = plt.subplots(1, 2, figsize=(6.9, 2.9))
    x, w = np.arange(4), 0.36
    a.bar(x - w / 2, pre, w, color=GREY, edgecolor="k", lw=0.5, label="pre-event")
    a.bar(x + w / 2, post, w, color=COL, edgecolor="k", lw=0.5, label="post-event")
    for i, s in enumerate(dpp):
        a.annotate(s, (i, max(pre[i], post[i]) + 0.03), ha="center", fontsize=7.5)
    a.set_xticks(x); a.set_xticklabels(LBL); a.set_ylim(0, 1.02)
    a.set_ylabel("share within \\$0.10 of formula")
    a.set_title("(a) Compliance at the formula")
    a.legend(frameon=False, loc="upper left", fontsize=7.8)

    b.bar(x - w / 2, sig_pre, w, color=GREY, edgecolor="k", lw=0.5)
    b.bar(x + w / 2, sig_post, w, color=COL, edgecolor="k", lw=0.5)
    for i, s in enumerate(ratio):
        b.annotate(s, (i, max(sig_pre[i], sig_post[i]) + 0.10), ha="center", fontsize=7.5)
    b.set_xticks(x); b.set_xticklabels(LBL); b.set_ylim(0, 3.25)
    b.set_ylabel("median cross-cell SD of cushion (\\$)")
    b.set_title("(b) Dispersion of pay above the formula")
    fig.tight_layout()
    save(fig, "fig_compliance_sigma")


# ------------------------------------------------- Fig: HEADLINE
def fig_headline():
    rho = [1.029, 0.890, 0.793, 1.002]
    se = [0.033, 0.042, 0.047, 0.048]
    t = ["+0.88", "-2.61", "-4.39", "+0.04"]

    fig, ax = plt.subplots(figsize=(4.7, 3.1))
    ax.axhspan(0.68, 1.0, color="#c0392b", alpha=0.05, zorder=0)
    ax.axhline(1.0, ls="--", color="k", lw=0.9, zorder=1)
    for i, (r, s) in enumerate(zip(rho, se)):
        ax.errorbar(i, r, yerr=1.96 * s, fmt="o", ms=6.5, capsize=4, lw=1.3,
                    color="k", mfc=COL[i], mec="k", mew=0.8, zorder=3)
        if r >= 1:
            ax.annotate(f"{r:.3f}\n$t={t[i]}$", (i, r + 1.96 * s + 0.012),
                        ha="center", va="bottom", fontsize=7.5)
        else:
            ax.annotate(f"{r:.3f}\n$t={t[i]}$", (i, r - 1.96 * s - 0.012),
                        ha="center", va="top", fontsize=7.5)
    ax.annotate("full pass-through", (1.5, 1.006), fontsize=7.5, style="italic",
                ha="center", va="bottom", color="0.25")
    ax.set_xlim(-0.6, 3.6); ax.set_ylim(0.68, 1.135)
    ax.set_xticks(range(4)); ax.set_xticklabels(LBL)
    ax.set_ylabel(r"$\hat\rho_{\mathrm{slack}}$  (95% CI)")
    ax.set_title("Pass-through to above-floor pay")
    fig.tight_layout()
    save(fig, "fig_headline")


# ------------------------------------------------- Fig: robustness
def fig_robustness():
    cls = [("in-sample", [1.026, 0.892, 0.789, 1.007], "s", GREY),
           ("earlier window", [1.027, 0.900, 0.766, 0.985], "^", GOLD),
           ("out-of-sample", [1.029, 0.890, 0.793, 1.002], "o", GREEN)]
    grids = ["baseline", "1.0 mi\n$\\times$ 5 min", "0.5 mi\n$\\times$ 2 min"]
    grho = {("2024", "Uber"): [1.032, 0.935, 0.926],
            ("2024", "Lyft"): [0.873, 0.742, 0.741],
            ("2026", "Uber"): [0.794, 0.793, 0.733],
            ("2026", "Lyft"): [0.989, 1.038, 1.023]}
    tfin = {("2024", "Uber"): "-4.6", ("2024", "Lyft"): "-9.3",
            ("2026", "Uber"): "-13.1", ("2026", "Lyft"): "+0.9"}

    fig, (a, b) = plt.subplots(1, 2, figsize=(6.9, 3.15))
    x = np.arange(4)
    a.axhline(1.0, ls="--", color="k", lw=0.9)
    for k, (name, vals, mk, fc) in enumerate(cls):
        a.plot(x + (k - 1) * 0.17, vals, mk, ms=5.5, mfc=fc, mec="k", mew=0.7,
               ls="none", label=name)
    a.set_xticks(x); a.set_xticklabels(LBL); a.set_ylim(0.73, 1.075)
    a.set_ylabel(r"$\hat\rho_{\mathrm{slack}}$")
    a.set_title("(a) How the classifier is built")
    a.legend(frameon=False, loc="lower center", fontsize=7.6, ncol=1)

    for key, vals in grho.items():
        c, ls = SERIES_STYLE[key]
        b.plot(range(3), vals, marker="o", ms=4.5, lw=1.4, ls=ls, color=c,
               label=f"{key[0]} {key[1]}")
        b.annotate(f"$t={tfin[key]}$", (2.10, vals[-1]), fontsize=7,
                   va="center", ha="left", color=c)
    b.axhline(1.0, ls="--", color="k", lw=0.9)
    b.set_xticks(range(3)); b.set_xticklabels(grids, fontsize=7.8)
    b.set_xlim(-0.18, 2.95); b.set_ylim(0.70, 1.075)
    b.set_ylabel(r"$\hat\rho_{\mathrm{slack}}$")
    b.set_title("(b) Refining the cell grid")
    fig.tight_layout(rect=[0, 0.09, 1, 1])
    figure_legend(fig, b, ncol=4, y=0.005)
    save(fig, "fig_robustness")


# ------------------------------------------------- Fig: calibration (methods)
def fig_calibration():
    ins = {("2024", "Uber"): [np.nan, 0.228, 0.260],
           ("2024", "Lyft"): [-0.123, -0.076, -0.055],
           ("2026", "Uber"): [0.013, 0.099, 0.138],
           ("2026", "Lyft"): [0.000, 0.187, 0.161]}
    oos = {("2024", "Uber"): [np.nan, -0.088, -0.157],
           ("2024", "Lyft"): [-0.125, -0.153, -0.191],
           ("2026", "Uber"): [0.004, -0.021, -0.069],
           ("2026", "Lyft"): [0.002, -0.006, -0.119]}
    grids = ["baseline", "1.0$\\times$5", "0.5$\\times$2"]

    fig, (a, b) = plt.subplots(1, 2, figsize=(6.9, 3.15), sharey=True)
    for ax, d, ttl in ((a, ins, "(a) Classified in sample"),
                       (b, oos, "(b) Classified out of sample")):
        ax.axhspan(-0.03, 0.03, color=GREEN, alpha=0.10, zorder=0)
        ax.axhline(0, ls="--", color="k", lw=0.9, zorder=1)
        for key, vals in d.items():
            c, ls = SERIES_STYLE[key]
            ax.plot(range(3), vals, marker="o", ms=4.5, lw=1.4, ls=ls, color=c,
                    label=f"{key[0]} {key[1]}", zorder=3)
        ax.set_xticks(range(3)); ax.set_xticklabels(grids, fontsize=8.2)
        ax.set_xlim(-0.2, 2.2); ax.set_title(ttl)
    a.set_ylim(-0.245, 0.315)
    a.set_ylabel(r"$\hat\rho_{\mathrm{bound}}-1$   (true value 0)")
    a.annotate("bias grows as the\nclassifier gets noisier",
               xy=(1.75, 0.20), xytext=(0.45, 0.283), fontsize=7.2, style="italic",
               color="0.3", ha="left", va="top",
               arrowprops=dict(arrowstyle="->", lw=0.6, color="0.45",
                               connectionstyle="arc3,rad=-0.15"))
    b.annotate("the fix", xy=(1.0, 0.0), xytext=(1.15, 0.19), fontsize=7.6,
               style="italic", color=GREEN, ha="center",
               arrowprops=dict(arrowstyle="->", lw=0.7, color=GREEN))
    fig.tight_layout(rect=[0, 0.09, 1, 1])
    figure_legend(fig, a, ncol=4, y=0.005)
    save(fig, "fig_calibration")


# ------------------------------------------------- Fig: fidelity + pooled grid
def fig_fidelity():
    lam, lse = [1.101, 1.091, 1.013, 0.997], [0.018, 0.021, 0.019, 0.023]
    lt = ["+5.54", "+4.29", "+0.68", "-0.15"]
    grids5 = ["baseline", "2.0$\\times$10", "1.0$\\times$5", "0.5$\\times$2", "0.25$\\times$1"]
    pooled = {("2024", "Uber"): [1.026, 0.977, 0.935, 0.925, 0.926],
              ("2024", "Lyft"): [0.877, 0.812, 0.773, 0.769, 0.763],
              ("2026", "Uber"): [0.780, 0.806, 0.788, 0.754, 0.729],
              ("2026", "Lyft"): [0.978, 1.017, 1.008, 0.988, 0.992]}

    fig, (a, b) = plt.subplots(1, 2, figsize=(6.9, 3.15))
    a.axhline(1.0, ls="--", color="k", lw=0.9)
    for i, (r, s) in enumerate(zip(lam, lse)):
        a.errorbar(i, r, yerr=1.96 * s, fmt="o", ms=6, capsize=4, lw=1.2,
                   color="k", mfc=COL[i], mec="k", mew=0.8)
        a.annotate(f"$t={lt[i]}$", (i, r - 1.96 * s - 0.006), ha="center",
                   va="top", fontsize=7.5)
    a.set_xticks(range(4)); a.set_xticklabels(LBL); a.set_ylim(0.938, 1.152)
    a.set_ylabel(r"$\lambda$: realized floor rise per \$1 of dose")
    a.set_title("(a) Is the assigned dose faithful?")
    a.annotate("faithful", (3.05, 1.002), fontsize=7.5, style="italic",
               color="0.3", ha="center", va="bottom")

    b.axhline(1.0, ls="--", color="k", lw=0.9)
    for key, vals in pooled.items():
        c, ls = SERIES_STYLE[key]
        b.plot(range(5), vals, marker="o", ms=4, lw=1.3, ls=ls, color=c,
               label=f"{key[0]} {key[1]}")
    b.set_xticks(range(5)); b.set_xticklabels(grids5, fontsize=7.2, rotation=25)
    b.set_ylim(0.705, 1.06); b.set_ylabel(r"pooled $\hat\rho$")
    b.set_title("(b) Pooled estimate, coverage held fixed")
    fig.tight_layout(rect=[0, 0.10, 1, 1])
    figure_legend(fig, b, ncol=4, y=0.005)
    save(fig, "fig_fidelity")


# ------------------------------------------------- Fig: absorption geometry
def fig_absorption():
    gam, gse = [-0.089, 0.050, -0.232, 0.100], [0.059, 0.130, 0.061, 0.062]
    dprop = [0.038, 0.105, 0.122, 0.009]
    total = [0.322, 0.033, 0.290, 0.510]
    share = ["8%", "21%", "23%", "2%"]

    fig, (a, b) = plt.subplots(1, 2, figsize=(6.9, 3.0))
    a.axhline(0, ls="--", color="k", lw=0.9)
    for i, (g, s) in enumerate(zip(gam, gse)):
        a.errorbar(i, g, yerr=1.96 * s, fmt="o", ms=6, capsize=4, lw=1.2,
                   color="k", mfc=COL[i], mec="k", mew=0.8)
    a.annotate("$\\gamma=-0.232$, $t=-3.8$", xy=(2, -0.232 - 1.96 * 0.061),
               xytext=(2.35, -0.40), fontsize=7.5, color=U, ha="center", va="bottom",
               arrowprops=dict(arrowstyle="->", lw=0.6, color=U))
    a.set_xticks(range(4)); a.set_xticklabels(LBL); a.set_ylim(-0.46, 0.28)
    a.set_ylabel(r"$\gamma$ on dose $\times$ pre-event cushion")
    a.set_title("(a) Absorption scales with the cushion")

    x, w = np.arange(4), 0.36
    b.bar(x - w / 2, dprop, w, color=COL, edgecolor="k", lw=0.5,
          label="part that scales with the dose")
    b.bar(x + w / 2, total, w, color="white", edgecolor="k", lw=0.6, hatch="////",
          label="total decline")
    for i in range(4):
        b.annotate(share[i], (i - w / 2, dprop[i] + 0.011), ha="center", fontsize=7.5)
    b.set_xticks(x); b.set_xticklabels(LBL); b.set_ylim(0, 0.66)
    b.set_ylabel("mean cushion decline (\\$/trip)")
    b.set_title("(b) How much of the raise came from cushion")
    b.legend(frameon=False, loc="upper center", fontsize=7.4)
    fig.tight_layout()
    save(fig, "fig_absorption")


# ------------------------------------------------- Fig: placebos + waterfall
def fig_placebo_waterfall():
    plc, pse = [-0.032, 0.047, -0.069, 0.004], [0.035, 0.039, 0.077, 0.115]
    fare = [-0.273, -1.255, 0.502, 2.248]
    take = [-0.241, -1.302, 0.571, 2.244]

    fig, (a, b) = plt.subplots(1, 2, figsize=(6.9, 3.05))
    x = np.arange(4)
    a.axhline(0, ls="--", color="k", lw=0.9)
    a.errorbar(x - 0.20, plc, yerr=1.96 * np.array(pse), fmt="o", ms=5.5, capsize=3,
               lw=1.1, color="k", mfc=GREEN, mec="k", mew=0.7,
               label=r"$\Delta$driver pay (passes)")
    a.plot(x + 0.02, fare, "^", ms=5.5, mfc=GOLD, mec="k", mew=0.7,
           label=r"$\Delta$fare (fails)")
    a.plot(x + 0.22, take, "v", ms=5.5, mfc=GREY, mec="k", mew=0.7,
           label=r"$\Delta$take (fails)")
    a.set_xticks(x); a.set_xticklabels(LBL); a.set_ylim(-1.85, 3.05)
    a.set_ylabel("placebo coefficient (true value 0)")
    a.set_title("(a) Placebo: formula held fixed")
    a.legend(frameon=False, loc="upper left", fontsize=7.4)

    outs = ["fare", "pay", "take", "tips", r"$\log q$"]
    vals = {("2024", "Uber"): [1.897, 1.026, 0.871, 0.109, 0.042],
            ("2024", "Lyft"): [0.234, 0.877, -0.643, -0.000, 0.159],
            ("2026", "Uber"): [1.073, 0.780, 0.293, 0.003, 0.032],
            ("2026", "Lyft"): [1.920, 0.978, 0.942, 0.033, 0.081]}
    xx, w2 = np.arange(5), 0.2
    for k, (key, v) in enumerate(vals.items()):
        c = U if key[1] == "Uber" else L
        b.bar(xx + (k - 1.5) * w2, v, w2, color=c, edgecolor="k", lw=0.4,
              alpha=1.0 if key[0] == "2026" else 0.42, label=f"{key[0]} {key[1]}")
    b.axhline(0, color="k", lw=0.8); b.axhline(1, ls="--", color="k", lw=0.8)
    b.set_xticks(xx); b.set_xticklabels(outs)
    b.set_ylim(-0.95, 2.45)
    b.set_ylabel("coefficient on the dose")
    b.set_title("(b) Incidence waterfall (descriptive)")
    b.legend(frameon=False, fontsize=7.2, ncol=2, loc="upper center")
    fig.tight_layout()
    save(fig, "fig_placebo_waterfall")


if __name__ == "__main__":
    for f in (fig_compliance, fig_headline, fig_robustness, fig_calibration,
              fig_fidelity, fig_absorption, fig_placebo_waterfall):
        f()
    print("\nall figures written to", OUT.resolve())
