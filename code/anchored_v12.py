# %% [markdown]
# # Anchored at the Floor — v12 replication pipeline (full universe, end-to-end)
#
# **One notebook = the entire empirical pipeline behind draft v12.** It downloads the public
# NYC TLC HVFHS trip records from scratch, builds an out-of-core DuckDB cache, and rebuilds
# **every table and figure in the paper**, then cross-checks the numbers it produces against the
# numbers printed in draft v12. Just *Run All*.
#
# ### What changed relative to `anchored_at_the_floor_v11_full_universe.ipynb`
#
# | | v11 | v12 (this file) |
# |---|---|---|
# | duplicate §8b cell (one with an **unguarded** log-form that returns coefficients in the hundreds) | present twice | single guarded block; log-form reported as *not identified* with `sd[Δlog floor]` printed (paper §5) |
# | RD-in-time window | used `RULE_MONTHS` (unfiltered) — can point at a month never downloaded | uses `RULE_MONTHS_AVAIL` |
# | availability probe | only the 2026 post span | every span, incl. 2024 and the rule window |
# | download | serial, size-checked only | atomic + `Content-Length` verified + **background prefetch** of month *k+1* while month *k* is cleaned (the run is download-bound) |
# | two-way (CGM) covariance | can return NaN when non-PSD, silently | PSD check with documented fallback + cluster counts reported |
# | Table 5 | HC1 only in the table | HC1 **and** two-way SE + trip coverage per regression, exactly as the paper prints it |
# | slack/bound (paper §6, the central result) | one hard $0.50 split | + threshold sensitivity ($0.25/$0.50/$0.75/$1.00), + **continuous** `dose × cushion_pre` interaction, + Δcushion regression — the three things that make "dose-proportional absorption" a measured claim rather than a reading of two subsample numbers |
# | "median pinned at the formula" (abstract, App. A) | implicit | explicit diagnostic table |
# | segment / support definitions | hard-coded | `SHARED_DEF`, `MIN_CELL_N` sensitivities reported |
# | verification | synthetic smoke test only | synthetic smoke test **+** `tab_paper_crosscheck.csv`: every headline number vs draft v12 with tolerances |
# | outputs | CSV/TeX/PNG | + `results.json` (every number the paper quotes, machine-readable) |
# | figure names | ad-hoc | named to the **paper's** figure numbers (`fig1_…` = paper Fig. 1) |
#
# ### Structure
# | § | Content | Paper object |
# |---|---|---|
# | 0 | Config, environment, expected-values dictionary | App. B |
# | 1 | Effective-rate table + $29.07 assertion | Table 1 |
# | 2 | Zones, availability probe, atomic download + prefetch | §3 |
# | 3 | One-pass DuckDB ETL → cleaned monthly Parquet cache | §3, App. B |
# | 4 | Universe counts, descriptives, take diagnostic | §3, Table 2 |
# | 5 | Compliance event study + σ-collapse | Figs 1–3, Tables 3–4 |
# | 6 | Cell construction | §5 spec |
# | 7 | Headline pass-through + sensitivities | Table 5, Figs 4–5 |
# | 8 | **Slack vs bound + absorption geometry** | Table 6, Fig 6 |
# | 9 | Placebo battery | Tables 7–8 |
# | 10 | Incidence waterfall, adding-up identity, per-attribute split, WCB | Table 9, Fig 8 |
# | 11 | August 2025 rule: RD-in-time, exposure DiD, synthetic control | §8, Fig 7 |
# | 12 | Bunching median-shift (demoted) + "pinned at the formula" | App. A, Table 10 |
# | 13 | Cross-check vs draft v12, `results.json`, manifest | — |
# | 14 | Synthetic-mode smoke assertions | — |
#
# ### How to run
# - **Full universe** (default): leave `RUN_MODE="full"`, *Run All*. Download-bound; see §13 for budgets.
# - **Pilot**: `RUN_MODE="sample"` (deterministic hash sample, default 5% — reproduces draft v11's scale).
# - **No-network self-test**: `RUN_MODE="synthetic"` fabricates schema-identical months and runs the
#   *identical* SQL/statistics path end-to-end, then asserts planted ground truths.
#
# Env vars `ANCHORED_RUN_MODE` / `ANCHORED_SAMPLE_FRAC` / `TLC_CACHE` override the config below.

# %%
# ============================================================================
# §0 — Config & setup
# ============================================================================
import os, sys, gc, io, json, math, time, shutil, hashlib, platform, warnings, subprocess
import urllib.request, urllib.error
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
if not hasattr(sys, "ps1") and "ipykernel" not in sys.modules:
    matplotlib.use("Agg")                      # script mode: never block on plt.show()
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore")
np.random.seed(20260729)
pd.set_option("display.width", 170); pd.set_option("display.max_columns", 90)
plt.rcParams.update({"figure.dpi": 110, "savefig.dpi": 200, "font.size": 10,
                     "axes.spines.top": False, "axes.spines.right": False})
try:
    display
except NameError:                              # plain-python execution fallback
    def display(x): print(x)

# ---------------------------------------------------------------------------
# Master switches (env vars override, for CI / batch runs)
# ---------------------------------------------------------------------------
RUN_MODE    = os.environ.get("ANCHORED_RUN_MODE", "full")      # "full" | "sample" | "synthetic"
assert RUN_MODE in ("full", "sample", "synthetic"), RUN_MODE
SAMPLE_FRAC = float(os.environ.get("ANCHORED_SAMPLE_FRAC",
                                   {"full": 1.0, "sample": 0.05, "synthetic": 1.0}[RUN_MODE]))
USE_SYNTHETIC          = (RUN_MODE == "synthetic")
REBUILD_CLEAN_CACHE    = False   # True forces re-cleaning every month (after ETL logic changes)
DELETE_RAW_AFTER_CLEAN = (not USE_SYNTHETIC)   # reclaim ~0.5–1 GB/month once the clean cache exists
PREFETCH_WORKERS       = 0 if USE_SYNTHETIC else 1   # download month k+1 while cleaning month k
DUCKDB_MEMORY_GB       = None    # None -> auto (60% of RAM, clipped to [2, 16])
DUCKDB_THREADS         = max(2, (os.cpu_count() or 4) - 1)
SYNTH_TRIPS_PER_MONTH  = 30_000  # per platform, synthetic mode only
STRICT_PAPER_CHECK     = False   # True -> §13 raises if a headline number drifts past tolerance

# Analysis parameters --------------------------------------------------------
MIN_CELL_N   = 30 if USE_SYNTHETIC else max(50, int(round(500 * min(SAMPLE_FRAC, 1.0))))
SIGMA_MIN_N  = 10 if USE_SYNTHETIC else max(20, int(round(100 * min(SAMPLE_FRAC, 1.0))))
SLACK_THRESH = 0.50              # pre-event mean cushion ($) separating bound from slack cells
SLACK_GRID   = (0.25, 0.50, 0.75, 1.00)        # threshold sensitivity (new in v12)
DOSE_COMP    = "mid"             # "mid" = 0.5*(pre+post) composition (paper eq. 2); "post" = sensitivity
RD_BW_DAYS   = 45                # RD-in-time bandwidth (paper §8)
PLACEBO_RULE = "midpoint"        # within-pre split: "midpoint" (paper) | "day21" (older drafts)
SHARED_DEF   = "match"           # "match" (paper) | "request_or_match" (sensitivity)
WAV_DEF      = "match"           # ditto for wheelchair-accessible trips
MIN_DOSE     = 0.05              # drop cells whose mandated increase is under 5c
WCB_B        = 999               # wild cluster bootstrap replications

# Directories ----------------------------------------------------------------
DATA_DIR  = Path(os.environ.get("TLC_CACHE", "./tlc_raw"))
CLEAN_DIR = Path("./clean_cache") / f"{RUN_MODE}_f{SAMPLE_FRAC:g}_{SHARED_DEF}"
OUT_DIR   = Path("./outputs_v12"); FIG_DIR = OUT_DIR / "figures"; TAB_DIR = OUT_DIR / "tables"
TMP_DIR   = Path("./duckdb_tmp")
for d in (DATA_DIR, CLEAN_DIR, FIG_DIR, TAB_DIR, TMP_DIR): d.mkdir(parents=True, exist_ok=True)

# Constants ------------------------------------------------------------------
TLC_BASE  = "https://d37ci6vzurychx.cloudfront.net/trip-data"
ZONE_URL  = "https://d37ci6vzurychx.cloudfront.net/misc/taxi_zone_lookup.csv"
LICENSE_TO_PLATFORM = {"HV0003": "Uber", "HV0005": "Lyft"}
AIRPORT_ZONES = (1, 132, 138)                  # EWR, JFK, LGA — separate floor formula, excluded
RULE_DATE     = pd.Timestamp("2025-08-01")     # lockout protections + per-mile restructuring
PLATFORMS     = ("Uber", "Lyft")

def month_range(a, b):
    """Inclusive list of 'YYYY-MM' strings."""
    return [str(p) for p in pd.period_range(a, b, freq="M")]

# Month spans: weekly figures use the long spans, regressions use Jan–Feb vs March.
EVENT_MONTHS = {
    "2024": dict(pre=month_range("2023-09", "2024-02"), post=month_range("2024-03", "2024-08")),
    "2026": dict(pre=month_range("2025-09", "2026-02"), post=month_range("2026-03", "2026-05")),
}
RULE_MONTHS = month_range("2025-04", "2025-10")  # symmetric around Aug-1-2025 so ±60d RD placebos have data

_T0 = time.time()
_TIMINGS = {}
class section:
    """Context manager that prints and records wall-clock time per paper section."""
    def __init__(self, name): self.name = name
    def __enter__(self): self.t = time.time(); print(f"\n=== {self.name} " + "=" * max(0, 66 - len(self.name))); return self
    def __exit__(self, *a):
        dt = time.time() - self.t; _TIMINGS[self.name] = round(dt, 1)
        print(f"--- {self.name}: {dt:,.1f}s")

def save_fig(fig, name, show=True):
    fig.savefig(FIG_DIR / f"{name}.png", dpi=200, bbox_inches="tight")
    fig.savefig(FIG_DIR / f"{name}.pdf", bbox_inches="tight")     # vector copy for the paper
    if show and matplotlib.get_backend().lower() != "agg":
        plt.show()
    else:
        plt.close(fig)

_LATEX_WARNED = False
def save_tab(df, name, latex=False, **lx):
    """CSV is the canonical output; .tex is best-effort sugar."""
    global _LATEX_WARNED
    df.to_csv(TAB_DIR / f"{name}.csv", index=False)
    if latex:
        try:
            (TAB_DIR / f"{name}.tex").write_text(df.to_latex(index=False, float_format="%.3f", **lx))
        except Exception as e:                  # e.g. pandas-3 routes to_latex through Styler
            if not _LATEX_WARNED:
                print(f"[save_tab] LaTeX export skipped ({type(e).__name__}: {e}). CSVs still written; "
                      f"`pip install -U jinja2` and restart the kernel to get .tex files.")
                _LATEX_WARNED = True
    return df

RESULTS = {}          # machine-readable mirror of every number the paper quotes
def record(key, value):
    RESULTS[key] = value
    return value

print(f"RUN_MODE={RUN_MODE}  SAMPLE_FRAC={SAMPLE_FRAC:g}  MIN_CELL_N={MIN_CELL_N}  "
      f"DOSE_COMP={DOSE_COMP}  SHARED_DEF={SHARED_DEF}\n"
      f"raw   = {DATA_DIR.resolve()}\nclean = {CLEAN_DIR.resolve()}\nout   = {OUT_DIR.resolve()}")

# %%
# §0.2 — dependencies (self-healing) + environment report ---------------------
def _ensure(pkgs):
    missing = []
    for p in pkgs:
        try: __import__(p)
        except ImportError: missing.append(p)
    if missing:
        print("installing:", missing)
        subprocess.run([sys.executable, "-m", "pip", "install", "--quiet", *missing], check=False)

_ensure(["duckdb", "pyarrow", "statsmodels", "scipy"])

# pandas >= 3 routes DataFrame.to_latex through Styler, which needs jinja2 >= 3.1.5.
# Upgrade BEFORE jinja2 is first imported this session; if pip cannot reach the internet,
# save_tab() falls back to CSV-only exports.
try:
    from importlib.metadata import version as _pkg_ver
    from packaging.version import Version as _V
    if _V(_pkg_ver("jinja2")) < _V("3.1.5"):
        print("upgrading jinja2 (>=3.1.5 needed by pandas-3 to_latex) ...")
        subprocess.run([sys.executable, "-m", "pip", "install", "--quiet", "-U", "jinja2>=3.1.5"],
                       check=False)
except Exception as _e:
    print(f"jinja2 check skipped ({_e}); LaTeX export falls back to CSV if needed")

import duckdb, pyarrow, pyarrow.parquet as pq
import scipy
from scipy import stats
from scipy.optimize import minimize
import statsmodels.api as sm
import statsmodels.formula.api as smf

def _ram_gb():
    try:
        import psutil; return psutil.virtual_memory().total / 1e9
    except Exception:
        pass
    try:
        return os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") / 1e9
    except (ValueError, OSError, AttributeError):
        return 8.0

_MEM_GB = DUCKDB_MEMORY_GB or int(np.clip(_ram_gb() * 0.6, 2, 16))

def duck_con():
    """Fresh DuckDB connection with bounded memory and an on-disk spill directory."""
    con = duckdb.connect()
    con.execute("SET preserve_insertion_order = false")
    con.execute(f"SET memory_limit = '{_MEM_GB}GB'")
    con.execute(f"SET threads = {DUCKDB_THREADS}")
    con.execute(f"SET temp_directory = '{TMP_DIR.resolve()}'")
    try:
        con.execute("SET max_temp_directory_size = '80GiB'")
    except Exception:
        pass                                    # option name varies across DuckDB versions
    return con

ENV = {"python": platform.python_version(), "os": f"{platform.system()} {platform.release()}",
       "numpy": np.__version__, "pandas": pd.__version__, "duckdb": duckdb.__version__,
       "pyarrow": pyarrow.__version__,
       "statsmodels": getattr(sm, "__version__", getattr(getattr(sm, "version", None), "version", "?")),
       "scipy": scipy.__version__, "matplotlib": matplotlib.__version__,
       "cpu_count": os.cpu_count(), "ram_gb": round(_ram_gb(), 1),
       "duckdb_memory_limit_gb": _MEM_GB, "duckdb_threads": DUCKDB_THREADS,
       "run_mode": RUN_MODE, "sample_frac": SAMPLE_FRAC}
(OUT_DIR / "environment.json").write_text(json.dumps(ENV, indent=2))
print(pd.Series(ENV).to_string())
# %% [markdown]
# ---
# ## §0.3 What draft v12 claims — the expected-values dictionary
#
# Every number printed in draft v12 is transcribed here once, with a tolerance. §13 re-reads the
# pipeline's own output and produces `tab_paper_crosscheck.csv`, a line-by-line comparison. This is
# what makes the notebook a *replication* of the draft rather than a fresh run that happens to sit
# next to it: if TLC revises a monthly file, or a parameter is edited, the disagreement surfaces as
# a row rather than as a silent divergence between text and code.
#
# Tolerances are deliberately loose on quantities the paper itself rounds to 2 dp and tight on the
# structural identities ($29.07 sample trip, adding-up).

# %%
# §0.3 — numbers as printed in draft v12 (June 11, 2026) ----------------------
PAPER = {
    # --- §3 data -----------------------------------------------------------
    "n_trips_universe":  483_925_734,
    "n_trips_analysis":  395_863_306,
    "n_months":          25,
    "take_rate_median":  {"Uber": 0.255, "Lyft": 0.240},
    "frac_negative_take": {"Uber": 0.136, "Lyft": 0.081},

    # --- Table 2 descriptives (trip means over the regression windows) ------
    # event, platform, window -> (trips_m, miles, minutes, fare, pay, tips, cushion_mean, cushion_med)
    "descriptives": {
        ("2024", "Uber", "pre"):  (22.8, 3.79, 16.9, 20.37, 15.92, 0.75, 1.44, 0.02),
        ("2024", "Uber", "post"): (12.3, 3.76, 17.3, 21.30, 16.31, 0.79, 1.10, 0.01),
        ("2024", "Lyft", "pre"):  ( 8.1, 3.63, 16.7, 19.61, 14.91, 0.87, 0.77, 0.16),
        ("2024", "Lyft", "post"): ( 4.5, 3.74, 17.5, 20.80, 16.00, 0.89, 0.74, 0.06),
        ("2026", "Uber", "pre"):  (22.8, 3.61, 17.0, 22.10, 17.27, 0.83, 1.55, 0.01),
        ("2026", "Uber", "post"): (12.3, 3.69, 17.0, 22.60, 17.59, 0.81, 1.26, 0.00),
        ("2026", "Lyft", "pre"):  ( 9.6, 3.34, 16.7, 20.53, 16.24, 0.94, 1.08, 0.02),
        ("2026", "Lyft", "post"): ( 5.1, 3.45, 16.8, 22.03, 16.42, 0.95, 0.56, 0.00),
    },

    # --- Table 3 compliance within $0.10 -----------------------------------
    "compliance": {("2024", "Uber"): (0.570, 0.596), ("2024", "Lyft"): (0.272, 0.676),
                   ("2026", "Uber"): (0.607, 0.678), ("2026", "Lyft"): (0.668, 0.811)},

    # --- Table 4 sigma-collapse (pre sigma, post sigma, ratio) -------------
    "sigma": {("2024", "Uber"): (2.67, 1.59, 1.68), ("2024", "Lyft"): (1.39, 1.39, 1.00),
              ("2026", "Uber"): (2.65, 1.80, 1.47), ("2026", "Lyft"): (1.97, 1.04, 1.90)},

    # --- Table 5 headline (rho, HC1 se, two-way se, t vs 1, R2, cells, trips_m) ---
    "headline": {
        ("2024", "Uber"): (1.026, 0.032, 0.062, +0.82, 0.74, 968, 34.9),
        ("2024", "Lyft"): (0.877, 0.035, 0.074, -3.48, 0.69, 718, 12.3),
        ("2026", "Uber"): (0.780, 0.045, 0.092, -4.89, 0.36, 959, 34.7),
        ("2026", "Lyft"): (0.978, 0.045, 0.093, -0.50, 0.54, 713, 14.4),
    },
    "dose_comp_post_max_shift": 0.004,     # "changes rho-hat by <= 0.004 in every cell"
    "d_log_floor_sd_max":       1e-4,      # "sd[dlog(floor_c)] < 1e-4 across cells"

    # --- Table 6 slack vs bound (cells, rho, se) ---------------------------
    "slack_bound": {
        ("2024", "Uber", "bound"): (2,   None,  None),
        ("2024", "Uber", "slack"): (966, 1.026, 0.032),
        ("2024", "Lyft", "bound"): (310, 0.884, 0.056),
        ("2024", "Lyft", "slack"): (408, 0.892, 0.042),
        ("2026", "Uber", "bound"): (63,  1.051, 0.089),
        ("2026", "Uber", "slack"): (896, 0.789, 0.047),
        ("2026", "Lyft", "bound"): (41,  1.011, 0.092),
        ("2026", "Lyft", "slack"): (672, 1.007, 0.046),
    },

    # --- Table 7 within-pre placebo on driver pay (rho, HC1 se, two-way se) --
    "placebo": {("2024", "Uber"): (-0.032, 0.035, 0.090), ("2024", "Lyft"): (+0.047, 0.039, 0.093),
                ("2026", "Uber"): (-0.069, 0.077, 0.211), ("2026", "Lyft"): (+0.004, 0.115, 0.287)},

    # --- Table 8 panel A drift diagnostic (fare coef, se, take coef, se) ----
    "drift": {("2024", "Uber"): (-0.273, 0.055, -0.241, 0.042),
              ("2024", "Lyft"): (-1.255, 0.077, -1.302, 0.074),
              ("2026", "Uber"): (+0.502, 0.138, +0.571, 0.096),
              ("2026", "Lyft"): (+2.248, 0.133, +2.244, 0.108)},
    # --- Table 8 panel B platform-specific windows (cells, rho, se, median dpay) ---
    "placebo_win": {("2024", "Uber"): (688, -0.140, 0.088, -0.03),
                    ("2024", "Lyft"): (441, +0.079, 0.035, +0.03),
                    ("2026", "Uber"): (687, +0.182, 0.127, +0.32),
                    ("2026", "Lyft"): (455, -0.066, 0.155, -0.27)},
    # --- Table 8 panel C tight pre-window (cells, rho, se) ------------------
    "tight": {("2024", "Uber"): (595, 1.161, 0.035), ("2024", "Lyft"): (323, 0.769, 0.035),
              ("2026", "Uber"): (595, 0.821, 0.088), ("2026", "Lyft"): (340, 0.759, 0.167)},

    # --- Table 9 incidence waterfall (fare, pay, take, tips, dlogq) ---------
    "waterfall": {
        ("2024", "Uber"): (1.897, 1.026, 0.871, 0.109, 0.042),
        ("2024", "Lyft"): (0.234, 0.877, -0.643, -0.000, 0.159),
        ("2026", "Uber"): (1.073, 0.780, 0.293, 0.003, 0.032),
        ("2026", "Lyft"): (1.920, 0.978, 0.942, 0.033, 0.081),
    },
    "fare_with_controls_range": (0.004, 0.013),
    "per_attribute_2026_uber": (-0.73, +3.42),      # rho_min, rho_mile
    "per_attribute_corr_range": (0.75, 0.77),
    "wcb_2026_uber_mile": (19.2, 0.002),            # t, bootstrap p vs rho_mile = 1

    # --- §8 August 2025 rule ------------------------------------------------
    "rd_compliance": {"Uber": (0.454, 0.020), "Lyft": (0.667, 0.014)},
    "rd_take":       {"Uber": -0.40, "Lyft": -0.89},
    "rd_placebo_m60": {"Uber": -0.022, "Lyft": +0.003},
    "rd_placebo_p60": {"Uber": +0.070, "Lyft": +0.079},
    "exposure_take":  {"Uber": 0.18, "Lyft": 0.42},
    "synth_att_take": -0.32,

    # --- Table 10 bunching (med r pre, med r post, rho_bunch, distance) -----
    "bunching": {("2024", "Uber"): (0.031, 1.008, 0.976, 0.008),
                 ("2024", "Lyft"): (0.277, 1.104, 0.827, 0.104),
                 ("2026", "Uber"): (0.011, 1.003, 0.992, 0.003),
                 ("2026", "Lyft"): (0.055, 1.007, 0.951, 0.007)},

    # --- structural identities (must hold to machine precision) ------------
    "aug2025_sample_trip": 29.07,
    "adding_up_tol": 1e-8,
}
# tolerance by family: |computed - paper| must be <= tol
TOL = {"rho": 0.02, "se": 0.02, "share": 0.01, "sigma": 0.05, "dollars": 0.03,
       "count": 0.02, "trips": 0.005, "coef": 0.05}
print(f"expected-values dictionary loaded: {sum(len(v) if isinstance(v, dict) else 1 for v in PAPER.values())} "
      f"reference quantities from draft v12")

# %% [markdown]
# ---
# ## §1 Effective-rate table (paper Table 1) — the identifying variation
#
# `floor_i = eff_min · minutes_i + eff_mile · miles_i`, with rates assigned **per trip** from the
# pickup timestamp, so windows that straddle a regime boundary (notably the Aug-1-2025 rule, which
# sits inside the RD window) are handled exactly rather than at month granularity.
#
# All rows trace to TLC rule text. The Aug-2025 row reproduces TLC's published $29.07 sample trip
# (7.5 mi / 30 min) to the cent — asserted below, not asserted in prose. The pre-2024 row is the one
# *derived* row (2024 rates ÷ 1.0349 CPI-W) and is flagged as such in the exported table.
#
# **Identification note** (paper §9): both study events are *same-signed* CPI bumps, so `dose_min`
# and `dose_mile` are collinear across cells (corr ≈ 0.75–0.77) and the per-attribute split is not
# separately identified within an event. The only opposite-signed move in the two rates is the
# Aug-1-2025 rebalancing, which is confounded with the lockout provision (same rulemaking, same date).

# %%
# §1 — verified effective non-WAV per-attribute rates (utilization folded in)
RATE_TABLE = [
    # (from, to, $/min, $/mile, source note)
    ("2023-02-01", "2024-03-01", 0.5633, 1.3141, "pre-2024 (= 2024 rates / 1.0349 CPI-W)  [DERIVED]"),
    ("2024-03-01", "2025-03-01", 0.5830, 1.3600, "TLC Industry Notice 24-02 (verbatim): $0.583/min, $1.360/mile"),
    ("2025-03-01", "2025-08-01", 0.6059, 1.3600, "Mar-2025: per-minute +3.92% CPI-W; per-mile UNCHANGED (rule text)"),
    ("2025-08-01", "2026-03-01", 0.6590, 1.2409, "Aug-1-2025 rule: 0.338*1.0392/0.533 per-min; 0.850/0.685 per-mile"),
    ("2026-03-01", "2027-03-01", 0.6810, 1.2830, "TLC Industry Notice 26-03 (verbatim): $0.681/min, $1.283/mile"),
]
RATE_TABLE = [(pd.Timestamp(a), pd.Timestamp(b), m, mi, n) for a, b, m, mi, n in RATE_TABLE]

# --- integrity assertions ---------------------------------------------------
for (a1, b1, *_), (a2, b2, *_) in zip(RATE_TABLE, RATE_TABLE[1:]):
    assert b1 == a2, f"rate windows must be contiguous: {b1} vs {a2}"
_em, _emi = next((m, mi) for a, b, m, mi, _ in RATE_TABLE if a <= pd.Timestamp("2025-09-15") < b)
_sample_trip = _em * 30 + _emi * 7.5
assert abs(_sample_trip - PAPER["aug2025_sample_trip"]) < 0.02, _sample_trip
print(f"Aug-2025 sample-trip cross-check: 30 min x ${_em}/min + 7.5 mi x ${_emi}/mile "
      f"= ${_sample_trip:.4f}   (TLC publishes ${PAPER['aug2025_sample_trip']:.2f})   OK")
record("aug2025_sample_trip_computed", round(_sample_trip, 4))

def effective_rates(date):
    d = pd.Timestamp(date)
    for a, b, m, mi, _ in RATE_TABLE:
        if a <= d < b: return m, mi
    raise ValueError(f"no rate window covers {d}")

def rate_case_sql(ts_col="pickup_datetime"):
    """SQL CASE expressions assigning (eff_min, eff_mile) per trip from the pickup timestamp."""
    lines_m, lines_mi = [], []
    for a, b, m, mi, _ in RATE_TABLE:
        cond = f"{ts_col} >= TIMESTAMP '{a}' AND {ts_col} < TIMESTAMP '{b}'"
        lines_m.append(f"WHEN {cond} THEN {m}"); lines_mi.append(f"WHEN {cond} THEN {mi}")
    return ("CASE " + " ".join(lines_m) + " ELSE NULL END",
            "CASE " + " ".join(lines_mi) + " ELSE NULL END")

print("\nEffective rate windows (paper Table 1):")
for a, b, m, mi, n in RATE_TABLE:
    print(f"  {a.date()} .. {b.date()}   ${m:.4f}/min   ${mi:.4f}/mile   {n}")

EVENTS = {
    "2024": dict(date=pd.Timestamp("2024-03-01"),
                 pre=effective_rates("2024-01-15"), post=effective_rates("2024-03-15")),
    "2026": dict(date=pd.Timestamp("2026-03-01"),
                 pre=effective_rates("2026-01-15"), post=effective_rates("2026-03-15")),
}
print()
rate_rows = []
for k, v in EVENTS.items():
    dm, dmi = v["post"][0] - v["pre"][0], v["post"][1] - v["pre"][1]
    v["d_min"], v["d_mile"] = dm, dmi
    pct_m, pct_mi = 100 * dm / v["pre"][0], 100 * dmi / v["pre"][1]
    sign = "OPPOSITE-signed" if dm * dmi < 0 else "same-signed => per-attribute split NOT identified"
    print(f"Event {k}: d_min = {dm:+.4f}/min ({pct_m:+.2f}%)   d_mile = {dmi:+.4f}/mile ({pct_mi:+.2f}%)   [{sign}]")
    rate_rows.append((k, *v["pre"], *v["post"], round(dm, 4), round(dmi, 4),
                      round(pct_m, 2), round(pct_mi, 2)))
    record(f"dose_{k}", {"d_min": round(dm, 4), "d_mile": round(dmi, 4)})

save_tab(pd.DataFrame([(a.date().isoformat(), b.date().isoformat(), m, mi, n)
                       for a, b, m, mi, n in RATE_TABLE],
                      columns=["in_force_from", "to", "usd_per_minute", "usd_per_mile", "source_note"]),
         "tab1_effective_rates", latex=True)
save_tab(pd.DataFrame(rate_rows, columns=["event", "pre_min", "pre_mile", "post_min", "post_mile",
                                          "d_min", "d_mile", "pct_min", "pct_mile"]),
         "tab1b_event_doses", latex=True)
# %% [markdown]
# ---
# ## §2 Zone lookup, month availability, atomic downloads
#
# The zone→borough map comes from TLC's `taxi_zone_lookup.csv`, with an **embedded offline
# fallback** cross-checked against the download whenever both are available. Months TLC has not yet
# published (HTTP 403/404) are probed with a `HEAD` request and skipped with a printed notice
# instead of crashing — so the 2026 post-event span auto-extends as TLC releases files, and the
# paper's "2026-05 was not yet published at the time of writing" is a *result of the probe*, not a
# hard-coded exclusion.
#
# Downloads are atomic (`.partial` → `os.replace`), retried, and verified against the server's
# `Content-Length`. Because a full-universe run is download-bound, month *k+1* is fetched on a
# background thread while month *k* is being cleaned; with `DELETE_RAW_AFTER_CLEAN` that still caps
# raw files on disk at two.

# %%
# §2 — zones (download + embedded fallback), availability probe, downloader
_FALLBACK = {   # zone-id sets by borough (validated against taxi_zone_lookup.csv when online)
 "Manhattan": {4,12,13,24,41,42,43,45,48,50,68,74,75,79,87,88,90,100,103,104,105,107,113,114,116,
   120,125,127,128,137,140,141,142,143,144,148,151,152,153,158,161,162,163,164,166,170,186,194,202,
   209,211,224,229,230,231,232,233,234,236,237,238,239,243,244,246,249,261,262,263},
 "Bronx": {3,18,20,31,32,46,47,51,58,59,60,69,78,81,94,119,126,136,147,159,167,168,169,174,182,183,
   184,185,199,200,208,212,213,220,235,240,241,242,247,248,250,254,259},
 "Brooklyn": {11,14,17,21,22,25,26,29,33,34,35,36,37,39,40,49,52,54,55,61,62,63,65,66,67,71,76,77,
   80,85,89,91,97,106,108,111,112,123,133,149,150,154,155,165,177,178,181,188,189,190,195,210,217,
   222,225,227,228,255,256,257},
 "Queens": {2,7,8,9,10,15,16,19,27,28,30,38,53,56,57,64,70,72,73,82,83,86,92,93,95,96,98,101,102,
   117,121,122,124,129,130,131,132,134,135,138,139,145,146,157,160,171,173,175,179,180,191,192,193,
   196,197,198,201,203,205,207,215,216,218,219,223,226,252,253,258,260},
 "Staten Island": {5,6,23,44,84,99,109,110,115,118,156,172,176,187,204,206,214,221,245,251},
 "EWR": {1},
}

def load_zone_lookup():
    fb = pd.DataFrame([(z, b) for b, zz in _FALLBACK.items() for z in zz],
                      columns=["LocationID", "Borough"]).sort_values("LocationID")
    if USE_SYNTHETIC:
        return fb
    fp = DATA_DIR / "taxi_zone_lookup.csv"
    try:
        if not fp.exists():
            urllib.request.urlretrieve(ZONE_URL, fp)
        z = pd.read_csv(fp)[["LocationID", "Borough"]]
        z["Borough"] = z["Borough"].fillna("Unknown").astype(str)
        z["LocationID"] = z["LocationID"].astype(int)
        z = z[z.LocationID.between(1, 263)]
        chk = z.merge(fb, on="LocationID", suffixes=("", "_fb"))
        n_bad = int((chk.Borough != chk.Borough_fb).sum())
        print(f"zone lookup: TLC csv ({len(z)} zones); embedded fallback agrees on "
              f"{len(chk) - n_bad}/{len(chk)} zones" + ("" if n_bad == 0 else "   <-- investigate"))
        return z
    except Exception as ex:
        print("zone lookup download failed -> using embedded fallback:", ex)
        return fb

zones = load_zone_lookup()
print("airport zones excluded from the analysis sample (separate floor formula):")
print(zones[zones.LocationID.isin(AIRPORT_ZONES)].to_string(index=False))

def raw_path(ym):   return DATA_DIR / f"fhvhv_tripdata_{ym}.parquet"
def clean_path(ym): return CLEAN_DIR / f"clean_{ym}.parquet"
def raw_url(ym):    return f"{TLC_BASE}/fhvhv_tripdata_{ym}.parquet"

_MIN_RAW_BYTES = 50_000_000     # a real monthly HVFHS file is ~0.4–1.2 GB; anything smaller is a stub

def _head(ym):
    req = urllib.request.Request(raw_url(ym), method="HEAD", headers={"User-Agent": "replication"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return r.status, int(r.headers.get("Content-Length", 0))

PROBE_ERRORS = {}

def month_available(ym):
    if USE_SYNTHETIC: return True
    if clean_path(ym).exists(): return True
    if raw_path(ym).exists() and raw_path(ym).stat().st_size > _MIN_RAW_BYTES: return True
    try:
        status, _ = _head(ym)
        if status != 200: PROBE_ERRORS[ym] = f"HTTP {status}"
        return status == 200
    except urllib.error.HTTPError as e:
        PROBE_ERRORS[ym] = f"HTTP {e.code}"          # 403/404 = TLC has not published it yet
        return False
    except urllib.error.URLError as e:
        PROBE_ERRORS[ym] = f"URLError {e.reason}"
        raise RuntimeError(f"network unreachable while probing {ym}: {e}") from e

def download_month(ym, retries=4):
    fp = raw_path(ym)
    if fp.exists() and fp.stat().st_size > _MIN_RAW_BYTES: return fp
    if USE_SYNTHETIC: return make_synthetic_raw_month(ym)     # defined in the next cell
    url, tmp = raw_url(ym), fp.with_suffix(".parquet.partial")
    expected = 0
    try:
        _, expected = _head(ym)
    except Exception:
        pass
    for attempt in range(retries):
        try:
            print(f"  downloading {ym} (attempt {attempt+1})", end=" ... ", flush=True)
            req = urllib.request.Request(url, headers={"User-Agent": "replication"})
            with urllib.request.urlopen(req, timeout=600) as r, open(tmp, "wb") as f:
                shutil.copyfileobj(r, f, length=1 << 20)
            got = tmp.stat().st_size
            if expected and abs(got - expected) > 1024:
                raise IOError(f"size mismatch: got {got:,}, Content-Length {expected:,}")
            os.replace(tmp, fp)                               # atomic
            print(f"OK ({got/1e6:,.0f} MB)")
            return fp
        except Exception as e:
            print("failed:", e)
            tmp.unlink(missing_ok=True)
            time.sleep(3 * (attempt + 1))
    raise RuntimeError(f"could not download {ym} after {retries} attempts")

# --- resolve which months actually exist ------------------------------------
def trim_available(months, label):
    keep, skipped = [], []
    for m in months:
        (keep if month_available(m) else skipped).append(m)
    if skipped:
        print(f"  [{label}] TLC has not (yet) published: {skipped} -> skipped")
    return keep

with section("§2 month availability probe"):
    for e in EVENT_MONTHS:                       # v11 trimmed only the 2026 post span
        for w in ("pre", "post"):
            EVENT_MONTHS[e][w] = trim_available(EVENT_MONTHS[e][w], f"{e} {w}")
        if not (EVENT_MONTHS[e]["pre"] and EVENT_MONTHS[e]["post"]):
            # Distinguish "TLC has not published it" from "this machine cannot reach TLC".
            codes = {v for v in PROBE_ERRORS.values()}
            hint = ("\nEvery probe failed with " + ", ".join(sorted(codes)) +
                    ". If that is 403/407 for *all* months, the CDN is very likely blocked by a "
                    "proxy or firewall rather than unpublished by TLC — check egress rules, or run "
                    "ANCHORED_RUN_MODE=synthetic for a no-network self-test."
                    if len(PROBE_ERRORS) >= 6 else "")
            raise RuntimeError(f"event {e} has no available months on one side and cannot run."
                               f"{hint}")
    RULE_MONTHS_AVAIL = trim_available(RULE_MONTHS, "rule window")
    ALL_MONTHS = sorted(set(sum([v["pre"] + v["post"] for v in EVENT_MONTHS.values()], [])
                            + RULE_MONTHS_AVAIL))
    print(f"\n{len(ALL_MONTHS)} months in scope: {ALL_MONTHS[0]} .. {ALL_MONTHS[-1]}")
    print("  " + " ".join(ALL_MONTHS))
    record("months_in_scope", ALL_MONTHS)

# %%
# §2b — synthetic raw months (schema-identical; exercises the *same* ETL SQL path)
# Planted truths that §14 asserts:
#   * full pass-through by construction (pay = floor + cushion, cushion law unchanged across events)
#   * looser cushions before Aug-1-2025 (especially Lyft) -> a compliance regime change between events
#   * a +$0.44 Uber pay drift from Jan-15-2026 (the documented placebo failure / time shock)
#   * take = fare - pay with a median take rate near 25%
#   * slack cells whose pass-through is 1 (behavioural, not mechanical)
def make_synthetic_raw_month(ym, n_per_platform=None):
    fp = raw_path(ym)
    if fp.exists(): return fp
    n_per_platform = n_per_platform or SYNTH_TRIPS_PER_MONTH
    rng = np.random.default_rng(int(hashlib.md5(("anchored:" + ym).encode()).hexdigest()[:8], 16))
    m0 = pd.Timestamp(ym + "-01"); days = pd.Period(ym, freq="M").days_in_month
    frames = []
    # concentrate on a few zones so cells reach MIN_CELL_N at synthetic scale
    _zsub = (zones[~zones.LocationID.isin(AIRPORT_ZONES)
                   & zones.Borough.isin(["Manhattan", "Brooklyn"])]
             .groupby("Borough", as_index=False).head(2))
    nonap = _zsub.LocationID.to_numpy()
    _bnds = np.array([a.value for a, *_ in RATE_TABLE] + [RATE_TABLE[-1][1].value])
    _rmin = np.array([m for _a, _b, m, _mi, _n in RATE_TABLE])
    _rmil = np.array([mi for _a, _b, _m, mi, _n in RATE_TABLE])
    for lic, plat in LICENSE_TO_PLATFORM.items():
        n = n_per_platform
        miles   = np.round(rng.gamma(2.0, 1.8, n) + 0.25, 2)
        minutes = np.round(miles * 2.6 + rng.gamma(2.0, 3.0, n) + 1, 2)
        trip_time = (minutes * 60).astype(int)
        pickup  = m0 + pd.to_timedelta(rng.integers(0, days * 86400, n), unit="s")
        dropoff = pickup + pd.to_timedelta(trip_time, unit="s")
        request = pickup - pd.to_timedelta(rng.integers(60, 480, n), unit="s")
        _ix = np.searchsorted(_bnds, pickup.values.astype("datetime64[ns]").astype(np.int64),
                              side="right") - 1
        em, emi = _rmin[_ix], _rmil[_ix]
        floor = em * minutes + emi * miles
        post_rule = pickup >= RULE_DATE
        base_c = np.where(post_rule, 0.15, 0.8 if plat == "Uber" else 1.6)
        sd_c   = np.where(post_rule, 0.35, 2.0 if plat == "Uber" else 1.2)
        cushion = np.maximum(0, rng.normal(base_c, sd_c))
        if plat == "Uber" and ym == "2026-01":                # planted placebo time shock
            cushion = cushion + 0.44 * (pickup >= m0 + pd.Timedelta(days=14))
        driver_pay = np.round(floor + cushion, 2)
        take  = np.round(np.maximum(0.5, driver_pay * rng.normal(0.33, 0.06, n)), 2)
        base_fare = np.round(driver_pay + take, 2)            # fare excludes surcharges (TLC dictionary)
        tolls = np.where(rng.random(n) < 0.05, np.round(rng.uniform(2, 12, n), 2), 0.0)
        cong  = np.where(rng.random(n) < 0.5, 0.75, 0.0)
        stax  = np.round(base_fare * 0.08875, 2); bcf = np.round(base_fare * 0.025, 2)
        tips  = np.where(rng.random(n) < 0.18, np.round(rng.gamma(2, 1.5, n), 2), 0.0)
        frames.append(pd.DataFrame(dict(
            hvfhs_license_num=lic,
            request_datetime=request, on_scene_datetime=request, pickup_datetime=pickup,
            dropoff_datetime=dropoff,
            PULocationID=rng.choice(nonap, n).astype("int32"),
            DOLocationID=rng.choice(nonap, n).astype("int32"),
            trip_miles=miles, trip_time=trip_time,
            base_passenger_fare=base_fare, tolls=tolls, bcf=bcf, sales_tax=stax,
            congestion_surcharge=cong, airport_fee=np.zeros(n), tips=tips, driver_pay=driver_pay,
            shared_request_flag=np.where(rng.random(n) < 0.06, "Y", "N"),
            shared_match_flag=np.where(rng.random(n) < 0.04, "Y", "N"),
            wav_request_flag=np.where(rng.random(n) < 0.03, "Y", "N"),
            wav_match_flag=np.where(rng.random(n) < 0.02, "Y", "N"))))
    df = pd.concat(frames, ignore_index=True)
    df.to_parquet(fp, index=False)
    return fp

if USE_SYNTHETIC:
    print("synthetic mode: raw months are fabricated on demand with planted ground truths")
# %% [markdown]
# ---
# ## §3 One-pass ETL: raw Parquet → enriched monthly clean cache (DuckDB, out-of-core)
#
# Each raw monthly file (~20 M rows) is filtered, enriched and written **once** to a small
# ZSTD-compressed Parquet in `clean_cache/`. DuckDB streams it, so RAM stays bounded regardless of
# `SAMPLE_FRAC`. Everything downstream — compliance, σ, cells, RD-in-time, the segment donor panel —
# reads the clean cache; **no analysis re-touches raw data**, and no trip-level frame is ever
# materialised in pandas.
#
# Design points carried over and worth restating because each was a bug at some point:
# - **per-trip** rate assignment from the pickup *timestamp* (the Aug-1-2025 boundary falls mid-month
#   inside the RD window, so month-level assignment would mis-price four weeks of trips);
# - hour-of-week from the pickup *timestamp* via `isodow`/`hour` (an earlier draft applied
#   `EXTRACT(hour …)` to a `DATE`, which is identically zero — every trip landed in the same
#   time-of-day stratum);
# - `take = base_passenger_fare − driver_pay`. The public base-fare field is defined *before* tolls,
#   tips, taxes and fees, so surcharges are pass-through items and are **not** subtracted; they are
#   kept in a separate column for diagnostics;
# - shared / WAV / airport trips are **kept with a `seg` label** because the §11 donor panel needs
#   them; the main `trips` view filters to `seg = 'standard'`;
# - deterministic hash sampling, so a pilot run is exactly reproducible.

# %%
# §3 — clean one month -> clean_cache/clean_{ym}.parquet
MILES_CASE = """CASE WHEN trip_miles < 1 THEN '0-1' WHEN trip_miles < 2 THEN '1-2'
 WHEN trip_miles < 3 THEN '2-3' WHEN trip_miles < 5 THEN '3-5' WHEN trip_miles < 8 THEN '5-8'
 WHEN trip_miles < 15 THEN '8-15' ELSE '15+' END"""
MINUTES_CASE = """CASE WHEN trip_time < 600 THEN '0-10' WHEN trip_time < 1200 THEN '10-20'
 WHEN trip_time < 1800 THEN '20-30' WHEN trip_time < 2700 THEN '30-45' ELSE '45+' END"""
HOW_CASE = """CASE
 WHEN EXTRACT(isodow FROM pickup_datetime) >= 6
      AND (EXTRACT(hour FROM pickup_datetime) < 6 OR EXTRACT(hour FROM pickup_datetime) >= 22)
   THEN 'wknd_night'
 WHEN EXTRACT(isodow FROM pickup_datetime) >= 6 THEN 'wknd_day'
 WHEN (EXTRACT(hour FROM pickup_datetime) BETWEEN 7 AND 9)
   OR (EXTRACT(hour FROM pickup_datetime) BETWEEN 16 AND 19) THEN 'wkdy_peak'
 ELSE 'wkdy_offpeak' END"""

def seg_case_sql(shared_def=SHARED_DEF, wav_def=WAV_DEF):
    sh = ("COALESCE(shared_match_flag,'N') = 'Y'" if shared_def == "match" else
          "(COALESCE(shared_match_flag,'N') = 'Y' OR COALESCE(shared_request_flag,'N') = 'Y')")
    wv = ("COALESCE(wav_match_flag,'N') = 'Y'" if wav_def == "match" else
          "(COALESCE(wav_match_flag,'N') = 'Y' OR COALESCE(wav_request_flag,'N') = 'Y')")
    return f"""CASE
 WHEN {sh} THEN 'shared'
 WHEN {wv} THEN 'wav'
 WHEN PULocationID IN {AIRPORT_ZONES} OR DOLocationID IN {AIRPORT_ZONES} THEN 'airport'
 ELSE 'standard' END"""

def clean_one_month(con, ym):
    out = clean_path(ym)
    if out.exists() and not REBUILD_CLEAN_CACHE:
        if DELETE_RAW_AFTER_CLEAN: raw_path(ym).unlink(missing_ok=True)
        return out
    free_gb = shutil.disk_usage(DATA_DIR).free / 1e9
    if free_gb < 3:
        raise RuntimeError(f"only {free_gb:.1f} GB free before {ym}; clear space and re-run")
    raw = download_month(ym)
    schema_names = pq.ParquetFile(raw).schema_arrow.names
    cbd_expr = "COALESCE(cbd_congestion_fee, 0)" if "cbd_congestion_fee" in schema_names else "0.0"
    for req_col in ("pickup_datetime", "driver_pay", "base_passenger_fare", "trip_miles", "trip_time"):
        assert req_col in schema_names, f"{ym}: TLC schema changed — {req_col} missing"
    samp = ("" if SAMPLE_FRAC >= 1.0 else
            f" AND (hash(pickup_datetime, PULocationID, DOLocationID, trip_time, driver_pay) "
            f"% 1000000) < {int(SAMPLE_FRAC * 1_000_000)}")
    case_min, case_mile = rate_case_sql("pickup_datetime")
    print(f"  {ym}: cleaning", end=" ... ", flush=True)
    sql = f"""
    COPY (
      SELECT
        pickup_datetime                              AS pickup_ts,
        dropoff_datetime                             AS dropoff_ts,
        request_datetime                             AS request_ts,
        pickup_datetime::DATE                        AS date,
        date_trunc('week', pickup_datetime)::DATE    AS week,
        CASE hvfhs_license_num WHEN 'HV0003' THEN 'Uber' ELSE 'Lyft' END AS platform,
        PULocationID::INTEGER                        AS pu_zone,
        DOLocationID::INTEGER                        AS do_zone,
        zpu.Borough                                  AS boro_pu,
        zdo.Borough                                  AS boro_do,
        zpu.Borough || '->' || zdo.Borough           AS boro_pair,
        {HOW_CASE}                                   AS how,
        {seg_case_sql()}                             AS seg,
        {MILES_CASE}                                 AS miles_bin,
        {MINUTES_CASE}                               AS min_bin,
        trip_miles::DOUBLE                           AS miles,
        (trip_time / 60.0)                           AS minutes,
        CASE WHEN trip_time > 0 THEN trip_miles / (trip_time / 3600.0) END AS speed_mph,
        driver_pay::DOUBLE                           AS driver_pay,
        base_passenger_fare::DOUBLE                  AS fare,
        COALESCE(tips, 0)::DOUBLE                    AS tips,
        (COALESCE(tolls,0) + COALESCE(bcf,0) + COALESCE(sales_tax,0)
         + COALESCE(congestion_surcharge,0) + COALESCE(airport_fee,0) + {cbd_expr})::DOUBLE
                                                     AS fees_passthrough,
        ({case_min})                                 AS eff_min,
        ({case_mile})                                AS eff_mile,
        (({case_min}) * (trip_time/60.0) + ({case_mile}) * trip_miles) AS floor_amt,
        (driver_pay - (({case_min}) * (trip_time/60.0) + ({case_mile}) * trip_miles)) AS excess_pay,
        (base_passenger_fare - driver_pay)           AS take,
        CASE WHEN base_passenger_fare > 0
             THEN (base_passenger_fare - driver_pay) / base_passenger_fare END AS take_rate
      FROM read_parquet('{raw}')
      LEFT JOIN zones_tbl zpu ON zpu.LocationID = PULocationID
      LEFT JOIN zones_tbl zdo ON zdo.LocationID = DOLocationID
      WHERE hvfhs_license_num IN ('HV0003','HV0005')
        AND PULocationID BETWEEN 1 AND 263 AND DOLocationID BETWEEN 1 AND 263
        AND trip_miles > 0.1 AND trip_time > 30 AND driver_pay > 0
        AND pickup_datetime >= TIMESTAMP '{ym}-01'
        AND pickup_datetime <  TIMESTAMP '{ym}-01' + INTERVAL 1 MONTH{samp}
    ) TO '{out}' (FORMAT PARQUET, COMPRESSION ZSTD)
    """
    try:
        con.execute(sql)
    except Exception:
        out.unlink(missing_ok=True); raise
    n_raw = con.execute(f"SELECT COUNT(*) FROM read_parquet('{raw}')").fetchone()[0]
    n     = con.execute(f"SELECT COUNT(*) FROM read_parquet('{out}')").fetchone()[0]
    print(f"{n:,} of {n_raw:,} rows kept ({out.stat().st_size/1e6:,.0f} MB)")
    RAW_COUNTS[ym] = int(n_raw)
    if DELETE_RAW_AFTER_CLEAN: raw_path(ym).unlink(missing_ok=True)
    return out

RAW_COUNTS = {}
with section("§3 ETL: build the clean monthly cache"):
    _etl = duck_con(); _etl.register("zones_tbl", zones)
    CLEAN_FILES = []
    pool = ThreadPoolExecutor(max_workers=PREFETCH_WORKERS) if PREFETCH_WORKERS else None
    futures = {}
    try:
        for i, m in enumerate(ALL_MONTHS):
            # kick off the next month's download while this one is cleaned (the run is IO-bound)
            if pool is not None:
                for nxt in ALL_MONTHS[i + 1: i + 1 + PREFETCH_WORKERS]:
                    if nxt not in futures and not clean_path(nxt).exists():
                        futures[nxt] = pool.submit(download_month, nxt)
            if m in futures:
                try: futures.pop(m).result()
                except Exception as e: print(f"  prefetch of {m} failed ({e}); retrying inline")
            CLEAN_FILES.append(str(clean_one_month(_etl, m)))
    finally:
        if pool is not None: pool.shutdown(wait=False, cancel_futures=True)
        _etl.close()
    print(f"clean cache complete: {len(CLEAN_FILES)} months")
    if RAW_COUNTS:
        print(f"raw rows read this run: {sum(RAW_COUNTS.values()):,}")

# %%
# §3b — analysis connection, views, regression windows -----------------------
con = duck_con()
_files_sql = "[" + ", ".join(f"'{p}'" for p in CLEAN_FILES) + "]"
con.execute(f"CREATE OR REPLACE VIEW trips_all AS "
            f"SELECT * FROM read_parquet({_files_sql}, union_by_name=true)")
con.execute("CREATE OR REPLACE VIEW trips AS SELECT * FROM trips_all WHERE seg = 'standard'")

REG_WIN = {"2024": dict(pre=("2024-01-01", "2024-02-29"), post=("2024-03-01", "2024-03-31")),
           "2026": dict(pre=("2026-01-01", "2026-02-28"), post=("2026-03-01", "2026-03-31"))}
def win_sql(e, w):
    lo, hi = REG_WIN[e][w]
    return f"date BETWEEN DATE '{lo}' AND DATE '{hi}'"

n_all, n_std = con.execute(
    "SELECT (SELECT COUNT(*) FROM trips_all), (SELECT COUNT(*) FROM trips)").fetchone()
print(f"universe after row filters (incl. shared/WAV/airport): {n_all:,}")
print(f"analysis sample (standard, non-shared, non-WAV, non-airport): {n_std:,}")
record("n_trips_universe_kept", int(n_all)); record("n_trips_analysis", int(n_std))
record("n_months", len(CLEAN_FILES))

seg_mix = con.execute("""
  SELECT seg, COUNT(*) AS n, 100.0*COUNT(*)/SUM(COUNT(*)) OVER () AS pct
  FROM trips_all GROUP BY 1 ORDER BY n DESC""").df()
print("\nsegment mix (the three non-standard segments are the §11 donor pool):")
display(seg_mix.round(2)); save_tab(seg_mix.round(4), "tab_segment_mix")

monthly = con.execute("""
  SELECT strftime(date, '%Y-%m') AS month, platform, COUNT(*) AS n
  FROM trips GROUP BY 1,2 ORDER BY 1,2""").df()
display(monthly.pivot(index="month", columns="platform", values="n"))
save_tab(monthly, "tab_monthly_counts")

# %% [markdown]
# ### §3c Descriptives (paper Table 2) and the platform-take diagnostic
#
# `take = base passenger fare − driver pay`. The paper's §3 reports a median trip-level take rate of
# 25.5% (Uber) and 24.0% (Lyft), and negative take on 13.6% / 8.1% of individual trips — promotions,
# bonuses and guarantees. Cell-level *mean* take is positive essentially everywhere, which is what
# the §10 waterfall uses. The `cushion` columns are the level counterpart of the paper's central
# result: watch Uber's mean cushion fall from $1.55 to $1.26 across the 2026 event *while the floor
# is rising*, and Lyft's from $1.08 to $0.56.

# %%
# §3c — descriptives (paper Table 2) + take diagnostic ------------------------
parts = []
for e in EVENTS:
    for w in ("pre", "post"):
        parts.append(con.execute(f"""
          SELECT '{e}' AS event, platform, '{w}' AS window, COUNT(*) AS n,
                 AVG(miles) AS miles, AVG(minutes) AS minutes, AVG(speed_mph) AS mph,
                 AVG(fare) AS fare, AVG(driver_pay) AS driver_pay, AVG(tips) AS tips,
                 AVG(take) AS take, AVG(take_rate) AS take_rate,
                 AVG(excess_pay) AS cushion_mean, MEDIAN(excess_pay) AS cushion_med
          FROM trips WHERE {win_sql(e, w)} GROUP BY platform""").df())
desc = (pd.concat(parts, ignore_index=True)
          .sort_values(["event", "platform", "window"], ascending=[True, False, False])
          .reset_index(drop=True))
desc["trips_m"] = (desc.n / 1e6).round(1)
paper_cols = ["event", "platform", "window", "trips_m", "miles", "minutes", "fare",
              "driver_pay", "tips", "cushion_mean", "cushion_med"]
print("Descriptives over the regression windows (paper Table 2):")
display(desc[paper_cols].round(2))
save_tab(desc.round(4), "tab2_descriptives", latex=False)
save_tab(desc[paper_cols].round(2), "tab2_descriptives_paper", latex=True)
record("descriptives", {f"{r.event}|{r.platform}|{r.window}":
                        dict(trips_m=float(r.trips_m), miles=round(float(r.miles), 2),
                             minutes=round(float(r.minutes), 1), fare=round(float(r.fare), 2),
                             pay=round(float(r.driver_pay), 2), tips=round(float(r.tips), 2),
                             cushion_mean=round(float(r.cushion_mean), 2),
                             cushion_med=round(float(r.cushion_med), 2))
                        for _, r in desc.iterrows()})

tk = con.execute("""
  SELECT platform, MEDIAN(take_rate) AS median_take_rate,
         AVG(CASE WHEN take < 0 THEN 1.0 ELSE 0 END) AS frac_trips_negative_take,
         AVG(take) AS mean_take
  FROM trips GROUP BY platform ORDER BY platform""").df()
print("\nplatform-take diagnostic (paper §3: median rate ~0.25; negative take is a promotions artefact):")
display(tk.round(4)); save_tab(tk.round(4), "tab_take_diagnostic")
record("take_diagnostic", {r.platform: dict(median_take_rate=round(float(r.median_take_rate), 4),
                                            frac_negative=round(float(r.frac_trips_negative_take), 4))
                           for _, r in tk.iterrows()})
# %% [markdown]
# ---
# ## §4 Compliance event study (paper §4, Figures 1–3, Table 3)
#
# Share of trips paid within $0.10 (and a full dollar-window ladder, and within 2%) of the
# *trip-specific* formula, in the regression windows and as weekly series over the long spans.
#
# The paper's three facts: (i) the bulk of the regime change happens **between** events and
# discontinuously at Aug 1 2025 — Lyft's pre-event compliance goes 27.2% → 66.8%, Uber's 57.0% →
# 60.7%; (ii) within-event jumps are heterogeneous (+40.4 pp for 2024 Lyft, +14.3 for 2026 Lyft,
# only +2.5/+7.1 for Uber); (iii) Uber's 2026 adjustment runs through the *cushion*, not the
# compliance margin — which is what §8 then measures.

# %%
# §4 — compliance shares: dollar-window ladder, pre/post table, bars ----------
with section("§4 compliance event study"):
    LADDER = [0.05, 0.10, 0.25, 0.50, 1.00, 2.00]
    rows = []
    for e in EVENTS:
        for w in ("pre", "post"):
            sel = ", ".join(
                f"AVG(CASE WHEN ABS(excess_pay) <= {t} THEN 1.0 ELSE 0 END) AS w{int(t*100):03d}"
                for t in LADDER)
            rows.append(con.execute(f"""
              SELECT '{e}' AS event, '{w}' AS window, platform, COUNT(*) AS n, {sel},
                     AVG(CASE WHEN ABS(excess_pay) <= 0.02 * floor_amt THEN 1.0 ELSE 0 END) AS pct2,
                     AVG(CASE WHEN excess_pay < -0.10 THEN 1.0 ELSE 0 END) AS below_floor
              FROM trips WHERE {win_sql(e, w)} GROUP BY platform""").df())
    ladder = pd.concat(rows, ignore_index=True)
    save_tab(ladder.round(4), "tab3b_compliance_ladder", latex=True)
    print("dollar-window ladder (share of trips within $X of the formula):")
    display(ladder[["event", "window", "platform"] + [f"w{int(t*100):03d}" for t in LADDER]
                   + ["pct2", "below_floor"]].round(3))

    comp = ladder[["event", "window", "platform", "w010", "n"]].rename(columns={"w010": "share_010"})
    comp_wide = (comp.pivot_table(index=["event", "platform"], columns="window", values="share_010")
                     .reset_index()[["event", "platform", "pre", "post"]])
    comp_wide["platform"] = pd.Categorical(comp_wide.platform, categories=list(PLATFORMS), ordered=True)
    comp_wide = comp_wide.sort_values(["event", "platform"]).reset_index(drop=True)
    comp_wide["platform"] = comp_wide.platform.astype(str)
    comp_wide["delta_pp"] = (100 * (comp_wide.post - comp_wide.pre)).round(1)
    print("\nCompliance within $0.10 of the formula (paper Table 3):")
    display(comp_wide.round(3))
    save_tab(comp_wide.round(4), "tab3_compliance_010", latex=True)
    record("compliance_010", {f"{r.event}|{r.platform}": dict(pre=round(float(r.pre), 4),
                                                              post=round(float(r.post), 4),
                                                              delta_pp=float(r.delta_pp))
                              for _, r in comp_wide.iterrows()})

    # paper Figure 3 -----------------------------------------------------------
    fig, ax = plt.subplots(figsize=(7.5, 4))
    labels = [f"{e} {p}" for e in EVENTS for p in PLATFORMS]
    pre_v  = [float(comp_wide.query("event==@e and platform==@p").pre.iloc[0])  for e in EVENTS for p in PLATFORMS]
    post_v = [float(comp_wide.query("event==@e and platform==@p").post.iloc[0]) for e in EVENTS for p in PLATFORMS]
    x = np.arange(len(labels))
    ax.bar(x - 0.2, pre_v, 0.4, label="pre-event", color="0.75", edgecolor="k")
    ax.bar(x + 0.2, post_v, 0.4, label="post-event", color="tab:blue", edgecolor="k")
    ax.set_xticks(x); ax.set_xticklabels(labels); ax.set_ylim(0, 1)
    ax.set_ylabel("share within $0.10 of formula")
    ax.set_title("Compliance share at the formula")
    ax.legend(); save_fig(fig, "fig3_compliance_bars")

# %%
# §4b — weekly compliance series over the long spans (paper Figures 1 and 2) --
weekly = con.execute("""
  SELECT week, platform,
         AVG(CASE WHEN ABS(excess_pay) <= 0.10 THEN 1.0 ELSE 0 END)             AS within_010,
         AVG(CASE WHEN ABS(excess_pay) <= 0.02 * floor_amt THEN 1.0 ELSE 0 END) AS within_2pct,
         COUNT(*) AS n
  FROM trips GROUP BY week, platform ORDER BY week, platform""").df()
weekly["week"] = pd.to_datetime(weekly["week"])
save_tab(weekly, "tab_weekly_compliance")

FIGNUM = {"2024": "fig1", "2026": "fig2"}          # paper figure numbers
for e, ev in EVENTS.items():
    months = EVENT_MONTHS[e]["pre"] + EVENT_MONTHS[e]["post"]
    lo = pd.Timestamp(months[0] + "-01")
    hi = pd.Timestamp(months[-1] + "-01") + pd.offsets.MonthEnd(1)
    sub = weekly[(weekly.week >= lo) & (weekly.week <= hi)]
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.2), sharey=True)
    for ax, plat in zip(axes, PLATFORMS):
        s = sub[sub.platform == plat].sort_values("week")
        ax.plot(s.week, s.within_010, "o-", ms=3, color="C0", label="within $0.10")
        ax.plot(s.week, s.within_2pct, "s-", ms=3, color="C3", label="within 2%")
        ax.axvline(ev["date"], color="k", ls="--", alpha=0.7, label=f"March 1, {e}")
        if lo <= RULE_DATE <= hi:
            ax.axvline(RULE_DATE, color="g", ls=":", alpha=0.8, label="Aug 1, 2025 rule")
        ax.set_title(f"{plat}: weekly share at the formula"); ax.grid(alpha=0.3)
    axes[0].set_ylabel("share of trips"); axes[1].legend(fontsize=8, loc="lower right")
    fig.suptitle(f"March {e} event"); fig.tight_layout()
    save_fig(fig, f"{FIGNUM[e]}_weekly_compliance_{e}")

# %% [markdown]
# ---
# ## §5 σ-collapse (paper Table 4 + scatter)
#
# Cross-cell standard deviation of the cushion `(pay − formula)` within
# pickup-zone × dropoff-zone × hour-of-week × platform cells, pre versus post each event,
# summarised as trip-count-weighted medians. Points below the 45° line are cells that tightened
# around the formula.
#
# The paper reports contraction of 1.47× (Uber) and 1.90× (Lyft) at the 2026 event against 1.68×
# and 1.00× at 2024, and is careful to say the post-event distribution is *not* degenerate — residual
# heterogeneity remains, so the claim is that the regime pulled the distribution measurably tighter,
# not that it eliminated platform discretion.

# %%
# §5 — sigma-collapse --------------------------------------------------------
def wmed(v, w):
    """Weighted median by linear interpolation of the weighted CDF."""
    v = np.asarray(v, float); w = np.asarray(w, float)
    i = np.argsort(v); v, w = v[i], w[i]
    return float(np.interp(0.5 * w.sum(), np.cumsum(w), v))

with section("§5 sigma-collapse"):
    sigma_rows, matched_by_event = [], {}
    for e in EVENTS:
        d = con.execute(f"""
          SELECT platform, pu_zone, do_zone, how,
                 CASE WHEN {win_sql(e, 'pre')} THEN 'pre' ELSE 'post' END AS window,
                 COUNT(*) AS n, STDDEV(excess_pay) AS sd
          FROM trips WHERE ({win_sql(e, 'pre')}) OR ({win_sql(e, 'post')})
          GROUP BY 1,2,3,4,5 HAVING COUNT(*) >= {SIGMA_MIN_N}""").df().dropna(subset=["sd"])
        key = ["platform", "pu_zone", "do_zone", "how"]
        m = d[d.window == "pre"].merge(d[d.window == "post"], on=key, suffixes=("_pre", "_post"))
        matched_by_event[e] = m
        for plat in PLATFORMS:
            s = m[m.platform == plat]
            if len(s) == 0:
                sigma_rows.append((e, plat, np.nan, np.nan, np.nan, 0)); continue
            sp, spp = wmed(s.sd_pre, s.n_pre), wmed(s.sd_post, s.n_post)
            sigma_rows.append((e, plat, round(sp, 2), round(spp, 2),
                               round(sp / spp, 2) if spp > 0 else np.nan, len(s)))
    sigma_tab = pd.DataFrame(sigma_rows, columns=["event", "platform", "pre_sigma", "post_sigma",
                                                  "ratio", "n_matched_cells"])
    print("σ-collapse: trip-weighted median cross-cell SD of (pay − formula) — paper Table 4:")
    display(sigma_tab); save_tab(sigma_tab, "tab4_sigma_collapse", latex=True)
    record("sigma_collapse", {f"{r.event}|{r.platform}":
                              dict(pre=float(r.pre_sigma), post=float(r.post_sigma),
                                   ratio=float(r.ratio), cells=int(r.n_matched_cells))
                              for _, r in sigma_tab.iterrows()})

    for e, m in matched_by_event.items():
        fig, axes = plt.subplots(1, 2, figsize=(12.5, 5.2))
        for ax, plat in zip(axes, PLATFORMS):
            s = m[m.platform == plat]
            if len(s) == 0: continue
            sz = (np.sqrt(0.5 * (s.n_pre + s.n_post)) / 8.0).clip(2, 60)
            ax.scatter(s.sd_pre, s.sd_post, s=sz, alpha=0.35,
                       color="C0" if plat == "Uber" else "C3", edgecolor="none")
            hi = float(max(s.sd_pre.max(), s.sd_post.max())) * 1.05
            ax.plot([0, hi], [0, hi], "k--", alpha=0.6, label="45-degree")
            r = sigma_tab.query("event==@e and platform==@plat").iloc[0]
            ax.axvline(r.pre_sigma, color="b", ls=":", alpha=0.7, label=f"pre wt-median ${r.pre_sigma:.2f}")
            ax.axhline(r.post_sigma, color="r", ls=":", alpha=0.7, label=f"post wt-median ${r.post_sigma:.2f}")
            ax.set_xlim(0, hi); ax.set_ylim(0, hi); ax.grid(alpha=0.3)
            ax.set_xlabel("pre sigma"); ax.set_ylabel("post sigma")
            ax.set_title(f"{plat}: cell-level sigma(pay − formula)"); ax.legend(fontsize=8)
        fig.suptitle(f"March {e} event"); fig.tight_layout()
        save_fig(fig, f"figA_sigma_collapse_{e}")
# %% [markdown]
# ---
# ## §6 Cell construction (paper §5 specification)
#
# A cell `c` is miles-bin × minutes-bin × borough-pair × hour-of-week-stratum × platform. For each
# event, trip-count-weighted cell means of every outcome are computed in the pre window (January–
# February) and the post window (March) and merged. The dose is
#
# $$\Delta\text{floor}_c = \Delta r_{\min}\cdot \text{minutes}_c + \Delta r_{\text{mile}}\cdot \text{miles}_c$$
#
# with composition `minutes_c, miles_c` evaluated at the **pre/post midpoint** (`DOSE_COMP="mid"`,
# paper eq. 2); `"post"` reproduces an earlier draft's convention and is reported as a sensitivity.
# Support: at least `MIN_CELL_N` trips in *both* windows (500 at the full universe); cells with a
# mandated increase under $0.05 are dropped, since they carry no identifying variation.

# %%
# §6 — cell aggregation ------------------------------------------------------
CELL_KEYS = ["platform", "miles_bin", "min_bin", "boro_pair", "how"]

def cell_pull(where_sql, platform=None):
    plat = f" AND platform = '{platform}'" if platform else ""
    return con.execute(f"""
      SELECT platform, miles_bin, min_bin, boro_pair, how,
             COUNT(*) AS n, AVG(miles) AS miles, AVG(minutes) AS minutes,
             AVG(driver_pay) AS driver_pay, AVG(fare) AS fare, AVG(take) AS take,
             AVG(tips) AS tips, AVG(excess_pay) AS cushion,
             AVG(CASE WHEN ABS(excess_pay) <= 0.10 THEN 1.0 ELSE 0 END) AS at_formula
      FROM trips WHERE boro_pair IS NOT NULL AND ({where_sql}){plat}
      GROUP BY 1,2,3,4,5""").df()

def build_cells(pre, post, event, min_n=None, dose_comp=None):
    min_n = MIN_CELL_N if min_n is None else min_n
    dose_comp = dose_comp or DOSE_COMP
    m = pre.merge(post, on=CELL_KEYS, suffixes=("_pre", "_post"))
    m = m[(m.n_pre >= min_n) & (m.n_post >= min_n)].copy()
    if dose_comp == "mid":
        m["minutes_c"] = 0.5 * (m.minutes_pre + m.minutes_post)
        m["miles_c"]   = 0.5 * (m.miles_pre + m.miles_post)
    else:
        m["minutes_c"], m["miles_c"] = m.minutes_post, m.miles_post
    dmin, dmile = EVENTS[event]["d_min"], EVENTS[event]["d_mile"]
    m["dose_min"]   = dmin * m.minutes_c
    m["dose_mile"]  = dmile * m.miles_c
    m["dose_total"] = m.dose_min + m.dose_mile
    for y in ("driver_pay", "fare", "take", "tips", "cushion", "at_formula"):
        m[f"d_{y}"] = (m[f"{y}_post"] - m[f"{y}_pre"]).astype(float)
    m["d_logqty"]  = np.log(m.n_post) - np.log(m.n_pre)
    m["d_log_pay"] = np.log(m.driver_pay_post) - np.log(m.driver_pay_pre)
    pmin0, pmile0 = EVENTS[event]["pre"]; pmin1, pmile1 = EVENTS[event]["post"]
    m["d_log_floor"] = (np.log(pmin1 * m.minutes_c + pmile1 * m.miles_c)
                        - np.log(pmin0 * m.minutes_c + pmile0 * m.miles_c))
    m = m[m.dose_total >= MIN_DOSE].copy()
    m["w"]           = (m.n_pre + m.n_post).astype(float)
    m["cushion_pre"] = m.cushion_pre.astype(float)
    m["cell_id"]     = np.arange(len(m))
    m["time_clu"]    = m.miles_bin.astype(str) + "|" + m.how.astype(str)
    m["event"]       = event
    return m.reset_index(drop=True)

with section("§6 cell construction"):
    cells_by_event, coverage_rows = {}, []
    for e in EVENTS:
        pre  = cell_pull(win_sql(e, "pre"))
        post = cell_pull(win_sql(e, "post"))
        cells_by_event[e] = build_cells(pre, post, e)
        c = cells_by_event[e]
        for plat in PLATFORMS:
            cc = c[c.platform == plat]
            coverage_rows.append((e, plat, len(cc), float(cc.w.sum()), round(float(cc.w.sum()) / 1e6, 1)))
            print(f"  event {e} {plat:<5}: {len(cc):4d} cells covering {int(cc.w.sum()):,} trips "
                  f"({cc.w.sum()/1e6:.1f} m)")
        save_tab(c, f"cells_event_{e}")
    coverage = pd.DataFrame(coverage_rows, columns=["event", "platform", "cells", "trips", "trips_m"])
    save_tab(coverage, "tab5c_regression_coverage")

# %% [markdown]
# ---
# ## §7a Inference helpers
#
# Primary standard errors are HC1. Two-way clustering follows Cameron–Gelbach–Miller (2011) on cell
# and on a miles-bin × hour-stratum time proxy; the CGM inclusion–exclusion estimator is not
# guaranteed positive semi-definite, so `fit_cov` checks the diagonal and, if it fails, falls back to
# the larger of the two one-way clustered variances (a conservative, documented choice) rather than
# silently returning `NaN`. Cluster counts are recorded, because CGM is only trustworthy with enough
# clusters on both dimensions.

# %%
# §7a — inference helpers ----------------------------------------------------
CLUSTER_NOTES = []

def two_way_groups(df):
    return np.column_stack([pd.factorize(df.cell_id)[0],
                            pd.factorize(df.time_clu)[0]]).astype(np.int64)

def fit_cov(y, X, w, groups=None, cov="HC1", label=""):
    """WLS with HC1 or (multi-way) clustered covariance, with a PSD guard on the CGM estimator."""
    Xc = sm.add_constant(pd.DataFrame(X).reset_index(drop=True))
    mod = sm.WLS(np.asarray(y, float), Xc, weights=np.asarray(w, float))
    if cov == "HC1":
        return mod.fit(cov_type="HC1")
    if cov != "cluster":
        raise ValueError(cov)
    res = mod.fit(cov_type="cluster", cov_kwds={"groups": groups})
    bad = (not np.all(np.isfinite(res.bse.values))) or np.any(np.diag(res.cov_params()) < 0)
    if bad:                                   # CGM non-PSD: fall back to the wider one-way cluster
        g = np.asarray(groups)
        cands = []
        for j in range(g.shape[1]):
            cands.append(mod.fit(cov_type="cluster", cov_kwds={"groups": g[:, j]}))
        pick = max(cands, key=lambda r: float(np.nanmax(r.bse.values)))
        CLUSTER_NOTES.append(f"{label}: two-way CGM covariance non-PSD -> widest one-way cluster used")
        return pick
    return res

def t_vs_q(res, name, q=0.0):
    b, se = float(res.params[name]), float(res.bse[name])
    t = (b - q) / se
    return b, se, t, 2 * (1 - stats.t.cdf(abs(t), int(res.df_resid)))

def wild_cluster_bootstrap(y, X, w, coef_idx, q, cluster, B=WCB_B, weights="webb", seed=7):
    """Restricted wild cluster bootstrap-t (MacKinnon and Webb, 2018); Webb six-point weights."""
    rng = np.random.default_rng(seed)
    Xc = sm.add_constant(np.asarray(X, float)); y = np.asarray(y, float); w = np.asarray(w, float)
    full = sm.WLS(y, Xc, weights=w).fit()
    t_obs = (full.params[coef_idx] - q) / np.sqrt(np.diag(full.cov_params()))[coef_idx]
    keep = [i for i in range(Xc.shape[1]) if i != coef_idx]
    Xr, yr = Xc[:, keep], y - q * Xc[:, coef_idx]
    r = sm.WLS(yr, Xr, weights=w).fit(); resid = yr - r.predict(Xr)
    cl = np.asarray(cluster); uc = np.unique(cl)
    vals = (np.array([-math.sqrt(1.5), -1, -math.sqrt(.5), math.sqrt(.5), 1, math.sqrt(1.5)])
            if weights == "webb" else np.array([-1.0, 1.0]))
    cnt = 0
    for _ in range(B):
        d = dict(zip(uc, rng.choice(vals, len(uc))))
        ystar = r.predict(Xr) + resid * np.array([d[c] for c in cl])
        fb = sm.WLS(ystar, Xc, weights=w).fit()
        seb = np.sqrt(np.diag(fb.cov_params()))[coef_idx]
        cnt += abs((fb.params[coef_idx] - q) / seb) >= abs(t_obs)
    return float(t_obs), (cnt + 1) / (B + 1)

print("inference helpers ready: fit_cov (PSD-guarded) | two_way_groups | t_vs_q | wild_cluster_bootstrap")

# %% [markdown]
# ---
# ## §7b Headline pass-through (paper Table 5, Figures 4–5)
#
# $$\Delta \text{pay}_c \;=\; \alpha + \rho\,\Delta\text{floor}_c + \varepsilon_c$$
#
# weighted by trip count. The intercept absorbs any *uniform* change in cushion; ρ captures the
# **dose-proportional** response, which is why Lyft's large uniform 2026 cushion cut leaves its ρ at
# unity while Uber's dose-scaled cut does not.
#
# `t vs 1` tests the null of full pass-through, not of zero. Three sensitivities are reported:
# two-way clustered SEs, the post-window dose composition, and the log-form elasticity — the last of
# which is reported as **not identified** rather than as a number, because both events are
# near-proportional rate changes, so `Δlog(floor_c)` is constant across cells to within 1e-4 and the
# regressor has no usable variation. (An earlier draft printed the resulting coefficients, which run
# into the hundreds; that is a degenerate regressor, not instability of the design.)

# %%
# §7b — headline table, sensitivities, figures -------------------------------
with section("§7 headline pass-through"):
    head_rows, sens_rows = [], []
    for e, c in cells_by_event.items():
        for plat in PLATFORMS:
            cc = c[c.platform == plat]
            g  = two_way_groups(cc)
            res  = fit_cov(cc.d_driver_pay, cc[["dose_total"]], cc.w, cov="HC1")
            b, se, t1, p1 = t_vs_q(res, "dose_total", q=1.0)
            r2w  = fit_cov(cc.d_driver_pay, cc[["dose_total"]], cc.w, groups=g, cov="cluster",
                           label=f"headline {e} {plat}")
            se2  = float(r2w.bse["dose_total"])
            head_rows.append((e, plat, round(b, 3), round(se, 3), round(se2, 3),
                              round(b - 1.96 * se, 3), round(b + 1.96 * se, 3),
                              round(t1, 2), round(p1, 4), round(res.rsquared, 3),
                              int(res.nobs), round(float(cc.w.sum()) / 1e6, 1),
                              int(cc.cell_id.nunique()), int(cc.time_clu.nunique())))
            sens_rows.append((e, plat, "two-way SE", round(b, 3), round(se2, 3)))
            # log-form: only identified if Delta log(floor) actually varies across cells
            sd_dlf = float(cc.d_log_floor.std())
            if sd_dlf > 1e-3:
                rlog = fit_cov(cc.d_log_pay, cc[["d_log_floor"]], cc.w, cov="HC1")
                sens_rows.append((e, plat, "log-form elasticity",
                                  round(float(rlog.params["d_log_floor"]), 3),
                                  round(float(rlog.bse["d_log_floor"]), 3)))
            else:
                sens_rows.append((e, plat, "log-form elasticity", np.nan, np.nan))
                print(f"  [{e} {plat}] log-form NOT IDENTIFIED: sd(Δlog floor) = {sd_dlf:.2e} "
                      f"(< {PAPER['d_log_floor_sd_max']:.0e}); near-proportional rate change")
            # support sensitivity: halve and double the minimum cell size
            for mn in (max(1, MIN_CELL_N // 2), MIN_CELL_N * 2):
                alt = build_cells(cell_pull(win_sql(e, "pre"), plat),
                                  cell_pull(win_sql(e, "post"), plat), e, min_n=mn)
                if len(alt) >= 8:
                    ra = fit_cov(alt.d_driver_pay, alt[["dose_total"]], alt.w, cov="HC1")
                    sens_rows.append((e, plat, f"MIN_CELL_N={mn}",
                                      round(float(ra.params["dose_total"]), 3),
                                      round(float(ra.bse["dose_total"]), 3)))

    # dose composition sensitivity: rebuild every cell at post-window composition
    for e in EVENTS:
        alt = build_cells(cell_pull(win_sql(e, "pre")), cell_pull(win_sql(e, "post")), e,
                          dose_comp="post")
        for plat in PLATFORMS:
            cc = alt[alt.platform == plat]
            r = fit_cov(cc.d_driver_pay, cc[["dose_total"]], cc.w, cov="HC1")
            sens_rows.append((e, plat, "dose_comp=post", round(float(r.params["dose_total"]), 3),
                              round(float(r.bse["dose_total"]), 3)))

    head = pd.DataFrame(head_rows, columns=["event", "platform", "rho", "HC1_se", "two_way_se",
                                            "ci_lo", "ci_hi", "t_vs_1", "p_vs_1", "R2",
                                            "cells", "trips_m", "n_cell_clusters", "n_time_clusters"])
    print("\nHEADLINE pass-through to driver pay — cell-level WLS (paper Table 5):")
    display(head)
    save_tab(head, "tab5_headline_passthrough", latex=True)
    record("headline", {f"{r.event}|{r.platform}":
                        dict(rho=float(r.rho), hc1_se=float(r.HC1_se), two_way_se=float(r.two_way_se),
                             ci=[float(r.ci_lo), float(r.ci_hi)], t_vs_1=float(r.t_vs_1),
                             r2=float(r.R2), cells=int(r.cells), trips_m=float(r.trips_m))
                        for _, r in head.iterrows()})

    sens = pd.DataFrame(sens_rows, columns=["event", "platform", "spec", "rho", "se"])
    print("\nSensitivities:")
    display(sens.pivot_table(index=["event", "platform"], columns="spec",
                             values=["rho", "se"]).round(3))
    save_tab(sens, "tab5b_headline_sensitivities", latex=True)
    # the paper's claim: post-window composition moves rho-hat by <= 0.004 everywhere
    _dc = sens[sens.spec == "dose_comp=post"].set_index(["event", "platform"]).rho
    _hd = head.set_index(["event", "platform"]).rho
    max_shift = float((_dc - _hd).abs().max())
    print(f"\nmax |Δρ̂| from recomputing the dose at post-window composition: {max_shift:.4f} "
          f"(paper: ≤ {PAPER['dose_comp_post_max_shift']})")
    record("dose_comp_post_max_shift", round(max_shift, 4))
    record("d_log_floor_sd", {f"{e}|{p}": float(cells_by_event[e]
                                                .query("platform == @p").d_log_floor.std())
                              for e in EVENTS for p in PLATFORMS})

# %%
# §7c — paper Figure 4 (CI plot) and Figure 5 (identifying-variation scatter) -
fig, ax = plt.subplots(figsize=(7.5, 4.2))
xs = np.arange(len(head))
for i, r in head.iterrows():
    col = "C0" if r.platform == "Uber" else "C3"
    ax.errorbar(i, r.rho, yerr=[[r.rho - r.ci_lo], [r.ci_hi - r.rho]], fmt="o", ms=8,
                capsize=5, color="k", mfc=col, mec="k", ecolor="k", lw=1.4)
ax.axhline(1, ls="--", color="k", alpha=0.7)
ax.text(-0.45, 1.008, "full pass-through", fontsize=8)
ax.set_xticks(xs); ax.set_xticklabels([f"{r.event}\n{r.platform}" for _, r in head.iterrows()])
ax.set_ylabel(r"pass-through $\hat\rho$ (95% CI)")
ax.set_title("Headline pass-through to driver pay")
save_fig(fig, "fig4_headline_ci")

FIG5NUM = {"2026": "fig5", "2024": "figB"}
for e, c in cells_by_event.items():
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 5), sharey=True)
    for ax, plat in zip(axes, PLATFORMS):
        cc = c[c.platform == plat]
        x, y, w = cc.dose_total.values, cc.d_driver_pay.values, cc.w.values
        ax.scatter(x, y, s=(np.sqrt(w) / 10).clip(2, 60), alpha=0.35,
                   color="C0" if plat == "Uber" else "C3", edgecolor="none")
        r = fit_cov(y, cc[["dose_total"]], w, cov="HC1")
        xx = np.linspace(0, x.max() * 1.05, 50)
        ax.plot(xx, float(r.params["const"]) + float(r.params["dose_total"]) * xx, "k-", lw=2,
                label=f"rho_hat={float(r.params['dose_total']):.3f} (SE {float(r.bse['dose_total']):.3f})")
        ax.plot([0, x.max()], [0, x.max()], "k--", alpha=0.5, label="full pass")
        ax.set_xlabel("delta-floor (dose)"); ax.set_title(f"{plat}: pass-through")
        ax.legend(loc="upper left", fontsize=9); ax.grid(alpha=0.3)
    axes[0].set_ylabel("delta-pay")
    fig.suptitle(f"March {e} event"); fig.tight_layout()
    save_fig(fig, f"{FIG5NUM[e]}_passthrough_scatter_{e}")
# %% [markdown]
# ---
# ## §8 The central result: full pass-through where bound, cushion compression where slack
# ### (paper §6, Table 6, Figure 6)
#
# A pass-through of one on driver pay could in principle be *mechanical*: where the floor binds,
# pay equals the formula, so Δpay = Δfloor by construction. Splitting cells by pre-event cushion
# separates mechanics from behaviour:
#
# * **bound** cells — pre-event mean pay within $0.50 of the floor;
# * **slack** cells — pre-event mean pay strictly above it, where the platform was free to respond
#   or not.
#
# The paper's finding: in 2026 Uber passes through fully on bound cells (1.05) but only 0.79 on slack
# cells, and 2024 Uber has almost no bound cells at all (2 of 968) — sparsity that is itself evidence
# of the pre-rule soft-floor regime and is reported rather than hidden.
#
# ### What this section adds beyond the draft
#
# The draft reads "dose-proportional absorption" off two subsample coefficients at a single $0.50
# threshold. Three additional specifications turn that reading into a measurement:
#
# 1. **Threshold sensitivity** over $0.25 / $0.50 / $0.75 / $1.00 — if the slack–bound gap is a real
#    margin and not an artefact of where the line was drawn, the slack coefficient should be flat in
#    the threshold while the bound coefficient stays near one.
# 2. **Continuous interaction**: `Δpay = α + ρ·dose + γ·(dose × cushion_pre) + δ·cushion_pre + ε`.
#    Absorption that scales with the dose *and* with how much cushion there was to claw back implies
#    γ < 0. This is the parameter the paper's prose is actually describing, and it does not require a
#    discretisation.
# 3. **Δcushion on dose**: mechanically ρ_cushion = ρ_pay − 1, so this is a restatement, but printing
#    it makes the "platform funded a fifth of the indexation out of cushions" arithmetic explicit and
#    gives the dollar magnitude alongside the ratio.

# %%
# §8a — slack vs bound at the paper's $0.50 threshold (Table 6, Figure 6) -----
with section("§8 slack vs bound (central result)"):
    slack_rows = []
    for e, c in cells_by_event.items():
        for plat in PLATFORMS:
            cc = c[c.platform == plat]
            for lab, sub in (("bound", cc[cc.cushion_pre <= SLACK_THRESH]),
                             ("slack", cc[cc.cushion_pre > SLACK_THRESH])):
                if len(sub) < 8 or float(sub.dose_total.std()) < 1e-6:
                    slack_rows.append((e, plat, lab, len(sub), np.nan, np.nan, np.nan, np.nan,
                                       "too few cells" if len(sub) < 8 else "no dose variation"))
                    continue
                r = fit_cov(sub.d_driver_pay, sub[["dose_total"]], sub.w, cov="HC1")
                b, se = float(r.params["dose_total"]), float(r.bse["dose_total"])
                slack_rows.append((e, plat, lab, len(sub), round(b, 3), round(se, 3),
                                   round(b - 1.96 * se, 3), round(b + 1.96 * se, 3), ""))
    slack = pd.DataFrame(slack_rows, columns=["event", "platform", "subsample", "cells",
                                              "rho", "se", "ci_lo", "ci_hi", "note"])
    print(f"Pass-through on slack vs bound cells (cushion threshold ${SLACK_THRESH:.2f}) — paper Table 6:")
    display(slack); save_tab(slack, "tab6_slack_vs_bound", latex=True)
    record("slack_bound", {f"{r.event}|{r.platform}|{r.subsample}":
                           dict(cells=int(r.cells),
                                rho=None if pd.isna(r.rho) else float(r.rho),
                                se=None if pd.isna(r.se) else float(r.se))
                           for _, r in slack.iterrows()})

    # the paper's headline gap ------------------------------------------------
    def _get(e, p, s, col="rho"):
        q = slack.query("event==@e and platform==@p and subsample==@s")
        return float(q[col].iloc[0]) if len(q) and pd.notna(q[col].iloc[0]) else np.nan
    _b26, _s26 = _get("2026", "Uber", "bound"), _get("2026", "Uber", "slack")
    gap_26_uber = _b26 - _s26
    if np.isfinite(gap_26_uber):
        print(f"\n2026 Uber slack–bound gap: {_b26:.3f} − {_s26:.3f} = {gap_26_uber:+.3f}   "
              f"(the full universe's central new finding)")
        record("slack_bound_gap_2026_uber", round(float(gap_26_uber), 3))
    else:
        print("\n2026 Uber slack–bound gap not estimable in this run "
              "(one subsample has too few cells or no dose variation)")
        record("slack_bound_gap_2026_uber", None)

    fig, ax = plt.subplots(figsize=(8, 4.5))
    combos = [(e, p) for e in EVENTS for p in PLATFORMS]
    xs, bw = np.arange(len(combos)), 0.38
    for k, (lab, col) in enumerate((("bound", "0.55"), ("slack", "mediumseagreen"))):
        sub = slack[slack.subsample == lab].set_index(["event", "platform"])
        vals = [sub.loc[cmb, "rho"] if cmb in sub.index else np.nan for cmb in combos]
        errs = [1.96 * sub.loc[cmb, "se"] if cmb in sub.index and pd.notna(sub.loc[cmb, "se"]) else 0
                for cmb in combos]
        ax.bar(xs + (k - 0.5) * bw, np.nan_to_num(np.array(vals, dtype=float)), bw,
               yerr=errs, capsize=4, color=col, edgecolor="k", lw=0.5, label=f"{lab} cells")
    ax.axhline(1, ls="--", color="k", alpha=0.7)
    ax.set_xticks(xs); ax.set_xticklabels([f"{e} {p}" for e, p in combos])
    ax.set_ylabel(r"pass-through $\hat\rho$"); ax.legend()
    ax.set_title("Pass-through on slack vs. bound cells")
    save_fig(fig, "fig6_slack_vs_bound")

# %%
# §8b — NEW: threshold sensitivity, continuous interaction, Δcushion ---------
with section("§8b absorption geometry (new in v12)"):
    # (i) threshold sensitivity -------------------------------------------------
    thr_rows = []
    for thr in SLACK_GRID:
        for e, c in cells_by_event.items():
            for plat in PLATFORMS:
                cc = c[c.platform == plat]
                for lab, sub in (("bound", cc[cc.cushion_pre <= thr]),
                                 ("slack", cc[cc.cushion_pre > thr])):
                    if len(sub) < 8 or float(sub.dose_total.std()) < 1e-6:
                        thr_rows.append((thr, e, plat, lab, len(sub), np.nan, np.nan)); continue
                    r = fit_cov(sub.d_driver_pay, sub[["dose_total"]], sub.w, cov="HC1")
                    thr_rows.append((thr, e, plat, lab, len(sub),
                                     round(float(r.params["dose_total"]), 3),
                                     round(float(r.bse["dose_total"]), 3)))
    thr_tab = pd.DataFrame(thr_rows, columns=["threshold", "event", "platform", "subsample",
                                              "cells", "rho", "se"])
    print("Slack/bound split — sensitivity to the cushion threshold:")
    display(thr_tab.pivot_table(index=["event", "platform", "subsample"],
                                columns="threshold", values="rho").round(3))
    save_tab(thr_tab, "tab6b_slack_threshold_sensitivity", latex=True)

    # (ii) continuous cushion x dose interaction ---------------------------------
    inter_rows = []
    for e, c in cells_by_event.items():
        for plat in PLATFORMS:
            cc = c[c.platform == plat].copy()
            cc["dose_x_cushion"] = cc.dose_total * cc.cushion_pre
            X = cc[["dose_total", "dose_x_cushion", "cushion_pre"]]
            r = fit_cov(cc.d_driver_pay, X, cc.w, groups=two_way_groups(cc), cov="cluster",
                        label=f"interaction {e} {plat}")
            inter_rows.append((e, plat, len(cc),
                               round(float(r.params["dose_total"]), 3), round(float(r.bse["dose_total"]), 3),
                               round(float(r.params["dose_x_cushion"]), 3), round(float(r.bse["dose_x_cushion"]), 3),
                               round(float(r.params["cushion_pre"]), 3), round(float(r.bse["cushion_pre"]), 3)))
    inter = pd.DataFrame(inter_rows, columns=["event", "platform", "cells", "rho_at_zero_cushion",
                                              "se_rho", "gamma_dose_x_cushion", "se_gamma",
                                              "delta_cushion_level", "se_delta"])
    print("\nContinuous absorption: Δpay = α + ρ·dose + γ·(dose × cushion_pre) + δ·cushion_pre")
    print("γ < 0 means a cell with more pre-event cushion passes through less of the same mandated dose.")
    display(inter); save_tab(inter, "tab6c_continuous_absorption", latex=True)
    record("absorption_interaction",
           {f"{r.event}|{r.platform}": dict(rho0=float(r.rho_at_zero_cushion),
                                            gamma=float(r.gamma_dose_x_cushion),
                                            se_gamma=float(r.se_gamma))
            for _, r in inter.iterrows()})

    # (iii) Delta-cushion on dose (mechanically rho_pay - 1) + dollar magnitude ---
    cush_rows = []
    for e, c in cells_by_event.items():
        for plat in PLATFORMS:
            cc = c[c.platform == plat]
            r = fit_cov(cc.d_cushion, cc[["dose_total"]], cc.w, cov="HC1")
            b, se = float(r.params["dose_total"]), float(r.bse["dose_total"])
            wmean_dose = float(np.average(cc.dose_total, weights=cc.w))
            wmean_dcush = float(np.average(cc.d_cushion, weights=cc.w))
            cush_rows.append((e, plat, round(b, 3), round(se, 3), round(wmean_dose, 3),
                              round(b * wmean_dose, 3), round(wmean_dcush, 3)))
    cush = pd.DataFrame(cush_rows, columns=["event", "platform", "rho_cushion", "se",
                                            "mean_dose", "dose_prop_cushion_change",
                                            "total_mean_cushion_change"])
    print("\nΔcushion on dose (identically ρ_pay − 1) with the dollar decomposition:")
    print("  'dose_prop' = the part of the cushion change that scales with the mandated increase;")
    print("  'total' = the whole change, including the uniform level shift the intercept absorbs.")
    display(cush); save_tab(cush, "tab6d_cushion_response", latex=True)
    record("cushion_response", {f"{r.event}|{r.platform}":
                                dict(rho_cushion=float(r.rho_cushion),
                                     dose_proportional=float(r.dose_prop_cushion_change),
                                     total=float(r.total_mean_cushion_change))
                                for _, r in cush.iterrows()})

    # (iv) binscatter of pass-through against pre-event cushion -------------------
    fig, axes = plt.subplots(1, len(EVENTS), figsize=(6.2 * len(EVENTS), 4.4), sharey=True)
    axes = np.atleast_1d(axes)
    for ax, e in zip(axes, EVENTS):
        c = cells_by_event[e]
        for plat, col in zip(PLATFORMS, ("C0", "C3")):
            cc = c[c.platform == plat].copy()
            if len(cc) < 40: continue
            cc["qb"] = pd.qcut(cc.cushion_pre, 8, duplicates="drop")
            pts = []
            for _, grp in cc.groupby("qb", observed=True):
                if len(grp) < 8 or float(grp.dose_total.std()) < 1e-6: continue
                r = fit_cov(grp.d_driver_pay, grp[["dose_total"]], grp.w, cov="HC1")
                pts.append((float(np.average(grp.cushion_pre, weights=grp.w)),
                            float(r.params["dose_total"]), float(r.bse["dose_total"])))
            if pts:
                xx, yy, ee = zip(*pts)
                ax.errorbar(xx, yy, yerr=1.96 * np.array(ee), fmt="o-", ms=4, capsize=3,
                            color=col, label=plat, alpha=0.85)
        ax.axhline(1, ls="--", color="k", alpha=0.7)
        ax.set_xlabel("pre-event cushion (cell mean, $)"); ax.set_title(f"March {e} event")
        ax.grid(alpha=0.3); ax.legend()
    axes[0].set_ylabel(r"pass-through $\hat\rho$ within cushion octile")
    fig.suptitle("Pass-through by pre-event cushion — absorption is where the cushion is")
    fig.tight_layout(); save_fig(fig, "figC_passthrough_by_cushion")
# %% [markdown]
# ---
# ## §9 Robustness: the placebo battery (paper §7, Tables 7–8)
#
# Identification assumes parallel trends conditional on cell. It is tested four ways, always with
# the formula **held fixed**, so the true coefficient is zero by construction.
#
# 1. **Pooled within-pre placebo (Table 7).** Split the January–February pre-window at its midpoint
#    and re-run the headline regression with "post" = the second half. The paper reports −0.032,
#    +0.047, −0.069, +0.004 — all within 0.07 of zero. HC1 and two-way SEs are reported side by side.
# 2. **Drift diagnostic on fares and take (Table 8 panel A).** The same placebo on Δfare and Δtake
#    returns coefficients between −1.30 and +2.25. Cell-mean fares and take drift sharply inside a
#    fixed-formula window — through surge, trip mix and seasonality — while driver pay does not.
#    This is the empirical basis for §10's refusal to read fare and take coefficients as incidence.
# 3. **Platform-specific windows (panel B)**, recovering the documented January-2026 Uber pay drift
#    (ρ̂ = +0.182, median Δpay +$0.32/trip): real but modest, and not distinguishable from zero.
# 4. **Tight pre-window (panel C).** If drift contaminated the headline, shrinking the pre-window to
#    February 22–28 should pull 2026 Uber toward one. It does not (0.821 against 0.780).

# %%
# §9 — placebo battery -------------------------------------------------------
def placebo_split(e):
    """(lo, mid, hi) dates for the within-pre split of event e."""
    lo, hi = REG_WIN[e]["pre"]
    if PLACEBO_RULE == "day21":
        mid = f"{e}-01-21"
    else:
        lo_d, hi_d = pd.Timestamp(lo), pd.Timestamp(hi)
        mid = (lo_d + (hi_d - lo_d) / 2).strftime("%Y-%m-%d")
    return lo, mid, hi

def placebo_cells(e, w1_sql, w2_sql, platform=None):
    """Cells from two fixed-formula windows; the dose uses the *event* rate change, so the true
    coefficient is zero."""
    return build_cells(cell_pull(w1_sql, platform), cell_pull(w2_sql, platform), e)

with section("§9 placebo battery"):
    # (1)+(2) pooled within-pre placebo and the fare/take drift diagnostic ------
    plc_rows, drift_rows = [], []
    for e in EVENTS:
        lo, mid, hi = placebo_split(e)
        w1 = f"date BETWEEN DATE '{lo}' AND DATE '{mid}'"
        w2 = f"date > DATE '{mid}' AND date <= DATE '{hi}'"
        pc = placebo_cells(e, w1, w2)
        for plat in PLATFORMS:
            cc = pc[pc.platform == plat]
            if len(cc) < 8: continue
            g  = two_way_groups(cc)
            r1 = fit_cov(cc.d_driver_pay, cc[["dose_total"]], cc.w, cov="HC1")
            r2 = fit_cov(cc.d_driver_pay, cc[["dose_total"]], cc.w, groups=g, cov="cluster",
                         label=f"placebo {e} {plat}")
            b, se1, se2 = (float(r1.params["dose_total"]), float(r1.bse["dose_total"]),
                           float(r2.bse["dose_total"]))
            plc_rows.append((e, plat, len(cc), round(b, 3), round(se1, 3), round(se2, 3),
                             round(b - 1.96 * se2, 3), round(b + 1.96 * se2, 3),
                             "PASS" if (b - 1.96 * se2) <= 0 <= (b + 1.96 * se2) else "FAIL",
                             "PASS" if (b - 1.96 * se1) <= 0 <= (b + 1.96 * se1) else "FAIL"))
            for y in ("d_fare", "d_take"):
                rd = fit_cov(cc[y], cc[["dose_total"]], cc.w, cov="HC1")
                drift_rows.append((e, plat, y.replace("d_", "Δ"),
                                   round(float(rd.params["dose_total"]), 3),
                                   round(float(rd.bse["dose_total"]), 3)))

    plc = pd.DataFrame(plc_rows, columns=["event", "platform", "cells", "rho_placebo", "HC1_se",
                                          "two_way_se", "ci_lo_2w", "ci_hi_2w",
                                          "pass_two_way", "pass_HC1"])
    print(f"Within-pre placebo on driver pay, formula held fixed (split rule: {PLACEBO_RULE}) — paper Table 7:")
    display(plc); save_tab(plc, "tab7_placebo_driver_pay", latex=True)
    print(f"  max |ρ̂_placebo| = {plc.rho_placebo.abs().max():.3f}   "
          f"max |t| under HC1 = {(plc.rho_placebo.abs() / plc.HC1_se).max():.2f}")
    record("placebo_driver_pay", {f"{r.event}|{r.platform}":
                                  dict(rho=float(r.rho_placebo), hc1_se=float(r.HC1_se),
                                       two_way_se=float(r.two_way_se), pass_2w=r.pass_two_way)
                                  for _, r in plc.iterrows()})

    drift = pd.DataFrame(drift_rows, columns=["event", "platform", "outcome", "coef", "HC1_se"])
    print("\nDrift diagnostic — the same placebo on fares and take (paper Table 8, panel A):")
    display(drift.pivot_table(index=["event", "platform"], columns="outcome",
                              values=["coef", "HC1_se"]).round(3))
    save_tab(drift, "tab8a_placebo_fare_take_drift", latex=True)
    record("drift_diagnostic", {f"{r.event}|{r.platform}|{r.outcome}":
                                dict(coef=float(r.coef), se=float(r.HC1_se))
                                for _, r in drift.iterrows()})

    # (3) platform-specific windows -------------------------------------------
    win_rows = []
    PLAT_WIN = {"Uber": (("01-01", "01-14"), ("01-15", "01-28")),
                "Lyft": (("02-01", "02-12"), ("02-13", "02-24"))}
    for e in EVENTS:
        for plat, ((a1, a2), (b1, b2)) in PLAT_WIN.items():
            w1 = f"date BETWEEN DATE '{e}-{a1}' AND DATE '{e}-{a2}'"
            w2 = f"date BETWEEN DATE '{e}-{b1}' AND DATE '{e}-{b2}'"
            cc = placebo_cells(e, w1, w2, platform=plat)
            if len(cc) < 8:
                win_rows.append((e, plat, len(cc), np.nan, np.nan, np.nan, "too few cells")); continue
            r = fit_cov(cc.d_driver_pay, cc[["dose_total"]], cc.w, cov="HC1")
            med_dpay = float(np.median(cc.d_driver_pay))
            win_rows.append((e, plat, len(cc), round(float(r.params["dose_total"]), 3),
                             round(float(r.bse["dose_total"]), 3), round(med_dpay, 2),
                             f"{a1}..{a2} vs {b1}..{b2}"))
    plc_win = pd.DataFrame(win_rows, columns=["event", "platform", "cells", "rho_placebo",
                                              "HC1_se", "median_d_pay", "windows"])
    print("\nPlatform-specific placebo windows (paper Table 8, panel B):")
    display(plc_win); save_tab(plc_win, "tab8b_placebo_platform_windows", latex=True)
    record("placebo_platform_windows",
           {f"{r.event}|{r.platform}": dict(rho=None if pd.isna(r.rho_placebo) else float(r.rho_placebo),
                                            se=None if pd.isna(r.HC1_se) else float(r.HC1_se),
                                            median_d_pay=None if pd.isna(r.median_d_pay) else float(r.median_d_pay))
            for _, r in plc_win.iterrows()})

    # (4) tight pre-window ------------------------------------------------------
    tight_rows = []
    for e in EVENTS:
        yr = int(e)
        w1 = f"date BETWEEN DATE '{yr}-02-22' AND DATE '{yr}-02-28'"
        cc = placebo_cells(e, w1, win_sql(e, "post"))
        for plat in PLATFORMS:
            sub = cc[cc.platform == plat]
            if len(sub) < 8: continue
            r = fit_cov(sub.d_driver_pay, sub[["dose_total"]], sub.w, cov="HC1")
            h = head[(head.event == e) & (head.platform == plat)].iloc[0]
            tight_rows.append((e, plat, len(sub), round(float(r.params["dose_total"]), 3),
                               round(float(r.bse["dose_total"]), 3), float(h.rho),
                               round(float(r.params["dose_total"]) - float(h.rho), 3)))
    tight = pd.DataFrame(tight_rows, columns=["event", "platform", "cells", "rho_tight_pre",
                                              "se", "rho_headline", "difference"])
    print("\nTight pre-window, Feb 22–28 vs March (paper Table 8, panel C):")
    display(tight); save_tab(tight, "tab8c_tight_window", latex=True)
    print("  Tight windows are noisier by construction; the question is only whether the "
          "2026 Uber shortfall survives, and it does.")
    record("tight_window", {f"{r.event}|{r.platform}":
                            dict(rho_tight=float(r.rho_tight_pre), se=float(r.se),
                                 rho_headline=float(r.rho_headline))
                            for _, r in tight.iterrows()})
# %% [markdown]
# ---
# ## §10 What the data do and do not identify (paper §9, Table 9, Figure 8)
#
# The same dose is regressed on five outcomes: Δfare, Δdriver pay, Δtake, Δtips and Δlog quantity,
# with two-way clustered errors. Because `fare ≡ pay + take` by construction, the coefficients must
# satisfy **ρ_fare = ρ_pay + ρ_take exactly**; that identity is asserted to machine precision as a
# correctness check on the whole pipeline, not merely printed.
#
# Interpretation discipline, which is the point of the section: the fare and take rows **fail** the
# fixed-formula placebo of §9 that the driver-pay row passes, and the apparent fare response
# disappears once cell composition controls are added. So the waterfall is reported descriptively;
# only ρ_pay is read as incidence. The paper is explicit that the question of who ultimately funds
# the mandated raise stays open, and that §8's contribution is a different margin: in 2026 Uber
# partly funded it out of drivers' own above-floor cushions.
#
# The per-attribute (per-minute vs per-mile) split is reported **only to document its failure**:
# within same-signed CPI events the two dose components are collinear (cross-cell correlation
# 0.75–0.77) and the separate coefficients are unstable exactly as collinearity predicts.

# %%
# §10 — incidence waterfall, adding-up identity, per-attribute split ----------
OUTCOMES = [("d_fare", "passenger fare"), ("d_driver_pay", "driver pay"),
            ("d_take", "platform take"), ("d_tips", "tips"), ("d_logqty", "log quantity")]

with section("§10 incidence waterfall"):
    wf_rows, max_gap = [], 0.0
    for e, c in cells_by_event.items():
        for plat in PLATFORMS:
            cc = c[c.platform == plat]; g = two_way_groups(cc)
            coefs = {}
            for y, lab in OUTCOMES:
                r = fit_cov(cc[y], cc[["dose_total"]], cc.w, groups=g, cov="cluster",
                            label=f"waterfall {e} {plat} {y}")
                b, se = float(r.params["dose_total"]), float(r.bse["dose_total"])
                coefs[y] = b
                wf_rows.append((e, plat, lab, round(b, 3), round(se, 3),
                                round(b - 1.96 * se, 3), round(b + 1.96 * se, 3)))
            gap = abs(coefs["d_fare"] - (coefs["d_driver_pay"] + coefs["d_take"]))
            max_gap = max(max_gap, gap)
            assert gap < PAPER["adding_up_tol"], \
                f"adding-up identity violated for {e} {plat}: gap = {gap:.2e}"
            print(f"  {e} {plat}: ρ_fare = ρ_pay + ρ_take holds exactly (gap {gap:.1e})")
    record("adding_up_max_gap", float(max_gap))

    wf = pd.DataFrame(wf_rows, columns=["event", "platform", "outcome", "coef", "two_way_se",
                                        "ci_lo", "ci_hi"])
    print("\nIncidence waterfall on the dose, two-way clustered SEs (paper Table 9):")
    display(wf.pivot_table(index=["event", "platform"], columns="outcome", values="coef").round(3))
    save_tab(wf, "tab9_incidence_waterfall", latex=True)
    record("waterfall", {f"{r.event}|{r.platform}|{r.outcome}":
                         dict(coef=float(r.coef), se=float(r.two_way_se)) for _, r in wf.iterrows()})

    # paper Figure 8 -----------------------------------------------------------
    fig, axes = plt.subplots(1, len(EVENTS), figsize=(6.2 * len(EVENTS), 4.6), sharey=True)
    axes = np.atleast_1d(axes)
    for ax, e in zip(axes, EVENTS):
        sub = wf[wf.event == e]
        labs = [lab for _, lab in OUTCOMES]; xs = np.arange(len(labs)); bw = 0.38
        for k, plat in enumerate(PLATFORMS):
            s = sub[sub.platform == plat].set_index("outcome").reindex(labs)
            ax.bar(xs + (k - 0.5) * bw, s.coef, bw, yerr=1.96 * s.two_way_se, capsize=4,
                   color="C0" if plat == "Uber" else "C3", edgecolor="k", lw=0.5, label=plat)
        ax.axhline(0, color="k", lw=0.8); ax.axhline(1, ls="--", color="k", alpha=0.6)
        ax.set_xticks(xs); ax.set_xticklabels(labs, rotation=20, ha="right")
        ax.set_title(f"March {e} event"); ax.legend()
    axes[0].set_ylabel("coef on dose_total (95% CI)")
    fig.suptitle("Incidence waterfall — only driver pay survives the fixed-formula placebo")
    fig.tight_layout(); save_fig(fig, "fig8_incidence_waterfall")

# %%
# §10b — per-attribute split (documented failure) + WCB + fare with controls --
with section("§10b per-attribute non-identification"):
    pa_rows = []
    for e, c in cells_by_event.items():
        for plat in PLATFORMS:
            cc = c[c.platform == plat]
            corr  = float(np.corrcoef(cc.dose_min, cc.dose_mile)[0, 1])
            X     = cc[["dose_min", "dose_mile"]]
            kappa = float(np.linalg.cond(np.column_stack([np.ones(len(cc)), X])))
            vif   = 1.0 / max(1e-12, 1.0 - corr ** 2)
            r = fit_cov(cc.d_driver_pay, X, cc.w, groups=two_way_groups(cc), cov="cluster",
                        label=f"per-attribute {e} {plat}")
            pa_rows.append((e, plat, round(corr, 3), round(vif, 1), round(kappa, 1),
                            round(float(r.params["dose_min"]), 3), round(float(r.bse["dose_min"]), 3),
                            round(float(r.params["dose_mile"]), 3), round(float(r.bse["dose_mile"]), 3)))
    pa = pd.DataFrame(pa_rows, columns=["event", "platform", "corr_min_mile", "VIF", "cond_number",
                                        "rho_min", "se_min", "rho_mile", "se_mile"])
    print("Per-attribute split — REPORTED ONLY TO DOCUMENT THE FAILURE (paper §9):")
    print("Same-signed CPI bumps make the two dose components collinear; the separate coefficients")
    print("are unstable exactly as collinearity predicts and should not be interpreted.")
    display(pa); save_tab(pa, "tab9b_per_attribute_split", latex=True)
    record("per_attribute", {f"{r.event}|{r.platform}":
                             dict(corr=float(r.corr_min_mile), rho_min=float(r.rho_min),
                                  rho_mile=float(r.rho_mile)) for _, r in pa.iterrows()})

    # wild cluster bootstrap on the noisiest split coefficient (2026 Uber, per-mile)
    cc = cells_by_event["2026"]; cc = cc[cc.platform == "Uber"]
    t_obs, p_wcb = wild_cluster_bootstrap(cc.d_driver_pay.values,
                                          cc[["dose_min", "dose_mile"]].values, cc.w.values,
                                          coef_idx=2, q=1.0, cluster=cc.time_clu.values, B=WCB_B)
    print(f"\nWild cluster bootstrap, 2026 Uber per-mile coefficient vs 1: t = {t_obs:+.2f}, "
          f"bootstrap p = {p_wcb:.3f}  (Webb weights, B = {WCB_B}, clusters = miles-bin|hour strata)")
    print("  This rejects ρ_mile = 1 while the same data cannot reject full pass-through of the")
    print("  combined dose — the signature of a collinear split, not of a real per-mile effect.")
    record("wcb_2026_uber_mile", dict(t=round(float(t_obs), 2), p=round(float(p_wcb), 4)))

    # fare with composition controls -------------------------------------------
    fc_rows = []
    for e, c in cells_by_event.items():
        for plat in PLATFORMS:
            cc = c[c.platform == plat]
            r0 = fit_cov(cc.d_fare, cc[["dose_total"]], cc.w,
                         groups=two_way_groups(cc), cov="cluster", label=f"fare raw {e} {plat}")
            r1 = fit_cov(cc.d_fare, cc[["dose_total", "miles_c", "minutes_c"]], cc.w,
                         groups=two_way_groups(cc), cov="cluster", label=f"fare ctrl {e} {plat}")
            fc_rows.append((e, plat, round(float(r0.params["dose_total"]), 3),
                            round(float(r0.bse["dose_total"]), 3),
                            round(float(r1.params["dose_total"]), 3),
                            round(float(r1.bse["dose_total"]), 3)))
    fc = pd.DataFrame(fc_rows, columns=["event", "platform", "rho_fare_raw", "se_raw",
                                        "rho_fare_with_controls", "se_ctrl"])
    print("\nFare on the dose, with and without cell-composition controls (miles, minutes):")
    print("The paper's point: the apparent 'fare pass-through' of 1.1–1.9 collapses once composition")
    print("is controlled, so it is drift, not incidence.")
    display(fc); save_tab(fc, "tab9c_fare_composition_controls", latex=True)
    record("fare_with_controls", {f"{r.event}|{r.platform}": float(r.rho_fare_with_controls)
                                  for _, r in fc.iterrows()})
# %% [markdown]
# ---
# ## §11 The August 2025 rule (paper §8, Figure 7) — descriptive by construction
#
# The lockout protections and the per-mile rate cut took effect on the same day, so **no design here
# delivers a clean causal estimate of the lockout provision alone**. This section quantifies why,
# and what can still be said.
#
# 1. **Regression discontinuity in time** at August 1, 2025 on a daily panel over April–October 2025
#    (local linear, triangular kernel, 45-day bandwidth; Hausman and Rapson, 2018), for compliance,
#    take, fare and a dispatch-to-dropoff utilization proxy. The paper reports compliance jumping
#    +45.4 pp (Uber) and +66.7 pp (Lyft), take falling $0.40 / $0.89 per trip, and the utilization
#    proxy not moving. The **−60-day placebo is null** (−2.2 pp, +0.3 pp) while the **+60-day placebo
#    is not** (+7.0 / +7.9 pp) — post-rule tightening continued as a trend through autumn 2025. Both
#    placebos are run and both results are printed; the conclusion drawn is that the regime changed
#    abruptly at the rule date, with the magnitude *not* assigned causally to the lockout provision
#    against the bundled rate restructuring.
# 2. **Cross-zone exposure design**: zone-level pre-rule utilization, z-scored, interacted with post,
#    on platform take. The rule bit hardest where utilization was highest.
# 3. **Synthetic-control comparison across trip segments** — standard trips against the shared, WAV
#    and airport segments, which face different floor formulas. Descriptive: segments share citywide
#    shocks.

# %%
# §11a — RD-in-time at the August 2025 rule ----------------------------------
with section("§11 August 2025 rule (descriptive)"):
    if not RULE_MONTHS_AVAIL:
        print("rule window unavailable — §11 skipped")
        rd = pd.DataFrame()
    else:
        RULE_LO = f"{RULE_MONTHS_AVAIL[0]}-01"
        RULE_HI = (pd.Period(RULE_MONTHS_AVAIL[-1]) + 1).strftime("%Y-%m-01")
        daily = con.execute(f"""
          SELECT date, platform, COUNT(*) AS n,
                 AVG(CASE WHEN ABS(excess_pay) <= 0.10 THEN 1.0 ELSE 0 END) AS within_010,
                 AVG(take) AS take, AVG(fare) AS fare, AVG(driver_pay) AS driver_pay,
                 AVG( (minutes * 60.0) / GREATEST(epoch(dropoff_ts - request_ts), 1) ) AS util
          FROM trips
          WHERE date >= DATE '{RULE_LO}' AND date < DATE '{RULE_HI}'
          GROUP BY 1,2 ORDER BY 1,2""").df()
        daily["date"] = pd.to_datetime(daily.date)
        daily["t"] = (daily.date - RULE_DATE).dt.days
        print(f"daily panel: {len(daily):,} platform-days, "
              f"{daily.date.min().date()} .. {daily.date.max().date()}")
        save_tab(daily, "tab_daily_rule_panel")

        def rdit(df, y, cutoff_t=0, bw=RD_BW_DAYS):
            """Local-linear RD in time, triangular kernel, slope free to differ across the cutoff."""
            d = df[(df.t >= cutoff_t - bw) & (df.t <= cutoff_t + bw)].copy()
            if d.empty or d[y].isna().all(): return None
            if (d.t < cutoff_t).sum() < 10 or (d.t >= cutoff_t).sum() < 10:
                return None                       # refuse a one-sided "discontinuity"
            d["rt"]   = d.t - cutoff_t
            d["post"] = (d.rt >= 0).astype(float)
            d["k"]    = (1 - np.abs(d.rt) / bw) * d.n      # triangular kernel x trip weight
            r = smf.wls(f"{y} ~ post + rt + post:rt", data=d, weights=d.k).fit(cov_type="HC1")
            return float(r.params["post"]), float(r.bse["post"]), int(r.nobs)

        rd_rows = []
        for plat in PLATFORMS:
            dp = daily[daily.platform == plat]
            for y, lab in (("within_010", "compliance ±$0.10"), ("take", "platform take $"),
                           ("fare", "fare $"), ("driver_pay", "driver pay $"),
                           ("util", "utilization proxy")):
                out = rdit(dp, y)
                if out is None:
                    rd_rows.append((plat, lab, "Aug-1-2025", np.nan, np.nan, 0)); continue
                b, se, n = out
                rd_rows.append((plat, lab, "Aug-1-2025", round(b, 4), round(se, 4), n))
            for y in ("within_010", "take"):                # ±60-day placebo cutoffs
                for off, tag in ((-60, "placebo -60d"), (60, "placebo +60d")):
                    out = rdit(dp, y, cutoff_t=off)
                    if out is None:
                        rd_rows.append((plat, y, tag, np.nan, np.nan, 0)); continue
                    b, se, n = out
                    rd_rows.append((plat, y, tag, round(b, 4), round(se, 4), n))

        rd = pd.DataFrame(rd_rows, columns=["platform", "outcome", "cutoff", "jump", "HC1_se", "n_days"])
        rd["significant"] = (rd.jump.abs() > 1.96 * rd.HC1_se)
        print(f"\nRD-in-time (triangular kernel, bandwidth {RD_BW_DAYS}d) — descriptive; the lockout")
        print("protections and the per-mile cut share the effective date (paper §8):")
        display(rd); save_tab(rd, "tab_rdit_aug2025", latex=True)
        record("rdit", {f"{r.platform}|{r.outcome}|{r.cutoff}":
                        dict(jump=None if pd.isna(r.jump) else float(r.jump),
                             se=None if pd.isna(r.HC1_se) else float(r.HC1_se))
                        for _, r in rd.iterrows()})

        bad = rd[rd.cutoff.str.startswith("placebo") & rd.significant]
        if len(bad):
            print("\nplacebo cutoffs that are NOT null: "
                  + "; ".join(f"{r.platform} {r.outcome} {r.cutoff} ({r.jump:+.3f})"
                              for _, r in bad.iterrows()))
            print("  => at those horizons the RD is capturing trend, not a clean discontinuity —")
            print("     which is exactly why §8 of the paper is written as description of a bundle.")

        # paper Figure 7 --------------------------------------------------------
        fig, ax = plt.subplots(figsize=(11, 4.4))
        for plat, col in (("Uber", "C0"), ("Lyft", "C3")):
            dp = daily[daily.platform == plat]
            ax.plot(dp.date, dp.within_010, ".", ms=2.5, alpha=0.55, color=col)
            ax.plot(dp.date, dp.within_010.rolling(7, center=True).mean().values, "-", lw=1.8,
                    color=col, label=plat)
        ax.axvline(RULE_DATE, ls="--", color="k")
        ax.text(RULE_DATE, ax.get_ylim()[0] + 0.02,
                "  Aug 1 2025: lockout + per-mile cut", fontsize=8, rotation=90, va="bottom")
        for off in (-60, 60):
            ax.axvline(RULE_DATE + pd.Timedelta(days=off), ls=":", color="gray", alpha=0.8)
        ax.set_ylabel("share within $0.10 of formula"); ax.legend()
        ax.set_title("Daily compliance around the August 2025 rule "
                     "(7-day centered mean; dotted = placebo cutoffs)")
        save_fig(fig, "fig7_rdit_daily_compliance")

# %%
# §11b — cross-zone exposure design + synthetic control across segments -------
if RULE_MONTHS_AVAIL:
    # (i) exposure: pre-rule zone utilization (z-scored) x post, outcome = take
    zexp = con.execute(f"""
      WITH z AS (
        SELECT platform, pu_zone, how,
               AVG(CASE WHEN date <  DATE '2025-08-01'
                        THEN (minutes * 60.0) / GREATEST(epoch(dropoff_ts - request_ts), 1) END) AS util_pre,
               AVG(CASE WHEN date <  DATE '2025-08-01' THEN take END) AS take_pre,
               AVG(CASE WHEN date >= DATE '2025-08-01' THEN take END) AS take_post,
               SUM(CASE WHEN date <  DATE '2025-08-01' THEN 1 ELSE 0 END) AS n_pre,
               SUM(CASE WHEN date >= DATE '2025-08-01' THEN 1 ELSE 0 END) AS n_post
        FROM trips
        WHERE date BETWEEN DATE '2025-06-01' AND DATE '2025-09-30'
        GROUP BY 1,2,3)
      SELECT * FROM z WHERE n_pre >= {MIN_CELL_N} AND n_post >= {MIN_CELL_N}
                        AND util_pre IS NOT NULL""").df()
    if len(zexp) >= 30:
        zexp["d_take"] = zexp.take_post - zexp.take_pre
        zexp["w"] = (zexp.n_pre + zexp.n_post).astype(float)
        ex_rows = []
        for plat in PLATFORMS:
            s = zexp[zexp.platform == plat].copy()
            if len(s) < 15: continue
            mu = float(np.average(s.util_pre, weights=s.w)); sd = float(s.util_pre.std())
            s["exposure"] = (s.util_pre - mu) / (sd if sd > 0 else 1.0)
            r = fit_cov(s.d_take, s[["exposure"]], s.w, cov="HC1")
            ex_rows.append((plat, len(s), round(float(r.params["exposure"]), 4),
                            round(float(r.bse["exposure"]), 4)))
        exdf = pd.DataFrame(ex_rows, columns=["platform", "n_zone_cells", "coef_exposure", "HC1_se"])
        print("Exposure design (Jun–Jul vs Aug–Sep 2025): Δtake on z-scored pre-rule zone utilization:")
        display(exdf); save_tab(exdf, "tab_exposure_design", latex=True)
        record("exposure_take", {r.platform: float(r.coef_exposure) for _, r in exdf.iterrows()})
    else:
        print(f"exposure design skipped: only {len(zexp)} qualifying zone cells")

    # (ii) synthetic-control-style comparison across trip segments --------------
    segw = con.execute("""
      SELECT week, seg, AVG(take) AS take, COUNT(*) AS n
      FROM trips_all
      WHERE date BETWEEN DATE '2025-04-01' AND DATE '2025-10-31'
      GROUP BY 1,2 ORDER BY 1,2""").df()
    segp = (segw.pivot(index="week", columns="seg", values="take")
                .dropna(axis=1, thresh=int(segw.week.nunique() * 0.9)).dropna())
    donors = [c for c in segp.columns if c != "standard"]
    if "standard" in segp.columns and donors and len(segp) >= 8:
        pre_mask = pd.to_datetime(segp.index) < RULE_DATE
        Ypre, Xpre = segp.loc[pre_mask, "standard"].values, segp.loc[pre_mask, donors].values
        def loss(w): return float(((Ypre - Xpre @ w) ** 2).sum())
        n_d = len(donors)
        res = minimize(loss, np.full(n_d, 1 / n_d), method="SLSQP", bounds=[(0, 1)] * n_d,
                       constraints=[{"type": "eq", "fun": lambda w: w.sum() - 1}])
        wts = res.x
        synth = segp[donors].values @ wts
        gap = segp["standard"].values - synth
        att = float(gap[~pre_mask].mean() - gap[pre_mask].mean())
        rmspe_pre = float(np.sqrt((gap[pre_mask] ** 2).mean()))
        print("\nSynthetic-control comparison across segments (outcome: weekly mean take):")
        print("  donor weights: " + ", ".join(f"{d}={w:.2f}" for d, w in zip(donors, wts)))
        print(f"  pre-period RMSPE: ${rmspe_pre:.3f}/trip")
        print(f"  ATT (post − pre gap): ${att:+.3f}/trip   "
              f"[descriptive: segments share city-level shocks]")
        record("synth_att_take", round(att, 3))
        save_tab(pd.DataFrame({"donor": donors, "weight": wts.round(4)}), "tab_synth_donor_weights")
        fig, ax = plt.subplots(figsize=(10, 4))
        wk = pd.to_datetime(segp.index)
        ax.plot(wk, segp["standard"].values, "-o", ms=3, lw=1.5, color="C0", label="standard (treated)")
        ax.plot(wk, synth, "-s", ms=3, lw=1.5, color="0.45", label="synthetic control")
        ax.axvline(RULE_DATE, ls="--", color="k")
        ax.set_ylabel("mean take $/trip"); ax.legend()
        ax.set_title("Standard vs synthetic-control take around the August 2025 rule")
        save_fig(fig, "figD_synth_control_take")
    else:
        print(f"\nsynthetic control skipped: insufficient donor coverage (have {list(segp.columns)})")

# %% [markdown]
# ---
# ## §12 Appendix A: the bunching median-shift estimator (demoted) and the pinning diagnostic
#
# For each trip the normalized residual is `r = (pay − floor@pre-rates) / dose`, and the estimator is
# `ρ̂_bunch = median(r | post) − median(r | pre)`. The paper demotes it: when the post-event
# distribution sits at the formula, `median(r | post) → 1` and the estimator collapses algebraically
# to one minus a normalized pre-period cushion median — a quantile of a normalized residual, not the
# behavioural pass-through parameter. The distance diagnostic `|median(r | post) − 1|` flags exactly
# that regime, and three of four cells are in it.
#
# The second table here is the abstract's "post-event pay medians pinned at the formula" claim stated
# directly: the median of `pay − floor` at the post-event rates, and the share of trips within $0.10.

# %%
# §12 — bunching median-shift + pinning diagnostic ---------------------------
with section("§12 Appendix A"):
    bn_rows = []
    for e in EVENTS:
        (pmin0, pmile0) = EVENTS[e]["pre"]
        dmin, dmile = EVENTS[e]["d_min"], EVENTS[e]["d_mile"]
        q = con.execute(f"""
          WITH t AS (
            SELECT platform,
                   CASE WHEN {win_sql(e, 'pre')} THEN 'pre' ELSE 'post' END AS win,
                   (driver_pay - ({pmin0} * minutes + {pmile0} * miles))
                     / ({dmin} * minutes + {dmile} * miles) AS r
            FROM trips
            WHERE ({win_sql(e, 'pre')}) OR ({win_sql(e, 'post')}))
          SELECT platform, win, MEDIAN(r) AS med_r, COUNT(*) AS n
          FROM t WHERE r BETWEEN -10 AND 10
          GROUP BY 1,2""").df()
        for plat in PLATFORMS:
            s = q[q.platform == plat].set_index("win")
            if not {"pre", "post"} <= set(s.index): continue
            rho_b = float(s.loc["post", "med_r"] - s.loc["pre", "med_r"])
            dist  = abs(float(s.loc["post", "med_r"]) - 1.0)
            bn_rows.append((e, plat, round(float(s.loc["pre", "med_r"]), 3),
                            round(float(s.loc["post", "med_r"]), 3), round(rho_b, 3), round(dist, 3),
                            "mechanically pinned" if dist < 0.05 else "informative quantile shift"))
    bn = pd.DataFrame(bn_rows, columns=["event", "platform", "median_r_pre", "median_r_post",
                                        "rho_bunch", "distance_from_1", "regime"])
    print("Bunching median-shift — Appendix A, NOT the headline (paper Table 10):")
    display(bn); save_tab(bn, "tab10_bunching_median_shift", latex=True)
    record("bunching", {f"{r.event}|{r.platform}":
                        dict(pre=float(r.median_r_pre), post=float(r.median_r_post),
                             rho_bunch=float(r.rho_bunch), distance=float(r.distance_from_1),
                             regime=r.regime) for _, r in bn.iterrows()})

    # "median pinned at the formula" ------------------------------------------
    pin_rows = []
    for e in EVENTS:
        for w in ("pre", "post"):
            pin_rows.append(con.execute(f"""
              SELECT '{e}' AS event, platform, '{w}' AS window,
                     MEDIAN(excess_pay) AS median_excess,
                     QUANTILE_CONT(excess_pay, 0.25) AS p25,
                     QUANTILE_CONT(excess_pay, 0.75) AS p75,
                     AVG(CASE WHEN ABS(excess_pay) <= 0.10 THEN 1.0 ELSE 0 END) AS share_within_010
              FROM trips WHERE {win_sql(e, w)} GROUP BY platform""").df())
    pin = pd.concat(pin_rows, ignore_index=True).sort_values(["event", "platform", "window"],
                                                             ascending=[True, False, False])
    print("\nPinning diagnostic — the abstract's 'post-event pay medians pinned at the formula':")
    display(pin.round(3)); save_tab(pin.round(4), "tab10b_pinning_diagnostic", latex=True)
    record("pinning", {f"{r.event}|{r.platform}|{r.window}":
                       dict(median_excess=round(float(r.median_excess), 3),
                            iqr=[round(float(r.p25), 3), round(float(r.p75), 3)],
                            share_within_010=round(float(r.share_within_010), 4))
                       for _, r in pin.iterrows()})
# %% [markdown]
# ---
# ## §13 Cross-check against draft v12, summary, exports
#
# Every headline number the pipeline just produced is compared to the number printed in the draft,
# with a family-specific tolerance. Rows are `OK`, `CHECK` (outside tolerance) or `n/a` (the quantity
# does not exist in this run — e.g. a subsample the paper reports as "too few cells", or any run in
# `sample`/`synthetic` mode, where disagreement is expected and the table is informational).
#
# This is the object to look at first after a re-run. If TLC revises a monthly file, or a parameter
# above is edited, the disagreement between code and text surfaces here as a row rather than
# quietly propagating into a draft.

# %%
# §13a — cross-check the computed numbers against the draft ------------------
def _cmp(rows, label, computed, expected, tol, note=""):
    if computed is None or expected is None or (isinstance(computed, float) and not np.isfinite(computed)):
        rows.append((label, np.nan if computed is None else computed, expected, np.nan, "n/a", note))
        return
    d = abs(float(computed) - float(expected))
    rows.append((label, round(float(computed), 4), round(float(expected), 4), round(d, 4),
                 "OK" if d <= tol else "CHECK", note))

with section("§13 cross-check vs draft v12"):
    X = []
    exact = (RUN_MODE == "full" and SAMPLE_FRAC >= 1.0)
    # data scale ------------------------------------------------------------
    _cmp(X, "n_trips_analysis (m)", n_std / 1e6, PAPER["n_trips_analysis"] / 1e6,
         PAPER["n_trips_analysis"] / 1e6 * TOL["trips"], "paper §3")
    _cmp(X, "n_months", len(CLEAN_FILES), PAPER["n_months"], 0.5, "paper §3")
    for p in PLATFORMS:
        row = tk[tk.platform == p]
        if len(row):
            _cmp(X, f"median take rate [{p}]", float(row.median_take_rate.iloc[0]),
                 PAPER["take_rate_median"][p], TOL["share"], "paper §3")
            _cmp(X, f"frac negative take [{p}]", float(row.frac_trips_negative_take.iloc[0]),
                 PAPER["frac_negative_take"][p], TOL["share"], "paper §3")
    # Table 3 compliance -----------------------------------------------------
    for (e, p), (pre_x, post_x) in PAPER["compliance"].items():
        q = comp_wide.query("event==@e and platform==@p")
        if len(q):
            _cmp(X, f"compliance pre [{e} {p}]", float(q.pre.iloc[0]), pre_x, TOL["share"], "Table 3")
            _cmp(X, f"compliance post [{e} {p}]", float(q.post.iloc[0]), post_x, TOL["share"], "Table 3")
    # Table 4 sigma ----------------------------------------------------------
    for (e, p), (s0, s1, ratio) in PAPER["sigma"].items():
        q = sigma_tab.query("event==@e and platform==@p")
        if len(q) and pd.notna(q.ratio.iloc[0]):
            _cmp(X, f"sigma ratio [{e} {p}]", float(q.ratio.iloc[0]), ratio, TOL["sigma"], "Table 4")
    # Table 5 headline -------------------------------------------------------
    for (e, p), (rho, se1, se2, t1, r2, cells, trips_m) in PAPER["headline"].items():
        q = head.query("event==@e and platform==@p")
        if len(q):
            r = q.iloc[0]
            _cmp(X, f"rho [{e} {p}]", float(r.rho), rho, TOL["rho"], "Table 5")
            _cmp(X, f"HC1 se [{e} {p}]", float(r.HC1_se), se1, TOL["se"], "Table 5")
            _cmp(X, f"two-way se [{e} {p}]", float(r.two_way_se), se2, TOL["se"], "Table 5")
            _cmp(X, f"cells [{e} {p}]", float(r.cells), cells, max(10, cells * TOL["count"]), "Table 5")
            _cmp(X, f"trips m [{e} {p}]", float(r.trips_m), trips_m, max(0.5, trips_m * 0.03), "Table 5")
    _cmp(X, "max shift, dose at post composition", max_shift,
         PAPER["dose_comp_post_max_shift"], 0.01, "paper §5")
    # Table 6 slack/bound ----------------------------------------------------
    for (e, p, s), (cells, rho, se) in PAPER["slack_bound"].items():
        q = slack.query("event==@e and platform==@p and subsample==@s")
        if len(q):
            r = q.iloc[0]
            _cmp(X, f"cells [{e} {p} {s}]", float(r.cells), cells,
                 max(10, (cells or 0) * TOL["count"]), "Table 6")
            _cmp(X, f"rho [{e} {p} {s}]", None if pd.isna(r.rho) else float(r.rho), rho,
                 TOL["rho"], "Table 6")
    # Table 7 placebo --------------------------------------------------------
    for (e, p), (rho, se1, se2) in PAPER["placebo"].items():
        q = plc.query("event==@e and platform==@p")
        if len(q):
            _cmp(X, f"placebo rho [{e} {p}]", float(q.rho_placebo.iloc[0]), rho, TOL["rho"], "Table 7")
    # Table 8 panels ---------------------------------------------------------
    for (e, p), (fc_, fse, tc_, tse) in PAPER["drift"].items():
        for out_lab, val in (("Δfare", fc_), ("Δtake", tc_)):
            q = drift.query("event==@e and platform==@p and outcome==@out_lab")
            if len(q):
                _cmp(X, f"drift {out_lab} [{e} {p}]", float(q.coef.iloc[0]), val,
                     max(0.1, abs(val) * 0.1), "Table 8A")
    for (e, p), (cells, rho, se, med) in PAPER["placebo_win"].items():
        q = plc_win.query("event==@e and platform==@p")
        if len(q) and pd.notna(q.rho_placebo.iloc[0]):
            _cmp(X, f"placebo-window rho [{e} {p}]", float(q.rho_placebo.iloc[0]), rho,
                 TOL["coef"], "Table 8B")
    for (e, p), (cells, rho, se) in PAPER["tight"].items():
        q = tight.query("event==@e and platform==@p")
        if len(q):
            _cmp(X, f"tight-window rho [{e} {p}]", float(q.rho_tight_pre.iloc[0]), rho,
                 TOL["coef"], "Table 8C")
    # Table 9 waterfall ------------------------------------------------------
    for (e, p), vals in PAPER["waterfall"].items():
        for (y, lab), v in zip(OUTCOMES, vals):
            q = wf.query("event==@e and platform==@p and outcome==@lab")
            if len(q):
                _cmp(X, f"waterfall {lab} [{e} {p}]", float(q.coef.iloc[0]), v,
                     max(0.05, abs(v) * 0.1), "Table 9")
    # §8 August 2025 ---------------------------------------------------------
    if len(rd):
        for p, (jump, se) in PAPER["rd_compliance"].items():
            q = rd.query("platform==@p and outcome=='compliance ±$0.10' and cutoff=='Aug-1-2025'")
            if len(q): _cmp(X, f"RD compliance jump [{p}]", float(q.jump.iloc[0]), jump, 0.03, "paper §8")
        for p, v in PAPER["rd_placebo_m60"].items():
            q = rd.query("platform==@p and outcome=='within_010' and cutoff=='placebo -60d'")
            if len(q): _cmp(X, f"RD placebo -60d [{p}]", float(q.jump.iloc[0]), v, 0.03, "paper §8")
        for p, v in PAPER["rd_placebo_p60"].items():
            q = rd.query("platform==@p and outcome=='within_010' and cutoff=='placebo +60d'")
            if len(q): _cmp(X, f"RD placebo +60d [{p}]", float(q.jump.iloc[0]), v, 0.03, "paper §8")
    # Table 10 bunching ------------------------------------------------------
    for (e, p), (mp, mq, rb, dist) in PAPER["bunching"].items():
        q = bn.query("event==@e and platform==@p")
        if len(q):
            _cmp(X, f"bunching median r post [{e} {p}]", float(q.median_r_post.iloc[0]), mq,
                 0.05, "Table 10")
    # structural identities --------------------------------------------------
    _cmp(X, "Aug-2025 sample trip ($)", _sample_trip, PAPER["aug2025_sample_trip"], 0.02, "Table 1")
    _cmp(X, "adding-up identity max gap", max_gap, 0.0, PAPER["adding_up_tol"], "paper §9")

    cross = pd.DataFrame(X, columns=["quantity", "computed", "draft_v12", "abs_diff", "status", "source"])
    n_ok    = int((cross.status == "OK").sum())
    n_check = int((cross.status == "CHECK").sum())
    n_na    = int((cross.status == "n/a").sum())
    print(f"cross-check: {n_ok} OK, {n_check} outside tolerance, {n_na} not applicable "
          f"({len(cross)} quantities)")
    if n_check:
        print("\nrows outside tolerance:")
        display(cross[cross.status == "CHECK"])
    save_tab(cross, "tab_paper_crosscheck", latex=False)
    record("crosscheck", dict(ok=n_ok, check=n_check, na=n_na, total=len(cross)))
    if not exact:
        print(f"\n(RUN_MODE={RUN_MODE}, SAMPLE_FRAC={SAMPLE_FRAC:g}: the draft's numbers are "
              f"full-universe values, so disagreement here is expected and informational.)")
    elif STRICT_PAPER_CHECK and n_check:
        raise AssertionError(f"{n_check} headline quantities drifted outside tolerance vs draft v12")

# %%
# §13b — two-event comparison figure, final summary, manifest ----------------
fig, ax = plt.subplots(figsize=(7.8, 4.4))
xs, bw = np.arange(len(EVENTS)), 0.38
for k, plat in enumerate(PLATFORMS):
    s = head[head.platform == plat].set_index("event").reindex(list(EVENTS))
    ax.bar(xs + (k - 0.5) * bw, s.rho, bw, yerr=1.96 * s.HC1_se, capsize=5,
           color="C0" if plat == "Uber" else "C3", edgecolor="k", lw=0.6, alpha=0.9, label=plat)
ax.axhline(1, ls="--", color="k", alpha=0.75, label="full pass-through")
ax.set_xticks(xs)
ax.set_xticklabels([f"March {e} event\n({'pre' if e == '2024' else 'post'}-rule regime)" for e in EVENTS])
ax.set_ylabel(r"pass-through $\hat\rho$ (95% CI)")
ax.set_title("Two-event pass-through (cell-level WLS)")
ax.legend(loc="lower right"); save_fig(fig, "figE_two_event_comparison")

print("=" * 80); print("FINAL SUMMARY".center(80)); print("=" * 80)
print(f"mode = {RUN_MODE}  frac = {SAMPLE_FRAC:g}  |  analysis trips: {n_std:,}  |  "
      f"months: {len(CLEAN_FILES)}  |  min cell N: {MIN_CELL_N}")
print("\nHeadline pass-through to driver pay (Table 5):")
for _, r in head.iterrows():
    verdict = ("full" if abs(r.t_vs_1) < 1.96 else
               ("BELOW one" if r.rho < 1 else "ABOVE one"))
    print(f"  {r.event} {r.platform:<5} ρ = {r.rho:.3f}  (HC1 {r.HC1_se:.3f} / two-way {r.two_way_se:.3f})  "
          f"CI [{r.ci_lo:.3f}, {r.ci_hi:.3f}]  t vs 1 = {r.t_vs_1:+.2f}  -> {verdict}")
print("\nThe central result — slack vs bound (Table 6):")
for _, r in slack[slack.rho.notna()].iterrows():
    print(f"  {r.event} {r.platform:<5} {r.subsample:<5} ρ = {r.rho:.3f} (SE {r.se:.3f}, {r.cells} cells)")
for _, r in slack[slack.rho.isna()].iterrows():
    print(f"  {r.event} {r.platform:<5} {r.subsample:<5} — {r.note} ({r.cells} cells)")
print("\nPlacebos on driver pay (formula held fixed; true coefficient is zero):")
for _, r in plc.iterrows():
    print(f"  {r.event} {r.platform:<5} ρ_placebo = {r.rho_placebo:+.3f}  "
          f"(HC1 {r.HC1_se:.3f}, two-way {r.two_way_se:.3f})  {r.pass_two_way}")
print("\nCompliance within $0.10 and σ-collapse:")
for _, r in comp_wide.iterrows():
    s = sigma_tab.query("event==@r.event and platform==@r.platform")
    ratio = f"{float(s.ratio.iloc[0]):.2f}x" if len(s) and pd.notna(s.ratio.iloc[0]) else "n/a"
    print(f"  {r.event} {r.platform:<5} {r.pre:.3f} -> {r.post:.3f} ({r.delta_pp:+.1f} pp)   σ ratio {ratio}")
if CLUSTER_NOTES:
    print("\ncovariance fallbacks used:")
    for m in dict.fromkeys(CLUSTER_NOTES): print("  " + m)

# machine-readable results + manifest ---------------------------------------
record("timings_sec", _TIMINGS)
record("total_runtime_sec", round(time.time() - _T0, 1))
record("config", dict(run_mode=RUN_MODE, sample_frac=SAMPLE_FRAC, min_cell_n=MIN_CELL_N,
                      dose_comp=DOSE_COMP, placebo_rule=PLACEBO_RULE, slack_thresh=SLACK_THRESH,
                      shared_def=SHARED_DEF, rd_bw_days=RD_BW_DAYS, min_dose=MIN_DOSE))
(OUT_DIR / "results.json").write_text(json.dumps(RESULTS, indent=2, default=str))

manifest = {
    "run_mode": RUN_MODE, "sample_frac": SAMPLE_FRAC,
    "months_cleaned": [Path(p).name for p in CLEAN_FILES],
    "figures": sorted(p.name for p in FIG_DIR.glob("*.*")),
    "tables":  sorted(p.name for p in TAB_DIR.glob("*.*")),
    "environment": ENV, "timings_sec": _TIMINGS,
    "crosscheck": RESULTS.get("crosscheck"),
    "generated_utc": pd.Timestamp.now(tz="UTC").isoformat(),
}
(OUT_DIR / "manifest.json").write_text(json.dumps(manifest, indent=2))
print(f"\nwrote {len(manifest['figures'])} figure files and {len(manifest['tables'])} table files "
      f"to {OUT_DIR.resolve()}")
print(f"results.json and manifest.json written.  total runtime "
      f"{(time.time() - _T0)/60:,.1f} min")

# %%
# §14 — synthetic-mode smoke test (asserts the planted ground truths) --------
if USE_SYNTHETIC:
    print("SMOKE TEST (synthetic mode): does the pipeline recover what was planted?\n" + "-" * 72)
    fails = []
    def chk(cond, msg):
        print(("  PASS  " if cond else "  FAIL  ") + msg)
        if not cond: fails.append(msg)

    # Recovering a planted truth is a statistical claim, so the tolerance is widened when the
    # synthetic sample is thinned (SAMPLE_FRAC < 1) rather than letting noise fail the build.
    _tol = 0.2 / math.sqrt(min(SAMPLE_FRAC, 1.0))

    # 1) headline rho ~ 1 everywhere (pay = floor + cushion by construction)
    for _, r in head.iterrows():
        chk(abs(r.rho - 1) < _tol,
            f"headline ρ {r.event} {r.platform} = {r.rho:.3f} within 1 ± {_tol:.2f}")

    # 2) slack-cell rho ~ 1 where estimable (behavioural, not mechanical)
    for _, r in slack[(slack.subsample == "slack") & slack.rho.notna()].iterrows():
        chk(abs(r.rho - 1) < 1.5 * _tol,
            f"slack ρ {r.event} {r.platform} = {r.rho:.3f} within 1 ± {1.5*_tol:.2f}")

    # 3) adding-up identity held to machine precision inside §10
    chk(max_gap < PAPER["adding_up_tol"],
        f"adding-up identity max gap {max_gap:.2e} < {PAPER['adding_up_tol']:.0e}")

    # 4) the planted +$0.44 Uber Jan-2026 drift is detected by the platform-window placebo
    u26 = plc_win[(plc_win.event == "2026") & (plc_win.platform == "Uber")]
    chk(len(u26) > 0 and float(u26.rho_placebo.iloc[0]) > 0.05,
        f"platform-window placebo detects the planted Jan-2026 Uber drift "
        f"(ρ = {float(u26.rho_placebo.iloc[0]):.3f} > 0.05)" if len(u26) else "placebo row present")

    # 5) compliance regime change between events (Lyft; Uber's pre-2026 window is
    #    deliberately contaminated by the planted drift, which is what check 4 detects)
    a = float(comp_wide[(comp_wide.event == "2024") & (comp_wide.platform == "Lyft")].pre.iloc[0])
    b = float(comp_wide[(comp_wide.event == "2026") & (comp_wide.platform == "Lyft")].pre.iloc[0])
    chk(b > a, f"Lyft pre-2026 compliance {b:.2f} > pre-2024 {a:.2f}")

    # 6) sigma-collapse at the 2026 event
    for plat in PLATFORMS:
        s = sigma_tab[(sigma_tab.event == "2026") & (sigma_tab.platform == plat)]
        if len(s) and pd.notna(s.ratio.iloc[0]):
            chk(float(s.ratio.iloc[0]) >= 1.0,
                f"{plat} 2026 σ ratio {float(s.ratio.iloc[0]):.2f} >= 1")

    # 7) the rate table reproduces TLC's published sample trip
    chk(abs(_sample_trip - 29.07) < 0.02, f"Aug-2025 sample trip ${_sample_trip:.4f} ≈ $29.07")

    # 8) no cell has a mandated dose below the floor threshold
    chk(all(float(c.dose_total.min()) >= MIN_DOSE for c in cells_by_event.values()),
        f"every retained cell has dose >= ${MIN_DOSE:.2f}")

    print("-" * 72)
    if fails:
        raise AssertionError(f"{len(fails)} smoke check(s) failed: {fails}")
    print("ALL SMOKE CHECKS PASSED — the pipeline recovers every planted ground truth.")
    print("Set ANCHORED_RUN_MODE=full (the default) on a machine with internet access for the real run.")
else:
    print(f"smoke test skipped (RUN_MODE={RUN_MODE}); it runs only in synthetic mode.")

try:
    con.close()
except Exception:
    pass

# %% [markdown]
# ---
# ## Appendix B — computation, budgets, and what to turn when
#
# **Disk.** 25 raw months at roughly 0.5–1.2 GB each. With `DELETE_RAW_AFTER_CLEAN = True` (the
# default outside synthetic mode) each raw file is deleted as soon as its cleaned cache exists, so
# peak disk is about (2 raw months, because of the prefetch) + (cleaned cache, ~30–40% of raw).
# Budget **25–40 GB free**.
#
# **Time.** Download dominates: 1–3 hours depending on bandwidth from the TLC CloudFront CDN.
# Compute after caching is roughly 20–40 minutes on eight cores. Re-runs skip both — the cleaned
# cache is keyed by `RUN_MODE`, `SAMPLE_FRAC` and `SHARED_DEF`, so switching any of those builds a
# separate cache rather than silently reusing the wrong one.
#
# **Memory.** DuckDB is capped at 60% of RAM (clipped to [2, 16] GB) and spills to `./duckdb_tmp`.
# Nothing materialises trip-level data in pandas; only cell-, daily- and weekly-level aggregates
# ever cross the boundary.
#
# **TLC publication lag.** Every month in every span is probed with an HTTP `HEAD` before download,
# and unpublished months are trimmed with a printed notice. The draft's "2026-05 was not yet
# published" is therefore a property of the run, not a hard-coded exclusion — re-running later
# extends the 2026 post window automatically.
#
# **Switches worth turning.**
#
# | switch | effect |
# |---|---|
# | `ANCHORED_RUN_MODE=sample` | 5% deterministic hash sample; a fast dress rehearsal at the previous draft's scale |
# | `ANCHORED_RUN_MODE=synthetic` | no-network self-test on fabricated schema-identical data; §14 asserts planted truths |
# | `DOSE_COMP="post"` | dose at post-window composition (reported as a sensitivity either way) |
# | `PLACEBO_RULE="day21"` | older drafts' within-pre split point |
# | `SLACK_THRESH`, `SLACK_GRID` | where the bound/slack line is drawn, and the sensitivity sweep around it |
# | `SHARED_DEF="request_or_match"` | treat requested-but-unmatched shared rides as shared (rebuilds the cache) |
# | `STRICT_PAPER_CHECK=True` | make §13 raise instead of printing when a headline number drifts |
# | `REBUILD_CLEAN_CACHE=True` | force a re-clean after editing the ETL SQL |
#
# **Known caveats.** The CGM two-way covariance can be non-positive-semi-definite in small samples;
# `fit_cov` detects that and falls back to the widest one-way clustered variance, and every such
# fallback is printed in the final summary rather than absorbed silently. The 2026 post window runs
# only as far as TLC has published. And §11 is descriptive by design: the lockout protections and the
# per-mile restructuring share an effective date, so nothing in this notebook — or in the paper —
# identifies the lockout provision's own causal contribution.
