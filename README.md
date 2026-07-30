# Anchored at the Floor

**Pass-Through of Formula-Pinned Pay Floors to Above-Floor Pay in New York City's High-Volume For-Hire Sector**

Farzaneh Karami · University of South Florida · <fkarami@usf.edu>

[![SSRN](https://img.shields.io/badge/SSRN-7205338-blue)](https://papers.ssrn.com/sol3/papers.cfm?abstract_id=7205338)

---

## The question

New York City guarantees app-based drivers a minimum payment on every trip, set by a formula
in trip time and distance and raised each March in line with inflation. Do those increases
reach drivers?

The answer depends entirely on where you look. On trips paid at the formula, pass-through is
one by arithmetic — the regulated amount *is* the pay. The economically open question concerns
trips a platform was already paying **above** the floor, where it had discretion.

## The finding

At the March 2026 indexation, **Uber passed 79 cents of each mandated dollar through to
above-floor pay. Lyft passed the increase through in full.**

Uber's shortfall was not non-compliance — payments below the floor are rare and did not rise.
It was a withdrawal of the cushion that scaled with the size of the raise: the trip types owed
more had more of their margin taken back. Roughly a fifth of the indexation was financed out of
pay the platform had previously been offering voluntarily.

Under this regime the formula has become an **anchor** as well as a floor: a hard lower bound
on pay, and a magnet that draws above-floor pay toward itself when it moves.

![Headline result](figures/fig_headline.png)

## A methodological warning

The natural way to show that incomplete pass-through above a floor is behavioural rather than
mechanical is to split units into those at the floor and those above it, and compare the two
coefficients. **That comparison is contaminated.**

Deciding which units sit at the floor requires an estimate of their pre-period distance from
it. That estimate is built from a finite sample, so the at-the-floor group collects units whose
measured distance was low by chance, and those revert upward afterwards. Because the dispersion
of the cushion grows with trip length — and trip length is what determines the size of the
mandated increase — the reversion is *proportional to the treatment* and lands in the estimated
slope rather than in the intercept.

In these data it drives the coefficient for units at the floor to **1.26**, against a value
that accounting fixes at exactly **one**.

![Calibration](figures/fig_calibration.png)

This is endogenous stratification in the sense of Abadie, Chingos and West (2018, *REStat*).
Two fixes, both cheap:

1. **Don't estimate the at-the-floor coefficient.** It is one by accounting. Test the
   above-floor coefficient against one directly.
2. **Classify out of sample** — use one random half of the pre-window to decide group
   membership and the disjoint half to estimate, averaged over repeated splits.

Any design that measures a policy's bite from *realised* outcomes rather than predetermined
characteristics is exposed to this. That the minimum-wage literature has long built exposure
from predetermined quantities (Card 1992; Harasztosi and Lindner 2019) looks, in this light,
less like convention than accumulated wisdom.

## Data

All results use the **publicly published** New York City Taxi and Limousine Commission
high-volume for-hire vehicle trip records.

| | |
|---|---|
| Months | 26 (2023-09 through 2026-05) |
| Trips published | 505,021,974 |
| Analysis sample | 413,004,686 standard trips |
| Events studied | March 2024 and March 2026 CPI-W indexations |

Raw data are **not** redistributed here. They are downloaded from the Commission's public
endpoint by the pipeline itself. See [`docs/data-provenance.md`](docs/data-provenance.md).

## Contents

| Path | What it is |
|---|---|
| `figures/` | All figures, PNG and vector PDF |
| `tables/` | Estimation output as CSV |
| `docs/` | Data provenance and rate-schedule verification |

Additional material — the full replication pipeline, the LaTeX source, and the diagnostic
addenda — is released on journal acceptance. See [`RELEASE_CHECKLIST.md`](RELEASE_CHECKLIST.md).

## Replication

The pipeline is a single notebook that:

- probes the Commission's endpoint for published months, then downloads and caches them
- streams all 26 months through an out-of-core DuckDB pipeline; no trip-level data is ever
  held in memory
- assigns the period-correct statutory rates **per trip** from the pickup timestamp, so months
  containing a rate change are handled exactly
- **verifies the rate schedule against the Commission's own published sample-trip
  calculation** ($29.07 for a 7.5-mile, 30-minute trip) before estimating anything
- asserts the fare identity (fare = driver pay + platform margin) to machine precision
- ships a **no-network synthetic mode** that fabricates schema-identical data with planted
  ground truths and confirms the identical query and estimation path recovers each of them
- writes a **cross-check file** comparing every number in the paper against the value the
  pipeline computes, with family-specific tolerances

Runtime is dominated by download bandwidth; computation after caching is roughly forty minutes
on eight cores.

## Citation

```bibtex
@techreport{karami2026anchored,
  author      = {Karami, Farzaneh},
  title       = {Anchored at the Floor: Pass-Through of Formula-Pinned Pay Floors
                 to Above-Floor Pay in New York City's High-Volume For-Hire Sector},
  institution = {University of South Florida},
  year        = {2026},
  type        = {Working Paper},
  note        = {SSRN abstract 7205338}
}
```

## Related work

A companion paper documents a comparable pull toward a salient posted value in a different
segment of the same city's ground-transport market, where the payment is discretionary rather
than mandated: *Anchor Magnetism in Voluntary Tipping: A Posted-Price Shock in NYC Yellow
Taxis* (SSRN abstract 7192638).

## License

Code is released under the MIT License (see [`LICENSE`](LICENSE)). Figures, tables and paper
text are released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) — reuse
freely with attribution. The underlying trip records are public data published by the New York
City Taxi and Limousine Commission and are not covered by either license.

## Status

Under review. Comments very welcome at <fkarami@usf.edu>.
