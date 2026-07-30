# Data provenance

## Source

All results use the **New York City Taxi and Limousine Commission High Volume For-Hire
Vehicle (HVFHV) trip records**, published monthly by the Commission as Parquet files and
freely available to the public.

Raw data are **not redistributed in this repository**. The replication pipeline downloads them
directly from the Commission's published endpoint. This is deliberate: the files run to
hundreds of gigabytes, they are already public at source, and mirroring them would add nothing
but risk of divergence from the authoritative version.

## Coverage

| | |
|---|---|
| Months | 26, from 2023-09 through 2026-05 |
| Trips published, after row filters | 505,021,974 |
| Analysis sample | 413,004,686 |
| Share of published universe retained | 81.8% |

The pipeline probes each month for availability with an HTTP `HEAD` request before attempting
download, so the sample span extends automatically as the Commission publishes further months.
An earlier version of this paper covered 25 months and 483.9 million trips; the entire
difference is the single month published in between.

## Sample restrictions

Retained: **standard trips** only.

Excluded, each because a different statutory floor formula applies:

| Segment | Share of universe |
|---|---|
| Wheelchair-accessible | 9.1% |
| Airport | 7.7% |
| Shared | 1.4% |

Also required: positive driver pay, more than 0.1 miles, more than 30 seconds.

The excluded segments are retained in the cache rather than discarded, because they serve as
donor units in the synthetic-control exercise around the August 2025 rulemaking.

## Rate schedule and its verification

The floor for a standard trip is a per-minute rate times trip minutes plus a per-mile rate
times trip miles. Rates are drawn from the Commission's industry notices and its June 2025
rulemaking, and are assigned **per trip from the pickup timestamp** — not at month
granularity, since the August 1, 2025 rulemaking falls mid-month inside the window used for
the regression discontinuity.

| In force from | $/minute | $/mile | Source |
|---|---|---|---|
| 2023-02-01 | 0.5633 | 1.3141 | Derived (2024 rates ÷ 1.0349 CPI-W) |
| 2024-03-01 | 0.5830 | 1.3600 | Industry Notice 24-02 |
| 2025-03-01 | 0.6059 | 1.3600 | Per-minute indexed; per-mile unchanged |
| 2025-08-01 | 0.6590 | 1.2409 | June 2025 rulemaking, dual utilization |
| 2026-03-01 | 0.6810 | 1.2830 | Industry Notice 26-03 |

**The pipeline verifies this schedule before estimating anything.** The Commission publishes a
worked sample trip of **$29.07** for 7.5 miles and 30 minutes under the August 2025 rates. The
code asserts that the table reproduces it:

```
0.6590 × 30 + 1.2409 × 7.5 = $29.08
```

If that assertion fails, the run halts. A rate table that is wrong by a tenth of a cent would
silently contaminate every estimate in the paper, and this is the cheapest possible guard
against it.

## Definitions

**Cushion** = driver pay − the trip's own formula amount, at period-correct rates.

**Platform take** = base passenger fare − driver pay. The public base-fare field is defined
*before* tolls, tips, taxes and fees, so surcharges are pass-through items and are not
subtracted; they are retained in a separate column for diagnostics.

Under this definition the median trip-level take rate is 25.4% (Uber) and 24.0% (Lyft). Take is
negative on 13.7% and 8.1% of individual trips respectively — promotions, bonuses and
guarantees — but cell-level mean take is positive essentially everywhere.

## Reproducibility guarantees built into the pipeline

- **Deterministic hash sampling**, so a pilot run at any fraction is exactly reproducible
- **Synthetic no-network mode** that fabricates schema-identical data with planted ground
  truths — full pass-through, a January 2026 pay drift, the 2025 compliance regime change —
  and asserts the identical SQL and estimation path recovers each of them
- **Adding-up identity** (fare ≡ driver pay + take) asserted to machine precision
- **Cross-check file** comparing every number in the paper against the pipeline's own output,
  with family-specific tolerances
- **Availability probe** before download, so the run degrades gracefully rather than crashing
  when a month is unpublished
