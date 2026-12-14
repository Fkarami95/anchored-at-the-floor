# Beyond the Minimum
## Formula-Linked Premiums in New York City’s Ride-Hailing Market

**Farzaneh Karami** · University of South Florida · December 2026 · Working paper

[Read the paper](paper/Beyond_the_Minimum.pdf) · [Online supplement](paper/Supplement.pdf) · [Replication notebook](code/Replication.ipynb)

Suppose a Lyft driver received &#36;24.68 for a five-mile ride lasting 25 minutes. In February 2026 the city’s formula for that trip came to &#36;22.68. In March 2026 the formula rose to &#36;23.44. The old payment would still clear the new minimum. Would payments on comparable rides stay near &#36;24.68, move to &#36;25.44 to preserve the two-dollar premium, or rise to &#36;25.51 in proportion to the minimum?

In early March the two-dollar peak moved with the formula. By the middle of the month it had almost disappeared, even though the rates had stayed the same.

### Evidence from completed rides

I selected six premiums using January 1–February 26 trips and compared the three rules on 982,975 March rides where their predictions could be distinguished. These rides represent 19.24% of eligible March trips. The test is retrospective: I had already examined March when I designed it.

| March 2026 pickup dates | Excess concentration at fixed premiums minus proportional predictions |
| --- | ---: |
| March 1–31 | 3.492 percentage points |
| March 1–13 | 8.125 percentage points |
| March 15–27 | 0.109 percentage points |

The full-month estimate gives each day equal weight, including March 14 and March 28–31. Figure 1 and Table 1 show the comparison. The supplement reports each date in Section S11.

In a broader sample of comparable trips, the average premium fell by 42.42 cents between the two March windows. The six amounts selected from winter trips account for 23.17 cents of that decline. The trip records cannot establish why the peaks faded or whether individual drivers earned less overall.

### Reproduce the results

Download [Replication.ipynb](code/Replication.ipynb) and open it in Jupyter with Python 3.10 or newer, NumPy and Matplotlib. The outputs are included. To recalculate them from embedded aggregate data, keep `MODE = "offline"` and select **Restart Kernel and Run All Cells**.

The notebook also supports `local` and `download` modes for the January–March 2026 [NYC TLC high-volume trip records](https://www.nyc.gov/site/tlc/about/tlc-trip-record-data.page). These modes use DuckDB and check the input files against the study hashes. See the first cell for file names, storage and options. Some comparisons use saved summaries in every mode. The notebook reproduces the main exhibits and selected supplemental checks. Individual trip records are not distributed here.

### Citation

Karami, Farzaneh. 2026. *Beyond the Minimum: Formula-Linked Premiums in New York City’s Ride-Hailing Market*. Working paper, December. University of South Florida.

The [LaTeX source and figures](paper/Beyond_the_Minimum_Source.zip) are included. The other scripts and figures in the repository relate to an earlier analysis of pay pass-through.

[License and scope](LICENSE)
