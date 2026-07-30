# Tables

Copy the CSV output of your pipeline run here, from `outputs_v12/tables/`.

The ones worth including publicly at Stage 1 (see `../RELEASE_CHECKLIST.md`):

| File | What it holds |
|---|---|
| `tab1_effective_rates.csv` | The statutory rate schedule, with sources |
| `tab2_descriptives_paper.csv` | Sample descriptives over the estimation windows |
| `tab3_compliance_010.csv` | Compliance within $0.10 of the formula |
| `tab4_sigma_collapse.csv` | Dispersion of above-floor pay, before and after |
| `tabF1_headline_slack_vs_benchmark.csv` | The headline estimate |
| `tabF2_classifier_robustness.csv` | Robustness to how the classifier is built |
| `tab_paper_crosscheck.csv` | Every number in the paper vs. the pipeline's own output |

That last one is the most useful thing in the repository for a sceptical reader, and the one
almost no paper provides. Include it.
