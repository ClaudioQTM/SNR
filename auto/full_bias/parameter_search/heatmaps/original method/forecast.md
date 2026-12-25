# Direct trajectory runtime scenarios

These estimates are for planning only. [Per-setting estimates](forecast.csv) use the [measured rate](benchmark.csv) at p = 0.45 and β = 0.10 for each atom count, with Δt = 0.005, 15,000 steps and both widths per record. Rates include all threads. These short benchmarks need not reflect sustained performance at other settings. The calculation assumes one machine runs the settings in sequence at constant throughput. Setup, interruptions and additional validation are excluded.

## Scale for observing 10 lost triples

This historical scenario has no effect on convergence or the four-hour cutoff.

| M | Threads | Records/s | Records across 100 settings | Machine years |
|---:|---:|---:|---:|---:|
| 2 | 6 | 5993 | 295,040,971 | 0.00156 |
| 4 | 6 | 287.3 | 11,590,690,388 | 1.28 |
| 6 | 6 | 12.35 | 77,782,202,185 | 200 |
| Total | | | 89,667,933,544 | 201 |

The [archived marked-time grid](../simplified%20method/heatmaps.csv) uses **Δt = 0.0025**, half the direct timestep. This scenario assumes similar mean loss rates. For width w, the old triple term times floor(75/w) × w³/27 estimates the mean number L of lost cross-arm triples per record. We use the larger of 10 and ceil(10/L), then take the larger record count across widths because they share histories.

For nonnegative integer losses the effective count cannot exceed either the total loss count or the number of records. The expected loss count can reach 10 while the effective count remains below 10. This scenario omits the influence and relative precision tests. It gives neither a guaranteed lower bound nor a completion time.

## Separate examples for 10% relative standard error

| M | p | β | Estimated records | Machine hours |
|---:|---:|---:|---:|---:|
| 2 | 0.15 | 0.05 | 13,105,307 | 0.607 |
| 2 | 0.35 | 0.10 | 2,661,897 | 0.123 |
| 2 | 0.85 | 0.10 | 274,089 | 0.0127 |
| 4 | 0.35 | 0.10 | 4,323,482 | 4.18 |
| 4 | 0.85 | 0.10 | 247,595 | 0.239 |
| 6 | 0.85 | 0.10 | 727,730 | 16.4 |

At these settings the [archived ordinary trajectories](../simplified%20method/reference.csv) supply a mean bias and standard error at **Δt = 0.005**. The examples use ceil(N × (SE/(0.10 × |bias|))²), taking the larger count across widths. The theoretical signal cancels. Sparse losses and near-zero means make these estimates uncertain. The older M = 6 trajectories used projected dynamics. These examples exclude support checks and do not enter the totals above or the production results.
