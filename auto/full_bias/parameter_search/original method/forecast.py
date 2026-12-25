"""Planning only. Read measured throughput and archived estimates, never trajectory blocks."""
import csv
from math import ceil, isfinite
from pathlib import Path
import tomllib

from signals import ATOMS, GRID, OUT, SOURCE, key

LIMITS = tomllib.loads(Path(__file__).with_name("criteria.toml").read_text())
# Historical planning example only. This scenario never drives scheduling.
TRIPLES = 10
REL_SE = LIMITS["relative_se"]


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def benchmark():
    speeds = {}
    for row in read(OUT / "benchmark.csv"):
        if (float(row["p"]), float(row["beta"])) != (.45, .10):
            continue
        m, rate = int(row["M"]), float(row["records_per_second"])
        if (m in speeds or not isfinite(rate) or rate <= 0 or
                float(row["dt"]) != .005 or int(row["steps"]) != 15000):
            raise ValueError(f"Invalid or duplicate benchmark for M={m}")
        speeds[m] = (rate, int(row["threads"]))
    if set(speeds) != set(ATOMS):
        raise ValueError("Need a direct benchmark for each chain at p=0.45, beta=0.10")
    return speeds


def loss_scenario():
    # The triple term counts all lost cross-arm triples, including multiplicities.
    losses = {}
    for row in read(SOURCE / "heatmaps.csv"):
        k = key(row)
        m, p, beta, w = k
        if m not in ATOMS:
            continue
        if k in losses or float(row["dt"]) != .0025 or float(row["tau"]) != .15:
            raise ValueError(f"Invalid or duplicate historical loss estimate at {k}")
        mean_lost = float(row["triple"]) * (75 // w) * w**3 / 27
        if not isfinite(mean_lost) or mean_lost <= 0:
            raise ValueError(f"Cannot forecast lost triples at {k}")
        losses[k] = max(TRIPLES, ceil(TRIPLES / mean_lost))
    if set(losses) != set(GRID):
        raise ValueError("Incomplete historical triple-loss grid")

    return losses


def precision_targets():
    # Independent ordinary coarse estimates at the direct run's timestep.
    precision = {}
    for row in read(SOURCE / "reference.csv"):
        k = key(row)
        if k[0] not in ATOMS:
            continue
        if k in precision or k not in GRID or float(row["dt_coarse"]) != .005 or float(row["tau"]) != .15:
            raise ValueError(f"Invalid or duplicate ordinary reference at {k}")
        sd = float(row["se_coarse"]) * int(row["n"])**.5
        precision[k] = ceil((sd / (REL_SE * abs(float(row["bias_coarse"]))))**2)
    return precision


def main():
    speeds = benchmark()
    losses, precision = loss_scenario(), precision_targets()
    rows, examples = [], []
    totals = {m: 0 for m in ATOMS}
    for m, p, beta in sorted({k[:3] for k in GRID}):
        k2, k3 = (m, p, beta, 2), (m, p, beta, 3)
        rate, threads = speeds[m]
        n = max(losses[k2], losses[k3])
        totals[m] += n
        target = seconds = ""
        if k2 in precision or k3 in precision:
            target = max(precision[k2], precision[k3])
            seconds = target / rate
            examples.append(f"| {m} | {p:.2f} | {beta:.2f} | {target:,} | {seconds/3600:.3g} |")
        rows.append((m, p, beta, rate, threads, losses[k2], losses[k3], n, n/rate, target, seconds))

    with (OUT / "forecast.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("M", "p", "beta", "benchmark_records_per_second", "threads",
                         "N_loss_w2", "N_loss_w3", "N_loss", "seconds_loss",
                         "N_precision_example", "seconds_precision_example"))
        writer.writerows(rows)

    year = 365.25*86400
    years = {m: n/speeds[m][0]/year for m, n in totals.items()}
    summary = [f"| {m} | {speeds[m][1]} | {speeds[m][0]:.4g} | {totals[m]:,} | {years[m]:.3g} |"
               for m in ATOMS]
    report = f"""# Historical direct trajectory runtime scenarios

These legacy estimates use products within each trajectory. The pooled sampler computes its time budget directly from current bootstrap errors. Do not use these historical scenarios to forecast pooled estimates.

These estimates are for planning only. [Per-setting estimates](forecast.csv) use the [measured rate](benchmark.csv) at p = 0.45 and β = 0.10 for each atom count, with Δt = 0.005, 15,000 steps and both widths per record. Rates include all threads. These short benchmarks need not reflect sustained performance at other settings. The calculation assumes one machine runs the settings in sequence at constant throughput. Setup, interruptions and additional validation are excluded.

## Scale for observing {TRIPLES} lost triples

This historical scenario has no effect on convergence or the four-hour cutoff.

| M | Threads | Records/s | Records across 100 settings | Machine years |
|---:|---:|---:|---:|---:|
{chr(10).join(summary)}
| Total | | | {sum(totals.values()):,} | {sum(years.values()):.3g} |

The [archived marked-time grid](../../simplified%20method/heatmaps.csv) uses **Δt = 0.0025**, half the direct timestep. This scenario assumes similar mean loss rates. For width w, the old triple term times floor(75/w) × w³/27 estimates the mean number L of lost cross-arm triples per record. We use the larger of {TRIPLES} and ceil({TRIPLES}/L), then take the larger record count across widths because they share histories.

For nonnegative integer losses the effective count cannot exceed either the total loss count or the number of records. The expected loss count can reach {TRIPLES} while the effective count remains below {TRIPLES}. This scenario omits the influence and relative precision tests. It gives neither a guaranteed lower bound nor a completion time.

## Separate examples for {REL_SE:.0%} relative standard error

| M | p | β | Estimated records | Machine hours |
|---:|---:|---:|---:|---:|
{chr(10).join(examples)}

At these settings the [archived ordinary trajectories](../../simplified%20method/reference.csv) supply a mean bias and standard error at **Δt = 0.005**. The examples use ceil(N × (SE/({REL_SE:.2f} × |bias|))²), taking the larger count across widths. The theoretical signal cancels. Sparse losses and near-zero means make these estimates uncertain. The older M = 6 trajectories used projected dynamics. These examples exclude support checks and do not enter the totals above or the production results.
"""
    (OUT / "forecast.md").write_text(report, encoding="utf-8")
    print(report)


if __name__ == "__main__":
    main()
