# Connected B.S.R. heat maps

The simplified method samples marked photon times. Its [notebook](bsr_all.ipynb) and simulation scripts share the [saved results](../heatmaps/simplified%20method/). For the separate ordinary trajectory checks, see the [project handoff](../HANDOFF.md#trajectory-uncertainty).

[All five atom counts (PDF)](../heatmaps/simplified%20method/figures/bsr_all.pdf) · [All 1,000 cells](../heatmaps/simplified%20method/heatmaps.csv) · [Estimator derivation](method.md)

![Absolute B.S.R. for two bin widths and five atom counts](../heatmaps/simplified%20method/figures/bsr_all.png)

## Eight atoms

[Eight atoms (PDF)](../heatmaps/simplified%20method/figures/bsr_m8.pdf) · [Data](../heatmaps/simplified%20method/heatmaps_m8.csv) · [Relative S.E.](../heatmaps/simplified%20method/figures/relative_se_m8.png) · [Production samples](../heatmaps/simplified%20method/figures/samples_m8.png) · [Signed signal](../heatmaps/simplified%20method/figures/signal_m8.png)

All **200 eight-atom cells** passed the support checks and the 10% relative Monte Carlo S.E. criterion. The median relative S.E. was **1.68%** and the maximum was **9.14%** across 4,011,931 production draws. The 800 earlier rows are unchanged.

| Bin width | Smallest sampled magnitude ± Monte Carlo S.E. | $(p,\beta)$ | Paired timestep shift |
|---|---:|---|---:|
| 2 | 0.004813 ± 0.000439 | (0.45, 0.09) | 1.9% |
| 3 | 0.001511 ± 0.000118 | (0.65, 0.10) | 4.4% |

The rightmost column uses the same 100 drive and coupling settings for each width as the first four columns. The [signed signal](signals.jl) retains all $4^8=65{,}536$ components of the master equation. The solver checks the interpolation at 33 and 65 nodes. The 401- and 801-point integrals agreed in sign and differed by at most 0.00434%. Four independent [Gauss–Legendre checks](../heatmaps/simplified%20method/signal_checks.csv) agreed with the 801-point values within 0.00145%.

The [paired timestep check](../heatmaps/simplified%20method/timestep_comparison.csv) covers ten eight-atom cells. At $p=0.95,\ \beta=0.01$ the magnitude shifted by 14.5% for width 2 and 11.4% for width 3 between steps 0.005 and 0.0025. Circles mark these cells. The other eight shifts were below 4.4%. The remaining 190 cells have no timestep comparison.

At $p=0.05$ the default projection failed the stationarity check for $\beta=0.07,0.09,0.10$. At $\beta=0.08$ it passed, but the [initial calculation](../heatmaps/simplified%20method/projection8_initial.csv) overestimated a seven-emission density by 151%. With [full-state refinement and order 160](checked_maps.jl) the discrepancy for that sequence fell to 0.19%. Both widths use the refined model at all four settings.

The [sparse propagation checks](../heatmaps/simplified%20method/projection8.csv) cover eight settings and 168 prefixes of tagged emission sequences. The largest relative discrepancy through four tags was 0.0161%. A six-tag density of $7.65\times10^{-16}$ at $p=0.05,\ \beta=0.10$ differed by 7.07%. In [paired draws at the four refined settings](../heatmaps/simplified%20method/sensitivity8.csv), increasing the order from 160 to 192 changed the mean bias by at most 0.00123%. These probes cannot bound the projection error for the full grid.

## Seven atoms

![Two bin widths for seven atoms](../heatmaps/simplified%20method/figures/bsr_m7.png)

[Seven atoms (PDF)](../heatmaps/simplified%20method/figures/bsr_m7.pdf) · [Data](../heatmaps/simplified%20method/heatmaps_m7.csv) · [Relative S.E.](../heatmaps/simplified%20method/figures/relative_se_m7.png) · [Production samples](../heatmaps/simplified%20method/figures/samples_m7.png) · [Signed signal](../heatmaps/simplified%20method/figures/signal_m7.png)

All **200 seven-atom cells** passed the 10% relative Monte Carlo S.E. criterion. The median was **1.75%** and the maximum was **9.27%**. The calculation used 4,082,567 production draws across both widths. The original 600 numerical rows are unchanged.

At $p=P_{\rm in}/\Gamma_{\rm tot}=0.95,\ \beta=0.10$, one million independent [ordinary histories](../heatmaps/simplified%20method/reference.csv) agreed with the marked-time estimates within 1.23 combined S.E. for both widths. At the off-grid benchmark $(0.24,0.0999)$, the [separate validation run](../heatmaps/simplified%20method/timestep_comparison.csv) agreed with both earlier seven-atom results within 0.32 combined S.E.

Both widths have their smallest sampled magnitude at $p=0.45,\ \beta=0.10$. The signed bias changes from negative at $p=0.35$ to positive at $p=0.45$ at this coupling. At the latter point the width-2 ratio is $0.004261\pm0.000287$ and the width-3 ratio is $0.001276\pm0.000102$. The [combined map](../heatmaps/simplified%20method/figures/bsr_all.png) extends the common logarithmic scale down to 0.001 to show the smaller seven-atom ratios. Each entry refers to the same finite record and detector settings as below.

The [paired timestep check](../heatmaps/simplified%20method/timestep.csv) covered ten seven-atom cells. Its largest fractional shifts were at $p=0.95,\ \beta=0.01$ (13.8% at width 2 and 10.8% at width 3). Circles identify these two cells. At the sampled minimum the shifts were 2.6% and 4.7%. These comparisons use a separate set of matched random draws. The S.E. estimates exclude timestep and other numerical errors.

The full master equation supplies $S$. The seven-atom solver retains all $4^7$ rephased components and interpolates the time-dependent correlations from 65 Chebyshev nodes. It checks the nested 33-node interpolation before evaluating the 401- and 801-point bin integrals. The largest relative grid change was 0.01279%. Four independent Gauss–Legendre checks differed from the 801-point values by at most 0.00427%.

The [projection checks](../heatmaps/simplified%20method/projection7.csv) compare tagged joint densities against the sparse model at eight settings. At $p=0.05,\ \beta=0.09$ the initial projection failed the stationarity test. The [fallback](checked_maps.jl) refines the steady state in the full space before projecting at order 160. The original tolerance of $10^{-10}$ is unchanged. A seven-emission test at this point was sensitive to the tiny initial-state correction. An additional [paired comparison](../heatmaps/simplified%20method/sensitivity7.csv) changes the basis and uses the unrefined steady state. At this point the mean bias changed by less than 0.003% at both widths. These tests do not bound the error for every history.

## Original two-, four- and six-atom comparison

[Six-panel figure (PDF)](../heatmaps/simplified%20method/figures/bsr.pdf) · [PNG](../heatmaps/simplified%20method/figures/bsr.png)

![Six heat maps of absolute B.S.R. with increasing atom number by column and increasing bin width by row](../heatmaps/simplified%20method/figures/bsr.png)

All **600 original cells** satisfy the pointwise Monte Carlo precision criterion. The median relative standard error is **2.27%** and the largest is **9.37%**. This applies to the discrete model with $\Gamma_{\rm tot}\Delta t=0.0025$. Three of the eight grid cells tested with matched emission-time samples changed by more than 10% between timesteps. The circles identify those three cells. Most cells have no timestep comparison.

## Reading the figure

The grid has $p=P_{\rm in}/\Gamma_{\rm tot}=0.05,0.15,\ldots,0.95$ horizontally and $\beta=0.01,0.02,\ldots,0.10$ vertically. The last row in coupling uses exactly 0.10. Equal-width cells represent sampled centers. There is no smoothing or extrapolation. The color scale is logarithmic and shared across the six panels. Times are in units of $1/\Gamma_{\rm tot}$. The chain starts in steady state, all three detectors start ready, and the splitter is uniform. The duration is 75, giving 37 complete width-2 bins or 25 width-3 bins. Dead time is 0.15 as in the handoff and manuscript caption. The paragraph above that table gives 0.25.

The plotted quantity is $|E[C_0-C_{0.15}]|/|S|$ estimated by Monte Carlo, where $C=\widehat G^{(3)}-3\widehat G^{(2)}\widehat I+2\widehat I^3$ for a single record. The Gaussian reference is ideal. The signed finite-bin signal $S$ is integrated over all three times with the full cascaded master equation before taking its magnitude. A value of one means the magnitude of the dead-time bias equals that of the non-Gaussian signal. **325** point estimates fall below one. The count does not account for uncertainty near that boundary.

| $M$ | Bin width | Smallest observed magnitude | $(p,\beta)$ at that cell | Largest magnitude | Cells below one |
|---|---|---:|---|---:|---:|
| 2 | 2 | 0.1151 | (0.65, 0.10) | 69.08 | 54 |
| 2 | 3 | 0.1048 | (0.65, 0.10) | 170.78 | 55 |
| 4 | 2 | 0.0792 | (0.55, 0.10) | 38.18 | 59 |
| 4 | 3 | 0.0704 | (0.55, 0.10) | 46.29 | 54 |
| 6 | 2 | 0.0107 | (0.15, 0.10) | 94.08 | 55 |
| 6 | 3 | 0.0034 | (0.05, 0.10) | 69.61 | 48 |

The bright diagonal features coincide with regions where the [signed signal](../heatmaps/simplified%20method/figures/signal.png) changes sign. For example, at $M=2,\ \beta=0.05,\ w=3$, the signal at $p=0.35,0.45,0.55$ is $-1.02\times10^{-5},-1.81\times10^{-7},+3.31\times10^{-5}$ respectively. The corresponding ratios are 1.48, 170.78 and 1.37. The small denominator explains the sharp peak. These grid extrema do not locate continuous optima or establish experimental feasibility. The drive range extends beyond the weak-drive regime.

## Precision and validation

- [Relative S.E.](../heatmaps/simplified%20method/figures/relative_se.png) and [production sample counts](../heatmaps/simplified%20method/figures/samples.png) accompany the main figure. The [method](method.md) uses importance sampling of tagged photon times and sums over all unmarked jumps. Across the 600 original estimates there were 11,956,798 production draws, ranging from 16,384 to 786,432 per cell, plus 65,536 independent preliminary draws per cell. The widths share random seeds. These counts are evaluations of a variance-reduced estimator, not counts of ordinary detector histories. The preliminary draws were excluded from the estimates. The RMS pilot-to-production difference divided by combined S.E. was 0.980.
- [Signal checks](../heatmaps/simplified%20method/signal_checks.csv) reproduced 108 prior signal rows and computed 892 new ones across the five atom counts. All signs agreed between 401 and 801 points and the maximum relative change was 0.01824%. Seventeen Gauss–Legendre comparisons with the 801-point value differed by at most 0.00608%.
- [Projection checks](../heatmaps/simplified%20method/projection_summary.csv) cover all 100 six-atom settings with a short cluster, plus additional patterns at nine probes. The largest observed relative joint-density discrepancies with the unrestricted propagator at the production step were $8.49\times10^{-8}$ through four tags, $1.19\times10^{-5}$ through six and $1.68\times10^{-4}$ through nine. These are finite checks of the chosen orders, without a rigorous bound on the ratio. The [full sweep](../heatmaps/simplified%20method/projection.csv) includes intentionally inadequate lower orders.
- [Exact enumeration tests](tests.jl) checked all $4^8$ records in three short two-state examples. The three moment terms and their sum agreed within 1.26 Monte Carlo S.E. Forty-eight additional checks compared the density kernel with direct sparse propagation.
- [Timestep comparisons](../heatmaps/simplified%20method/timestep_comparison.csv) include the six original off-grid handoff benchmarks at $p=0.24,\beta=0.0999$ for both widths and all three original atom numbers. The new estimates at the fine step agree with the archived ordinary runs within 1.92 combined S.E. The off-grid benchmark never enters the heat map.
- The previous sampler generated [7.35 million ordinary paired histories](../heatmaps/simplified%20method/reference.csv) at six original settings, separate from production. The largest difference in the [comparison](../heatmaps/simplified%20method/comparison.csv) was 2.07 combined S.E. Both ordinary estimates at $M=4,p=0.35,\beta=0.10$ remain sensitive to single trajectories. The other ten pass the support and influence diagnostics. The [initial reference run](../heatmaps/simplified%20method/reference_initial.csv) is a subset of this sample. Two overlapping settings from the earlier search are also included as checks only. Neither met all the new precision and support criteria.

**Timestep sensitivity.** The [paired check](../heatmaps/simplified%20method/timestep.csv) compares 0.005 and 0.0025 using common random draws in an independent calculation. The absolute difference as a fraction of the finer estimate was 21.9% and 15.5% at $M=2,p=0.95,\beta=0.01$ for widths 2 and 3, and 43.5% at $M=6,p=0.05,\beta=0.10,w=3$. In the last case the bias nearly cancels. In the production calculation the signed ratio at width 2 is $-0.05147\pm0.00135$ and at width 3 it is $+0.003398\pm0.000313$. Two timesteps alone cannot establish the continuous-time limit. Sampling more trajectories at a fixed timestep does not eliminate this sensitivity.

## Reproduce

For an editable preview, open [bsr_all.ipynb](bsr_all.ipynb) with the Python kernel in `parameter_search/.venv` and choose **Run All**. Run `uv sync --locked` from this directory to set up the kernel on a fresh checkout. The notebook reads the saved CSV, applies [physrev.mplstyle](../../../../../physrev.mplstyle) by default and leaves PDF export off until you enable it in the last cell.

Run from this directory with Julia 1.12.7 and the parent project's locked uv environment. The first three commands use saved statistics and require no new Monte Carlo draws.

```sh
uv run --locked verify.py
uv run --locked analyze.py
uv run --locked plot.py
```

The [block archive](../heatmaps/simplified%20method/blocks.zip) holds disjoint sums for each point and width. To restore a local copy and resume, run the following commands. The Julia driver skips completed cells, checks the seed against the sampler source, and saves each block by atomic rename. A fresh calculation without restored blocks launches the grid. Avoid concurrent writers for the same point.

```sh
uv run --locked verify.py --restore
julia -t1 signals.jl
julia -t2 run.jl
uv run --locked analyze.py --archive
uv run --locked verify.py
uv run --locked plot.py
```

Use `julia -t1 run.jl 8 .25 .10 .0025` for one grid setting. The eight-atom basis needs more memory per thread than the smaller systems. To repeat the numerical checks, run the following before rebuilding the analysis.

```sh
julia -t1 tests.jl
julia -t1 check_signals.jl
julia -t1 projection.jl
julia -t1 projection7.jl
julia -t1 projection8.jl
julia -t1 sensitivity7.jl
julia -t1 sensitivity8.jl
julia -t1 timestep.jl
julia -t5 reference.jl
```

In [heatmaps.csv](../heatmaps/simplified%20method/heatmaps.csv), `bias` is the signed sum of `triple`, `pair` and `cube`. The columns `bsr`, `abs_bsr`, `se` and `relative_se` contain the signed ratio, magnitude, Monte Carlo S.E. and its fraction of the magnitude. The column `n` counts production draws. The `order` column is zero for full maps. The `step_shift` and `step_shift_se` columns are in signed B.S.R. units, and `step_shift_fraction` uses the finer estimate of the separate paired study. Empty timestep fields mean untested. All figures have PNG and vector PDF versions in [the figures folder](../heatmaps/simplified%20method/figures).
