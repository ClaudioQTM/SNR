# Lower-power test of detector dead time

**Use $P_{\rm in}=0.24\,\Gamma_{\rm tot}$ and $\beta=0.0999$ for a dead-time benchmark at $\tau_{\rm dd}=0.15/\Gamma_{\rm tot}$.** This was the lowest power confirmed across the entire table in this search. It reduces the original power by 70% and raises the coupling from 0.08 to just below the requested ceiling. With $p/\beta=2.40$ and a change in sign of the signal relative to weak drive, retain the manuscript's caveat about perturbative accuracy.

[Proposed LaTeX table](results/bsr_table.tex) · [Both dead times in CSV](results/recommended.csv) · [Drive and coupling heatmaps](results/figures/screen.png) · [Trajectory convergence](results/figures/trajectories.png)

## Confirmed results

Each trajectory lasts $75/\Gamma_{\rm tot}$. Use $dt=0.0025/\Gamma_{\rm tot}$ (30,000 steps). One set of ordinary trajectories per chain supplies both widths, the ideal reference and both detector settings. Entries are signed connected BSR ± one paired Monte Carlo SE. The last column is the larger primary upper bound across widths.

| $M$ | Trajectories | 0.15, width 2 | 0.15, width 3 | 0.25, width 2 | 0.25, width 3 | Worst $U$ at 0.15 |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 50,000,000 | 0.2608 ± 0.0073 | 0.2515 ± 0.0058 | 0.4376 ± 0.0094 | 0.4110 ± 0.0075 | 0.2751 |
| 4 | 20,000,000 | 0.2054 ± 0.0105 | 0.2088 ± 0.0087 | 0.3513 ± 0.0139 | 0.3526 ± 0.0112 | 0.2259 |
| 6 | 720,000,000 | 0.0326 ± 0.0032 | 0.0416 ± 0.0024 | 0.0724 ± 0.0040 | 0.0859 ± 0.0030 | 0.0462 |
| 7 | 650,000,000 | −0.0962 ± 0.0059 | −0.0834 ± 0.0044 | −0.1344 ± 0.0076 | −0.1114 ± 0.0057 | 0.1077 |

**At 0.15 all eight cells pass.** The largest SE is 0.01046 at $M=4$, width 2. The largest $U$ is 0.27509 at $M=2$, width 2. **At 0.25 both widths fail for two and four atoms.** The dead time in the manuscript paragraph must agree with the table if these results are used. The proposed fragment uses the label `tab:connected-bsr-search`. The existing manuscript and simulation runner were left unchanged.

The negative seven-atom bias follows from the connected subtraction. At width 2, losses in the triple term, the pair–intensity term and the intensity cube contribute $+0.06367-0.26598+0.10614=-0.09617$ in BSR units. A negative ratio means the filtered connected estimate is larger on average.

![Both dead times, primary errors and paired resolution shifts](results/figures/validation_0_24.png)

## How much simulation is needed

The two tested steps are $0.005$ (15,000 steps) and $0.0025$ (30,000 steps). For each chain the table gives the larger projected sample counts across widths at 0.15, the observed triple losses, the elapsed sampling time for the two steps together and the larger paired step bound $|\Delta b|+1.96\,\mathrm{SE}(\Delta b)$. Durations overlap because several local jobs ran concurrently. They depend on hardware and workload.

| $M$ | Estimated records for SE ≤ 0.05 | Estimated records for 30 triple losses | Observed loss records, 2 / 3 | Sampling minutes | Step bound |
|---:|---:|---:|---:|---:|---:|
| 2 | 1.07 million | 0.17 million | 9,012 / 20,663 | 7.6 | 0.00415 |
| 4 | 0.87 million | 6.06 million | 99 / 215 | 22.4 | 0.00217 |
| 6 | 2.92 million | 55.67 million | 388 / 645 | 54.5 | 0.00069 |
| 7 | 9.02 million | 168.10 million | 116 / 187 | 30.3 | 0.00187 |

The SE target alone understates the cost of resolving rare losses in the longer chains. The listed projections use the final empirical moments and do not ensure the full criteria will pass. For $M=2$, allowing for the narrow margin to the BSR threshold raises the projected count to 6.66 million. The count in the proposed table is the actual number used, without a claim of minimal cost.

At $M=6$, one trajectory contributed 24.5% of the second moment at width 2 after the initial 180 million records. We extended that same sequence to 720 million, reducing its share to 6.95%. We retained every trajectory. Across the final eight cells the lowest effective count for triple losses is 92.1, the lowest effective count for the second moment is 105.0, and at least 205 paired records change with timestep. The largest step bound is below the 0.025 tolerance.

The [trajectory scan](results/trajectory_scan.csv) records cumulative estimates at each completed block. For a less expensive confirmed alternative, [0.245](results/figures/validation_0_245.png) passed all eight cells with 829 million trajectories in total and worst $U=0.2732$. [0.25](results/figures/validation_0_25.png) passed with 764 million and worst $U=0.2580$. Both use $\beta=0.0999$. At [0.30 and $\beta=0.099$](results/figures/validation_0_3.png), all eight cells met the two requested statistical criteria, but both seven-atom cells had excessive single-record influence. Only the first three settings passed every diagnostic.

## Scope

The target is **one** pair $p=P_{\rm in}/\Gamma_{\rm tot}$ and $\beta<0.1$ for both widths and all four chains in [Experimental Imperfection I](<../../../../physics bg/Claudio_s_Short_Paper/SM.tex#L2464>). All times are in units of $1/\Gamma_{\rm tot}$. The decision uses dead time 0.15 as in the caption. The paragraph above the table says 0.25, so the same simulated records were also processed at 0.25.

The estimator is the signed mean difference of **connected** estimates on the same record, divided by the magnitude of the fixed-bin quantum regression signal. The signal is averaged before taking the absolute value. We require both $U=|\mathrm{BSR}|+1.96\,\mathrm{SE}\le0.30$ and $\mathrm{SE}\le0.05$ in every cell. The Monte Carlo errors are pointwise and conditional on the numerical model. The [method and reproduction notes](README.md) describe the paired timestep check and extra safeguards against sparse loss statistics.

## What limited the drive

- The [coarse screen](results/figures/screen.png) covers 18 powers from 0.005 to 0.70 and 11 couplings from 0.01 to 0.099, initially at $M=2,4$. Refinement added 78 distinct pairs at $p=0.040$–$0.065$ and $0.225$–$0.300$ with step 0.005 and $\beta\in\{0.095,0.0975,0.099,0.0999\}$. The 276 pairs exclude the original high-power comparison. Each screen used 4,096 weighted records per chain. Seven pairs also received 65,536 weighted records each at $M=6,7$. Eight additional weak-drive or small-coupling checks used 1,048,576 weighted records each.
- The [first derivative at zero dead time](results/slopes.csv) helped find promising regions even where a short Monte Carlo run missed losses. We used the linear estimate at 0.15 and the weighted pilots only to guide the search. The [ordinary runs](results/direct.csv) use independent seeds at both requested timesteps. Unpromising points stopped after a subset of chains.
- The original setting $p=0.8,\ \beta=0.08$ gave $0.1176\pm0.0221$ for four atoms at width 2 in 200,000 new records. This agrees within sampling uncertainty with the [archived connected value](../bias_mechanism/README.md#L88) of $0.1292\pm0.0225$. Only the two requested timesteps were run here.

### Weak drive and smaller coupling

**No common setting was confirmed for $p\le\beta$ or for $\beta\le0.05$.** In the former region, the smallest two-atom estimate from the derivative screen, taking the worse width, was 0.362 at $(0.05,0.0999)$. The ordinary runs below show why increased precision alone may not solve the problem. The last column counts records with at least one lost triple in each width. The paired bias can be nonzero even when no triple is lost because the pair and intensity terms also change.

| $p$ | $\beta$ | $M$ | Records | Width 2 | Width 3 | Loss records, 2 / 3 |
|---:|---:|---:|---:|---:|---:|---:|
| 0.050 | 0.0999 | 2 | 30 million | 0.317 ± 0.017 | 0.375 ± 0.018 | 1 / 5 |
| 0.050 | 0.0999 | 4 | 6 million | 0.981 ± 0.098 | 0.936 ± 0.108 | 0 / 0 |
| 0.055 | 0.0999 | 2 | 5 million | 0.330 ± 0.033 | 0.348 ± 0.041 | 0 / 1 |
| 0.080 | 0.0900 | 2 | 5 million | 0.312 ± 0.041 | 0.390 ± 0.043 | 3 / 13 |
| 0.050 | 0.0500 | 2 | 6 million | 0.801 ± 0.234 | 0.996 ± 0.231 | 7 / 22 |
| 0.100 | 0.0500 | 2 | 4 million | 0.799 ± 0.185 | 1.028 ± 0.159 | 100 / 241 |

All entries use the fine step and dead time 0.15. Very sparse counts can make the standard error misleadingly small. At $p=0.05,\ \beta=0.0999$ the additional weighted four-atom check gave 0.995 and 0.924. Its loss rates suggest several billion ordinary trajectories for just 30 lost-triple records per width. These are rough projections.

For $\beta\le0.05$, the best two-atom point from the derivative screen was $p=0.70,\ \beta=0.05$ with a worst-width linear estimate of 0.677. The 500,000-record ordinary check gave $0.658\pm0.247$ and $0.554\pm0.177$. No weak-coupling point reached full validation.

### Near the statistical threshold

For a common budget of **30 million** ordinary two-atom records per power at $\beta=0.0999$, the limiting case was width 2. All three runs used new seeds independent of exploratory checks and full-table confirmations.

| $p$ | Width 2 | $U_2$ | Width 3 | $U_3$ |
|---:|---:|---:|---:|---:|
| 0.230 | 0.2947 ± 0.0109 | 0.3160 | 0.2745 ± 0.0084 | 0.2910 |
| 0.235 | 0.2943 ± 0.0101 | 0.3142 | 0.2583 ± 0.0079 | 0.2739 |
| 0.240 | 0.2767 ± 0.0095 | 0.2954 | 0.2509 ± 0.0074 | 0.2655 |

Both lower powers missed the requested bound. Their central estimates are close enough to 0.30 that greater sample sizes could change the decision. The grid and allocation do not establish a global minimum. The initial 5.5-million-record run at 0.240 also missed the bound, with $U_2=0.3490$ and $U_3=0.3076$. The 30-million comparison and the independent 50-million confirmation both passed. No exploratory records entered the proposed table.

[Two-atom drive scan](results/figures/drive.png) · [Candidate summary](results/candidates.csv) · [All block totals and covariance terms](results/summary.csv)

## Perturbative interpretation

At $\beta=0.0999$, the signed fixed-bin signal changes sign between $p=0.05$ and 0.24 for **both** widths at $M=2,4$. For example, $S$ at $M=2,\ w=2$ changes from $-2.812\times10^{-7}$ to $+2.595\times10^{-5}$ in units of $\Gamma_{\rm tot}^3$. The ratio $S/P_{\rm in}^3$ varies strongly with drive. Reducing the power can shrink the denominator, especially near a cancellation. Increasing trajectory count reduces sampling uncertainty and cannot remove a physical dead-time bias.

![Signed bin signal as a function of power](results/figures/signal.png)

A passing dead-time comparison alone cannot establish the accuracy of a weak-drive approximation, the precision of a measured non-Gaussian signal or the validity of an ideal homodyne reference. The model starts in steady state and holds the record duration at 75. Products of sample moments are formed inside each record. The results therefore describe the manuscript's finite-record measurement protocol.

## Numerical checks

- The [Julia test suite](results/tests.txt) passed 1,834 checks, including comparisons with the original routing and connected estimator, paired step differences and pilot weights.
- [Signed signals](results/signals.csv) use the full cascaded master equation. At $p=0.24$ the largest 401-to-801 grid change was $2.47\times10^{-6}$ relative. [Independent Gauss–Legendre integration](results/gauss_check.csv) agreed with the 801-point results within $8.23\times10^{-7}$ relative. An additional sign-scan point at $M=4,\ p=0.12,\ w=3$ was near cancellation and failed the 0.1% grid-change test. It played no role in selection.
- The two- and four-atom runs retained the full propagation maps. The larger chains used a two-sided Krylov approximation of order 64 for $p=0.24,0.245,0.25$ and 160 for 0.30. At $p=0.24$ the [projection check](results/projection_024.txt) matched all 16 sampled uncompressed histories. Among 100,000 paired histories compared with order 224 across both large chains and both steps, two event lists differed, with no change to the measurements. [Checks emphasizing rare losses](results/loss_projection.txt) also found no change in the connected differences for the sampled paths. The projection tests provide numerical evidence and no rigorous error bound. Monte Carlo SE excludes projection, quadrature and time discretization errors.
- Timestep comparisons use matched random draws at 0.005 and 0.0025. Only local sensitivity can be assessed with two resolutions. Selection across powers and cells means the individual intervals do not give simultaneous 95% coverage.
