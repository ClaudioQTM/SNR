# Connected BSR and SNR parameter search

[Verify the snapshot](#verify-the-snapshot) · [Six-atom results](#first-extension) · [Pooled estimator](#estimator-and-open-checks) · [Earlier studies](#earlier-studies) · [Low-power search](#low-power-search) · [Reproduce the search](#reproduce)

## Current run

**Paused 25 December 2026 at 17:27 AEDT.** The $T=250$ grid has **3,106,600 of 4,000,000 trajectories**. The maps show partial results. One of 600 bin-width estimates passes the bias-to-signal ratio (BSR) precision checks. No setting passes at both widths. Leave [PAUSE](heatmaps/original_method_finite_trajectories/pooled/PAUSE) in place until resumption is requested.

The finite-trajectory study pools three moments across records before computing the connected correlator used for BSR and signal-to-noise ratio (SNR). The [low-power search](#low-power-search) at $T=75$ computed the correlator for each record first. The two studies use different estimators and acceptance criteria.

[BSR magnitude](heatmaps/original_method_finite_trajectories/pooled/figures/bsr_all.pdf) · [SNR](heatmaps/original_method_finite_trajectories/pooled/figures/snr_all.pdf) · [Relative BSR error](heatmaps/original_method_finite_trajectories/pooled/figures/relative_se_all.pdf) · [Sample counts](heatmaps/original_method_finite_trajectories/pooled/figures/samples_all.pdf) · [All 600 estimates](heatmaps/original_method_finite_trajectories/pooled/heatmaps.csv)

### Full six-atom grid

**6,600 of 900,000 additional trajectories saved.** Of the 90 remaining six-atom settings, 13 have 10,330 trajectories and 77 have 10,030. There are 893,400 left to sample. The ten previously extended settings remain at 20,000.

The [second extension](original_method_finite_trajectories/extend_m6_remaining.jl) targets 900,000 trajectories across the 90 settings with $p+10\beta<1.65$ at $M=6$. Its [separate checkpoints](heatmaps/original_method_finite_trajectories/pooled/extension_m6_remaining_20000/) use indices 10,001 through 20,000 of the original streams. Both extensions keep the $2^{50}$ routing offset, share each trajectory across both bin widths and combine paired count histograms before evaluating the nonlinear estimators. The target is 20,000 per $M=6$ setting and 10,000 per $M=2,4$ setting, for four million trajectories in total. The monitor checks all 420 previously completed rows against the triangle archive each time it publishes the maps.

The [worker](heatmaps/original_method_finite_trajectories/pooled/run.log) stopped at a paired checkpoint at 17:26:52. The [monitor](heatmaps/original_method_finite_trajectories/pooled/monitor.log) finished publishing the snapshot at 17:27:32. The [checkpoint ZIP](heatmaps/original_method_finite_trajectories/pooled_T250_2026-12-25_1727_AEDT.zip) and [checksum](heatmaps/original_method_finite_trajectories/pooled_T250_2026-12-25_1727_AEDT.zip.sha256) preserve this pause. See the [study guide](original_method_finite_trajectories/README.md) for recovery and resume instructions. The [10,000 baseline](heatmaps/original_method_finite_trajectories/pooled_T250_N10000/) and [previous triangle results](heatmaps/original_method_finite_trajectories/pooled_T250_M6_triangle/) are archived separately.

### Verify the snapshot

Run from `SNR/auto/full_bias/parameter_search`. This check reconstructs the CSV from paired blocks using saved bootstrap errors. It leaves the study paused.

```sh
uv run --locked --no-sync --no-cache python original_method_finite_trajectories/verify.py --partial
```

Add `--replay-extension` to replay every added checkpoint using saved errors for the earlier blocks. Omit `--partial` to require completion. With no arguments the verifier replays every original and added checkpoint. These checks launch no new trajectories.

### First extension

On 24 December 2026, the [first extension](original_method_finite_trajectories/extend_m6.jl) sampled the ten settings with $p+10\beta\ge1.65$ in 6.03 hours on six threads. The [archived maps](heatmaps/original_method_finite_trajectories/pooled_T250_M6_triangle/figures/) outline this upper-right triangle. Their results remain unchanged in the second extension.

**SNR exceeded 5 in 8 of 10 settings at $w=2$ and all 10 at $w=3$**, up from 6 and 5 respectively. At $w=2$, $(p,\beta)=(0.65,0.10)$ and $(0.75,0.09)$ remained below 5. At that stage of the grid, 23 cells at $w=2$ and 28 at $w=3$ exceeded 5. The [baseline review](original_method_finite_trajectories/audit_T250/README.md) flags two baseline low-drive cells with zero observed triples. Treat their high SNR with caution.

Both the BSR standard error and the standard error of the pooled dead-time correlator fell in all 20 updated rows. The median reductions relative to each row’s [10,000-record value](heatmaps/original_method_finite_trajectories/pooled_T250_N10000/heatmaps.csv) were 27.7% and 28.7%, respectively. The smallest relative BSR error was 21.1%, above the 10% target. The table shows signed BSR ± one bootstrap SE. The figure shows BSR magnitude.

| $p$ | $\beta$ | BSR, $w=2$ | SNR, $w=2$ | BSR, $w=3$ | SNR, $w=3$ |
|---:|---:|---:|---:|---:|---:|
| 0.65 | 0.10 | 0.0171 ± 0.0268 | 4.911 | 0.0238 ± 0.0198 | 5.326 |
| 0.75 | 0.09 | 0.1114 ± 0.0346 | 4.798 | 0.1006 ± 0.0322 | 5.201 |
| 0.75 | 0.10 | 0.0697 ± 0.0262 | 7.199 | 0.0686 ± 0.0243 | 7.777 |
| 0.85 | 0.08 | 0.0541 ± 0.0290 | 5.641 | 0.0956 ± 0.0361 | 6.385 |
| 0.85 | 0.09 | 0.1031 ± 0.0285 | 7.767 | 0.0872 ± 0.0221 | 9.490 |
| 0.85 | 0.10 | 0.0490 ± 0.0191 | 9.144 | 0.0800 ± 0.0169 | 9.883 |
| 0.95 | 0.07 | 0.1423 ± 0.0438 | 5.915 | 0.0914 ± 0.0360 | 6.237 |
| 0.95 | 0.08 | 0.0955 ± 0.0272 | 8.178 | 0.1057 ± 0.0248 | 7.234 |
| 0.95 | 0.09 | 0.0587 ± 0.0187 | 9.701 | 0.0840 ± 0.0187 | 11.027 |
| 0.95 | 0.10 | 0.0707 ± 0.0150 | 14.298 | 0.0725 ± 0.0153 | 12.928 |

### Baseline at 10,000 per setting

Every $(M,p,\beta)$ setting reached the 10,000-trajectory cap. Both bin widths use the same records, giving **3,000,000 trajectories across 300 settings**. For each $M$, the grid covers $p=P_{\rm in}/\Gamma_{\rm tot}=0.05,0.15,\ldots,0.95$ and $\beta=0.01,0.02,\ldots,0.10$. Each SNR column counts cells above 5 using unrounded values at $w=\Gamma_{\rm tot}t_{\rm bin}$.

| $M$ | Trajectories | SNR $>5$, $w=2$ | SNR $>5$, $w=3$ | BSR precision passes |
|---:|---:|---:|---:|---:|
| 2 | 1,000,000 | 6 | 7 | 0/200 |
| 4 | 1,000,000 | 8 | 11 | 0/200 |
| 6 | 1,000,000 | 7 | 5 | 1/200 |
| **All** | **3,000,000** | **21** | **23** | **1/600** |

**No setting passed the BSR checks at both widths.** The CSV records `status` per setting and `passed` per width. A pass requires positive relative BSR standard error at most 10% and maximum single-trajectory influence at most 10%. SNR has no stopping rule.

The sole pass was $(M,p,\beta,w)=(6,0.05,0.02,2)$ with signed BSR $5.199\pm0.464$ (one SE), relative SE 8.93% and SNR 0.104. Its bias is large despite the small relative SE. No lost pairs or triples were observed there. Changes in intensity still enter the pooled estimate, and the bootstrap cannot quantify losses absent from the sample.

### Estimator and open checks

The [study guide](original_method_finite_trajectories/README.md) and [configuration](original_method_finite_trajectories/study.toml) describe the direct simulation. In units of $\Gamma_{\rm tot}^{-1}$, each record spans 250 with 50,000 steps of 0.005 and detector dead time 0.15. The three arms have equal probability. Widths 2 and 3 use 125 and 83 complete bins, with exposures of 250 and 249 respectively.

For each detector condition $a\in\{0,\tau\}$, [pool the three moments](pooled.jl) across trajectories before forming the connected correlator. The CSV keeps the BSR sign. The map displays its magnitude.

$$
C_a=\overline{G^{(3)}_a}-3\overline{G^{(2)}_a}\,\overline{I_a}+2(\overline{I_a})^3.
$$

$$
\mathrm{BSR}=\frac{C_0-C_\tau}{|S|},\qquad
\mathrm{SNR}=\frac{|C_\tau-\mathcal I_{\widetilde G_c^{(3)}}|}{\mathrm{SE}_*(C_\tau)}.
$$

The [fixed references](heatmaps/original_method_finite_trajectories/signals.csv) are the signed quantum regression signal `S` and the connected Gaussian average `gaussian_c`. The 1,000 bootstrap replicates preserve the pairing between detector conditions. The BSR standard error is $\mathrm{SE}_*(C_0-C_\tau)/|S|$.

- **Manuscript.** [Eqs. (S91)–(S92)](<../../../../physics bg/Claudio_s_Short_Paper/SM.tex#L2412>) describe pooling and bootstrap resampling. The [SNR denominator](<../../../../physics bg/Claudio_s_Short_Paper/SM.tex#L2555>) now refers to Eq. (S92), although the [preceding text](<../../../../physics bg/Claudio_s_Short_Paper/SM.tex#L2519>) still describes a signal for each trajectory. The [simulation paragraph](<../../../../physics bg/Claudio_s_Short_Paper/SM.tex#L2499>) describes a different grid with $T=75$ and $M=2,4,6,7$. The [standalone runner](../run_simulation.jl) still uses the earlier [per-record calculation](../g3c_SNR_full_bias_optimized.jl#L269).
- **Timestep.** At $(M,p,\beta,w)=(2,0.95,0.01,2)$ the earlier [discrete moment check](simplified%20method/tagged.jl) gave ideal connected values $+2.1971\times10^{-6}$ and $-8.2769\times10^{-6}$ at steps 0.005 and 0.0025, versus $-1.4475\times10^{-5}$ from continuous quantum regression, in units of $\Gamma_{\rm tot}^3$. Convergence of the paired dead-time difference remains open. Bootstrap errors exclude this systematic uncertainty.

### Verification and archives

For the first extension, the [verifier](original_method_finite_trajectories/verify.py) reconstructed all 600 rows with the saved baseline errors and replayed the paired bootstrap at all 350 new checkpoints (700 width histograms). The ten settings cover contiguous indices 10,001 through 20,000. The 580 unaffected rows and 17,558 baseline checkpoint files matched the archive byte for byte. A separate recount from detector labels for the final 70 records at $p=0.65$, $\beta=0.10$ reproduced both width histograms. All 1,200 BSR and SNR labels matched the final CSV by position and rounded value.

Before the extension, all 400 earlier $M=2,4$ rows and 1,928 checkpoint files matched the [two-column archive](heatmaps/original_method_finite_trajectories/pooled_T250_M2_M4/) byte for byte. The [original checkpoints](heatmaps/original_method_finite_trajectories/pooled/blocks/) contain the completed 10,000 grid. All 17,558 checkpoint files matched the [archived baseline](heatmaps/original_method_finite_trajectories/pooled_T250_N10000/archive.sha256) before the extension.

- The [21 December backup](heatmaps/original_method_finite_trajectories/pooled_T250_2026-12-21_1733_AEDT.zip) ([checksum](heatmaps/original_method_finite_trajectories/pooled_T250_2026-12-21_1733_AEDT.zip.sha256)) contains only 320,364 of the final million $M=6$ records. Keep it separate from the completed grid. Its copy of `SNR/auto/full_bias/parameter_search/HANDOFF.md` preserves the full historical notes, including the trajectory uncertainty study and the old Krylov runtime estimates.
- The [archived $T=100$ run](heatmaps/original_method_finite_trajectories/pooled_T100/) also reached three million trajectories. Zero of 600 widths passed BSR precision. Use its archived verifier as described in the [study guide](original_method_finite_trajectories/README.md). A first-batch detector recount at $p=0.95,\ \beta=0.10$ reproduced both widths for all three atom counts at both durations. Matching indices share random prefixes, so the two runs are correlated.

## Earlier studies

The archived results below used the earlier per-record estimator. Their aggregate sums cannot reconstruct the current paired bootstrap. The ordinary and marked-time drivers have since switched to pooling.

- The [ordinary trajectory study](original%20method/README.md) at $T=75$ remains paused. The [monitor log](heatmaps/original%20method/monitor.log) records 381,869,760 trajectories on 18 December, superseding the earlier count of 366,550,038. Leave its [pause marker](heatmaps/original%20method/PAUSE) in place.
- [Marked-time sampling](simplified%20method/README.md) estimates population moments. Its uncertainty measures numerical integration error. Use the finite ensemble for photon-counting SNR. The [earlier 800 cells](heatmaps/simplified%20method/heatmaps.csv), [timestep comparison](heatmaps/simplified%20method/full_timestep_comparison.csv) and [trajectory uncertainty study](results/trajectory_uncertainty.csv) remain available.

## Low-power search

The lowest power confirmed on the [tested grid](report.md) was $(p,\beta)=(0.24,0.0999)$. All [eight rows](results/recommended.csv) passed at $\tau=0.15$ using the per-record estimator. At $\tau=0.25$ both widths failed for $M=2,4$. The selected point lies outside $p\le\beta$, and the global minimum remains open.

To check the saved results without running simulations, use `uv run --locked tests/verify_results.py` from this directory. **Restore the blocks before replaying the search.** See [Reproduce](#reproduce) for the commands.

| Location | Purpose |
|---|---|
| [scripts/](scripts/) | Julia commands for signals, search, confirmation and replay |
| [src/](src/) | Waiting-time sampler, counting statistics and reduced propagation |
| [analysis/](analysis/) | Python commands for checkpoints, summaries, figures and the LaTeX table |
| [tests/](tests/) | Julia tests and projection diagnostics, plus independent Python verification |
| [confirmations.csv](confirmations.csv) | Trajectory budgets by power and chain size |
| [results/](results/) | Cached signals, run manifest, checkpoint archive, tables and figures |
| `logs/` | Local run logs, ignored by Git |

See [ordinary runs](results/direct.csv) for the paired estimates and [all statistics](results/summary.csv) for the pilot data and covariance terms. The search keeps the original models, the manuscript and the editable simulation runner unchanged.

The [confirmation budgets](confirmations.csv) give the intended trajectory counts. A partially completed chain cannot enter the replacement table. The [trajectory scan](results/trajectory_scan.csv) shows cumulative statistics after each block. Successive rows from a run therefore overlap. The [candidate summary](results/candidates.csv) separates the two requested statistical tests from the timestep and loss diagnostics.

### Experiment

Write $p=P_{\rm in}/\Gamma_{\rm tot}$. Set $\Gamma_{\rm tot}=1$, $\alpha=\sqrt p$, and use an equal three-way splitter. The initial field and atoms are described by the steady state. All detectors start ready. Both bin widths and both detector dead times share photon events and splitter draws. The simulation lasts 75, with 37 complete width-2 bins or 25 width-3 bins. A missed photon still updates the quantum state and does not restart the dead time. The first allowed click is strictly later than the end of the recovery interval.

For ideal and filtered counts separately, the archived search computed the connected correlator within each record $r$ before averaging over records.

$$
C_{\tau,r}=\widehat G^{(3)}_{\tau,r}
-3\widehat G^{(2)}_{\tau,r}\widehat I_{\tau,r}
+2\widehat I_{\tau,r}^3,\qquad D_r=C_{0,r}-C_{\tau,r}.
$$

For independent ordinary histories, the signed BSR and its paired Monte Carlo standard error are

$$
b=\frac{\bar D}{|S|},\qquad s=\frac{\mathrm{sd}(D)}{\sqrt R |S|}.
$$

The products are formed before averaging. Rare losses of a triple and the two lower-order terms can partially cancel. Computing the variance of the full difference retains their covariance. The denominator treats the connected Gaussian reference as ideal. [The QRT integral](../../bsr_signal.jl) uses the signed difference with placement weight $6(w-v)/w^3$ for ordered delays $0\le u\le v\le w$. The 801-point grid determines the result. The 401-point check must preserve its sign and agree to 0.1%. For two and four atoms the steady state in the QRT calculation also uses a trace-constrained linear solve. All signals use the full master equation.

### Selection and interpretation

- The decision concerns a single pair $(p,\beta)$, with $0<\beta<0.1$. Evaluate $M=2,4,6,7$ at both widths with $\tau=0.15$. The search used $\tau=0.25$ as a separate sensitivity check because the caption and text differed at the time.
- Require $|b|+1.96s\le 0.30$ and $s\le 0.05$ for each fine-step estimate. These are pointwise Monte Carlo criteria. The intervals do not supply simultaneous 95% coverage over the table or the search.
- Compare $dt=0.0025$ to $dt=0.005$ using identical waiting-time and routing uniforms. Require $|\overline{\delta b}|+1.96\,\mathrm{SE}(\delta b)\le0.025$. Two steps test local sensitivity only.
- As safeguards for sparse records, flag fewer than 30 effective triple-loss records, fewer than 30 effective contributions to the second moment, a single trajectory providing over 10% of the uncentered second moment, or fewer than 30 changed records in the timestep comparison. These are numerical diagnostics chosen for this analysis. They do not guarantee a Gaussian sampling distribution. The effective counts use $(\sum x)^2/\sum x^2$, with $x$ equal to the triple loss or $D^2$, respectively.
- Only ordinary runs with independent validation seeds enter the proposed table. Rank passing confirmations by increasing $p$, then increasing $\beta$. A small BSR alone does not establish weak-drive perturbative accuracy, adequate experimental photon statistics, or immunity to homodyne imperfections.

#### Reading the data

- **Resolution** — The summary includes both steps. The direct and recommended files report the fine step. The columns ds, dsse and dbound give fine minus coarse BSR, its paired SE and the absolute shift plus 1.96 SE. Counts are per chain. Reusing one history across widths and dead times induces correlations across rows.
- **Losses** — The affected3 column counts records with a lost triple. The triple_support and support columns measure effective triple losses and second-moment contributions. The influence column is the largest individual squared contribution divided by their sum. The nshift column counts paired timestep differences that are nonzero.
- **Costs** — R05 estimates the ordinary sample size needed for SE at most 0.05. R30 estimates the size for 30 records with a lost triple. Given estimated ordinary per-record SD $s_1$ in BSR units and estimated loss probability $q$, these are $\lceil(s_1/0.05)^2\rceil$ and $\lceil30/q\rceil$. For $|b|<0.30$, projected_R takes their maximum with $\lceil(1.96s_1/(0.30-|b|))^2\rceil$. An unavailable estimate stays blank. These forecasts omit timestep and leverage tests, and their inputs can be noisy.
- **Selection** — stat_pass checks the two requested criteria. verified also requires ordinary fine-step data, signal convergence, adequate loss statistics and a passing timestep comparison. complete marks a run that reached its confirmation budget. In the candidate file, all_pass requires eight verified rows at full budget. The p_le_beta flag is a diagnostic for low power. It is not a perturbative error estimate.

### Algorithms

The [waiting-time calculation](../bias_mechanism/records.jl) samples discrete no-click intervals using $\Pr(K>k\mid x)=\mathrm{tr}(A^k x)$. Here $A$ is the unnormalized no-jump map of the original first-order timestep scheme. The simulation uses one random threshold per waiting time. The fast path precomputes the first-hit posterior and evaluates the propagator at later event times using three base-32 digits of the gap. The two- and four-atom calculations retain the full real symmetric representation.

The large chains use [two-sided Krylov projection](src/reduced.jl). Their unweighted trajectories draw from the ordinary waiting-time law of the projected maps. This introduces numerical approximation error distinct from Monte Carlo uncertainty. The saved tests compare selected histories to sequential propagation of the full maps, check forced ordinary and clustered jumps, and contrast the production order with order 224 using the same draws. They are finite numerical checks. The QRT denominator never uses this projection.

The weighted pilot uses the ordinary law with probability 1/4. Otherwise it chooses a random post-emission starting gap, uniformly from 1 through $K=\max(1,\mathrm{round}(75I))$, and tilts the next three gaps. Each tilted draw uses the ordinary gap distribution with probability 0.4, or that distribution conditioned on a gap within 0.15 or 3 with probability 0.3 each. Both limits are clipped to the remaining time. The ratio of tilted to ordinary gap density is

$$
h_j=0.4+0.3\,\mathbf{1}_{k_j\le a}/F_j(a)
       +0.3\,\mathbf{1}_{k_j\le b}/F_j(b).
$$

A censored final gap has ratio 0.4 and unvisited gaps have ratio 1. The full path weight averages over all possible starts,

$$
W=\left[0.25+\frac{0.75}{K}\sum_{i=1}^K h_i h_{i+1}h_{i+2}\right]^{-1}.
$$

The pilot estimates the mean from $WD$, its own variance from $(WD)^2$, and the ordinary second moment from $WD^2$. No self-normalization is used. Weights are at most four. Small pilot support makes trajectory projections uncertain. The independent zero-dead-time slope calculation in [slope_screen.jl](scripts/slope_screen.jl) uses the existing finite-record derivative to assess broad trends. Its linear extrapolation is excluded from validation.

### Reproduce

These commands apply only to the archived low-power search. For the paused $T=250$ grid, use [Verify the snapshot](#verify-the-snapshot) and the [finite-trajectory study guide](original_method_finite_trajectories/README.md).

Run these commands in this directory with Julia 1.12.7 and uv. Julia uses standard libraries. The Python dependencies are locked in this directory.

#### Rebuild the analysis from saved records

Restore the block files first. The figure command also regenerates the summary CSVs. The table command selects the lowest confirmed power. The report is written separately.

```sh
uv sync --locked
uv run --locked analysis/checkpoints.py restore
uv run --locked analysis/figures.py
uv run --locked analysis/table.py
uv run --locked tests/verify_results.py
```

#### Run the numerical checks

The first command exercises the sampler and statistics. The remaining commands check the signal quadrature and propagation approximation.

```sh
julia --threads 4 tests/runtests.jl
julia --threads 1 tests/signal_check.jl
julia --threads 1 tests/verify_projection.jl .30 .099 160
julia --threads 1 tests/verify_projection.jl .25 .0999 64
julia --threads 1 tests/verify_projection.jl .245 .0999 64
julia --threads 1 tests/verify_projection.jl .24 .0999 64
julia --threads 1 tests/verify_loss.jl
```

#### Resume or run simulations

[The run manifest](results/runs.csv) lists each task and the total number of independent histories. Restore the blocks before running `julia --threads 6 scripts/replay.jl` to skip finished work. With no blocks this command launches the entire search. To run individual stages use the following commands.

```sh
julia scripts/signals.jl
julia --threads 6 scripts/run.jl grid
julia --threads 6 scripts/refine.jl
julia scripts/drive_signal.jl
julia scripts/slope_screen.jl
julia scripts/signals.jl 6 .24 .0999 7 .24 .0999
julia --threads 6 scripts/confirm.jl .24
```

For a new point, first run `julia scripts/signals.jl M p beta`. Then use `julia --threads 6 scripts/run.jl stage M p beta total`. A stage beginning with `pilot` uses weighted sampling at the coarse step. Other stages use ordinary sampling at both steps, except `coarse` which runs only the coarse step. Large chains use projection order 79 for pilots, 64 for direct stages ending in `64`, and 160 otherwise. Choose a new stage for a fresh independent sample. Increasing the total resumes an existing sequence. Seeds use a stable digest of the stage and physical parameters plus the global trajectory index, with a fixed separate offset for the splitter. Do not run two writers for the same task or two simultaneous signal-cache writers.

Each checkpoint contains disjoint block sums and cross-products sufficient to recompute the paired statistics. The seconds column records elapsed batch time, shared across widths, dead times and resolutions. Count it once per batch. It excludes setup. The first call can include compilation. Elapsed times overlap for concurrent runs. The [independent check](tests/verify_results.py) reads the ZIP directly, checks the source digests and recomputes the selected values, errors and paired shifts without using the summary code.

The scratch folder `results/blocks/` is ignored by Git. After completing new jobs, run `uv run --locked analysis/checkpoints.py save` to update the archive, source digests and manifest. This also checks that emission and routing seed ranges are disjoint. If rebuilding without any cached signals, run `scripts/drive_signal.jl` after `scripts/replay.jl` to include the extra points used in the sign plot. Reordering reductions or changing the number of Julia threads can affect the final digits.
