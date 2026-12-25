# Direct quantum trajectories with pooled moments

The [finite-bin estimator in the supplement](<../../../../../physics bg/Claudio_s_Short_Paper/SM.tex#L2412>) combines the **trajectory means** of intensity, pair coincidences and triple coincidences. The simulation writes a new run to `heatmaps/original method/pooled/`. The earlier [checkpoint directory](../heatmaps/original%20method/blocks/) and [backup ZIP files](checkpoints/) contain sums of a different estimator. They lack the joint counts needed to reconstruct the new bootstrap. Leave them and their pause marker in place.

## Run, pause and resume

Run these commands from `SNR/auto/full_bias/parameter_search`. Use a Julia environment with the existing simulator dependencies and Distributions.jl. The monitor automatically initializes the deterministic signal input. Its default worker runs on six Julia threads with single-threaded BLAS.

```sh
out="heatmaps/original method/pooled"
uv run --locked "original method/monitor.py" --start
tail -n 6 "$out/monitor.log"
tail -n 3 "$out/run.log"
```

To pause, run `touch "$out/PAUSE"` and wait for the log to confirm the worker stopped at a block boundary. To resume an existing pooled run, check its checkpoint and move the pause marker before restarting.

```sh
out="heatmaps/original method/pooled"
uv run --locked "original method/verify.py" --partial &&
  { if test -f "$out/PAUSE"; then mv "$out/PAUSE" "$out/PAUSE.previous"; fi; } &&
  uv run --locked "original method/monitor.py" --start
```

The monitor refreshes the progress maps about once a minute using the cumulative statistics saved by Julia. A lock prevents concurrent monitors, and another protects the worker. Keep the machine awake. Check the logs after any interruption.

For a foreground run without the monitor, initialize the signed signal input once. Then run one of the Julia commands below. All three resume the same pooled grid.

```sh
uv run --locked "original method/signals.py"
julia --startup-file=no -t6 "original method/run.jl" 2 0.85 0.10
julia --startup-file=no -t6 "original method/run.jl" --once
julia --startup-file=no -t6 "original method/run.jl" --all
```

To rebuild and audit the plots with the monitor stopped, use the following commands. Omit `--partial` for final verification.

```sh
uv run --locked "original method/analyze.py"
uv run --locked "original method/verify.py" --partial
uv run --locked "original method/plot.py"
```

## Measurement and bootstrap

[trajectories.jl](trajectories.jl) uses [FullBias](../../g3c_SNR_full_bias_optimized.jl) for preparation, propagation and routing. The grid covers M = 2, 4, 6, drive p = 0.05, 0.15, …, 0.95 and coupling β = 0.01, 0.02, …, 0.10. For Γtot = 1, the drive amplitude is √p. The fixed-step simulation starts in the steady state and evolves the full resonant density matrix for T = 75 over 15,000 steps of 0.005.

Every emitted photon updates the state, including a missed photon. The same equal-probability splitter assignments produce both ideal and dead-time records. Detectors start ready. A detector recovers after more than 30 steps from the last registered click. Missed clicks do not extend the dead interval. Recovery crosses bin boundaries. Width 2 uses 37 complete bins with exposure 74. Width 3 uses 25 complete bins with exposure 75. The widths share histories and use the same fixed emission and splitter stream assignments as the earlier direct run.

For each width, [pooled.jl](../pooled.jl) accumulates the single, cross-arm pair and cross-arm triple counts at both detector settings as one six-tuple per trajectory. Grouping repeated tuples preserves their multiplicities and covariance. With N records, width w, exposure E = floor(T/w)w and summed counts A, P, R at a given detector setting, the sample means are

$$
\bar I=A/(NE),\qquad
\overline{G^{(2)}}=3P/(NEw),\qquad
\overline{G^{(3)}}=27R/(NEw^2).
$$

The connected estimator is evaluated once on all N records for each setting.

$$
\widehat G_{c,\tau}^{(3)}=\overline{G^{(3)}_\tau}
  -3\overline{G^{(2)}_\tau}\,\bar I_\tau+2\bar I_\tau^3,
\qquad
\widehat D=\widehat G_{c,0}^{(3)}-\widehat G_{c,\tau}^{(3)}.
$$

Each of 1,000 bootstrap replicates draws N complete tuples with replacement using multinomial frequencies and seed 12345. The code recomputes both connected estimates and their difference on the same resampled data. The sample standard deviations across replicates give `ideal_se`, `dead_se` and `bias_se`. One trajectory cannot establish an uncertainty. The signed B.S.R. and its error are `bias/abs(S)` and `bias_se/abs(S)`. The [signal extractor](signals.py) checks the 401- and 801-point full-master-equation QRT integrals and archived Gauss–Legendre checks. The signed three-time bin average is computed before taking its magnitude.

## Four-hour cutoff

The [criteria](criteria.toml) require a positive relative bootstrap SE of at most 10% and maximum single-record influence of at most 10%. For each paired trajectory let z be the difference of the two first-order changes in the connected polynomial, each evaluated along the displacement from its own sample mean. Influence is max(z²)/Σz². The linearization serves only as a diagnostic. The support fields report effective counts (ΣX)²/ΣX² for z², lost pair counts and lost triple counts. Their minima are zero. Unobserved losses cannot contribute to a bootstrap error, and cells may pass with no observed triple losses. The reported errors are pointwise estimates under adaptive stopping. They exclude timestep, quadrature and stopping-rule uncertainties.

The [scheduler](budget.jl) gives each active setting short visits, then approximately 2, 8 and finally 30 seconds per batch. Each width has its own status and shares the cost of sampling both. A resolved width is rechecked if its partner requires more data. A skipped width stays blank even if its partner continues. Sampling stops when no width remains pending.

At each block boundary a passing width is resolved. Otherwise it is skipped after four hours of cumulative sampling. The budget excludes setup, bootstrap and checkpoint overhead. Once at least 30 seconds have elapsed and influence passes, a positive finite relative error r gives a projected total sampling time of elapsed seconds times max(1, (r/0.10)²). An estimate above four hours also skips that width. This projection can be unstable near zero bias. Earlier within-trajectory bias projections are excluded from the new scheduling decisions.

## Output and verification

- `blocks/M_pp_bb.csv` contains paired batch metadata and cumulative summaries. The companion directory holds each width's joint histogram for every batch. Verify the digest and merge the counts before computing the nonlinear estimator. Julia commits the index after both histograms have been written. `sources.sha256` and `version.txt` protect the simulator, bootstrap, stopping rules, Julia and Distributions versions and signal input.
- `progress.csv` and `heatmaps.csv` are identical 600-row snapshots. Each physical trajectory contributes to both widths. Count it once. The [verifier](verify.py) checks all committed histogram digests and reconstructs the pooled estimates. It replays the Julia draws and independently calculates their standard errors in [Python](../pooled.py). The optional `--quick` flag skips resampling. The live monitor checks the index and summary during sampling and verifies the underlying histograms and bootstrap before final publication.
- `figures/bsr_progress.pdf` shows the absolute signed B.S.R. with pending values marked. A square means no lost triples, a triangle means sparse losses and a circle indicates other pending checks. White cells were skipped. The completed figure is `figures/bsr_all.pdf`. The other maps show relative bootstrap SE and sample counts. All figures also have PNG copies.
- The optional [benchmark](benchmark.jl) uses distinct histories. [forecast.py](forecast.py) retains historical timing scenarios only. Neither determines current acceptance.

## Tests

```sh
julia --startup-file=no -t6 "original method/runtests.jl"
uv run --locked "original method/test_analysis.py"
uv run --locked "original method/signals.py" --check
```

The signal check requires the initial signal extraction. The other tests use temporary checkpoints. The earlier study paused on 18 December 2026 at 381,869,760 trajectories across 300 settings, with 85 resolved, 169 skipped and 346 pending cells. The [19:29 backup](checkpoints/2026-12-18_192945_AEDT.zip) and [16:02 backup](checkpoints/2026-12-18_160235_AEDT.zip) preserve that history separately.
