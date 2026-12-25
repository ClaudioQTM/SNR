# Pooled BSR and SNR at $\Gamma_{\rm tot}T=250$

**Paused 25 December 2026, 17:27 AEDT.** Leave [PAUSE](../heatmaps/original_method_finite_trajectories/pooled/PAUSE) in place until resumption is requested. The worker and monitor stopped after saving 6,600 new trajectories from the 900,000 requested for the remaining 90 settings. Thirteen settings resume at index 10,331 and 77 at 10,031. The ten earlier settings stay at 20,000. The [checkpoint ZIP](../heatmaps/original_method_finite_trajectories/pooled_T250_2026-12-25_1727_AEDT.zip) and [SHA-256 checksum](../heatmaps/original_method_finite_trajectories/pooled_T250_2026-12-25_1727_AEDT.zip.sha256) preserve this snapshot. The ZIP uses paths relative to the FiberAndAtom root. For recovery, extract to a separate directory and verify with the archived code before restoring any files.

**Full $M=6$ grid.** The [first extension](extend_m6.jl) added 10,000 records to each of the ten settings with $p+10\beta\ge1.65$. The [second extension](extend_m6_remaining.jl) adds 10,000 to each of the other 90 settings. Both widths share records 10,001 through 20,000. The two bin widths have separate histograms. The $M=2,4$ settings retain 10,000 trajectories each. See the [monitor log](../heatmaps/original_method_finite_trajectories/pooled/monitor.log) for progress and the [parameter search README](../README.md#current-run) for results.

The [10,000 baseline](../heatmaps/original_method_finite_trajectories/pooled_T250_N10000/) and [ten-setting extension snapshot](../heatmaps/original_method_finite_trajectories/pooled_T250_M6_triangle/) preserve the earlier results, figures, checkpoints, logs, sources and checksums. The original indices and histograms stay in `pooled/blocks/`. The [ten settings](../heatmaps/original_method_finite_trajectories/pooled/extension_m6_20000/) and the [remaining 90](../heatmaps/original_method_finite_trajectories/pooled/extension_m6_remaining_20000/) have separate manifests. Each manifest binds the corresponding Julia driver to the original source version and the baseline indices of the selected settings. Each new index row gives the actual added range and a cumulative summary combining the baseline and additional histograms. The CSV records the SHA-256 of the respective manifest in `version`.

Both extensions run to 20,000 even if both widths pass the BSR checks earlier. The status remains `pending` until the fixed budget is complete, then becomes `resolved` if both widths pass and `capped` otherwise. Use the [sample count map](../heatmaps/original_method_finite_trajectories/pooled/figures/samples_all.pdf) for exact counts in a live snapshot.

## Earlier T=250 checkpoints

The worker continues only pending settings from the next unsampled trajectory. The [restart backup](../heatmaps/original_method_finite_trajectories/pooled_T250_2026-12-21_1733_AEDT.zip) and its [SHA-256 checksum](../heatmaps/original_method_finite_trajectories/pooled_T250_2026-12-21_1733_AEDT.zip.sha256) preserve the 17:34 checkpoint for recovery. If necessary, extract the ZIP to a separate empty directory and verify it before restoring any missing files. It preserves paths relative to the FiberAndAtom project root.

**Combined grid for $M=2,4,6$.** On 20 December 2026 the worker resumed the completed $M=2,4$ study to sample the 100 new $M=6$ settings. Both bin widths share the same histories at each of the 300 settings. The [original two-column maps and checkpoints](../heatmaps/original_method_finite_trajectories/pooled_T250_M2_M4/) are saved separately, including the [400-row table](../heatmaps/original_method_finite_trajectories/pooled_T250_M2_M4/heatmaps.csv) and file checksums.

[study.toml](study.toml) sets the duration and atom counts for both the Julia worker and the Python analysis. Adding an atom count leaves existing seeds and checkpoint hashes valid. Changing the duration requires a separate output directory.

The monitor publishes the [600-row table](../heatmaps/original_method_finite_trajectories/pooled/heatmaps.csv), [absolute BSR](../heatmaps/original_method_finite_trajectories/pooled/figures/bsr_all.pdf), [SNR](../heatmaps/original_method_finite_trajectories/pooled/figures/snr_all.pdf), [relative standard error](../heatmaps/original_method_finite_trajectories/pooled/figures/relative_se_all.pdf) and [trajectory counts](../heatmaps/original_method_finite_trajectories/pooled/figures/samples_all.pdf). See the [monitor log](../heatmaps/original_method_finite_trajectories/pooled/monitor.log) for the latest progress.

**Read the status on each figure.** The monitor replaces these PDFs and matching PNGs approximately every minute. A complete map can contain imprecise estimates. On the BSR map a dot marks an unresolved width still being sampled and a cross marks an unresolved width at the cap. A zero is the sample estimate. A dash indicates an undefined quantity. For example, no observed losses can give zero BSR and an undefined relative error. An unseen rare event cannot contribute to the reported error.

## Archived run at $\Gamma_{\rm tot}T=100$

The [previous run](../heatmaps/original_method_finite_trajectories/pooled_T100/) includes the [600-row table](../heatmaps/original_method_finite_trajectories/pooled_T100/heatmaps.csv), [absolute BSR](../heatmaps/original_method_finite_trajectories/pooled_T100/figures/bsr_all.pdf), [SNR](../heatmaps/original_method_finite_trajectories/pooled_T100/figures/snr_all.pdf), all paired checkpoints, figures and logs for $M=2,4,6$. All 300 settings reached 10,000 trajectories and none of the 600 width estimates passed the BSR checks. The archive includes its own copy of the sources and references. From `parameter_search` check file integrity with

```sh
(cd heatmaps/original_method_finite_trajectories/pooled_T100 && shasum -a 256 -c --quiet archive.sha256)
```

To reconstruct the old table with the archived verifier, run the following from the same directory. Use `partial=False` for a full bootstrap replay.

```sh
uv run --locked --no-sync python - <<'PY'
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile
import sys
archive = Path("heatmaps/original_method_finite_trajectories/pooled_T100").resolve()
with TemporaryDirectory() as tmp:
    with ZipFile(archive / "sources.zip") as source:
        source.extractall(tmp)
    sys.path.insert(0, str(Path(tmp) / "full_bias/parameter_search/original_method_finite_trajectories"))
    from verify import verify
    assert verify(archive, partial=True)
PY
```

## Run and resume at $\Gamma_{\rm tot}T=250$

Run from `SNR/auto/full_bias/parameter_search`. The grid uses Julia 1.12.7, six Julia threads and one BLAS thread. The background processes run locally while the computer is awake. They do not restart automatically after reboot.

```sh
study=original_method_finite_trajectories
out="heatmaps/$study/pooled"
tail -n 5 "$out/monitor.log"
tail -n 3 "$out/run.log"
uv run --locked --no-sync python "$study/verify.py" --partial
```

**Pause** with `touch "$out/PAUSE"` and wait until the monitor logs `Paused`. The current paired block finishes first. **Resume** a stopped study with its existing checkpoints using the same Julia version and sources. Keep the original and simplified study folders in place.

```sh
study=original_method_finite_trajectories
out="heatmaps/$study/pooled"
if test -f "$out/PAUSE"; then mv "$out/PAUSE" "$out/PAUSE.2026-12-25-1727"; fi
uv run --locked --no-sync python "$study/monitor.py" --start --extend-m6-remaining
```

A file lock prevents a second monitor and Julia locks its own worker. Inspect both logs after any error. The monitor independently checks existing checkpoints before restarting. During the second extension it checks all 420 unchanged rows against the archived ten-setting snapshot at every publication. At completion it replays the 1,000 paired bootstrap draws at every checkpoint from both extensions. Use `verify.py --replay-extension` to repeat this audit, adding `--partial` for a live CSV. Calling `verify.py` with no arguments replays all original and added checkpoints. For a manual rebuild with the monitor stopped use `verify.py --publish` followed by `plot.py` through the same uv environment.

**Fresh setup only.** If the environment or deterministic reference files are missing, run these before starting. The references are independent of the length of the trajectory.

```sh
study=original_method_finite_trajectories
uv sync --locked
uv run --locked "original method/signals.py"
julia --startup-file=no "$study/signals.jl"
julia --startup-file=no "$study/check_gaussian.jl"
```

The signed QRT input comes from `heatmaps/original method/signals.csv` or its `pooled/` counterpart. This run reads the 600 signal rows and 20 Gaussian checks from `signals.csv` and `gaussian_checks.csv` in `heatmaps/original_method_finite_trajectories/`. Keep both files in place. All new paired blocks, source hashes, logs and figures go in its `pooled/` subdirectory. Use the pause marker in that subdirectory to control this study.

## What is sampled

[run.jl](run.jl) uses the original FullBias direct propagation and detector routing. The grid is $M=2,4,6$, $p=P_{\rm in}/\Gamma_{\rm tot}=0.05,0.15,\ldots,0.95$ and $\beta=0.01,0.02,\ldots,0.10$. Each record starts in the steady state with drive $\alpha=\sqrt p$ in units of $\Gamma_{\rm tot}=1$. There are 50,000 emission draws over $T=250$, with $\Delta t=0.005$. A missed photon still updates the atomic state. A detector recovers strictly more than 30 steps after its last registered click ($\tau_{\rm dd}=0.15$). Each detector has probability $1/3$.

The same emissions and detector assignments give both dead-time records and both widths. Width 2 uses 125 complete bins over time 250. Width 3 uses 83 complete bins over time 249, discarding the last 200 steps. Count trajectories once per $(M,p,\beta)$. The original seed assignment and $2^{50}$ routing offset are retained. Matching trajectory indices share a prefix with the $T=100$ and $T=75$ runs, so estimates across durations are correlated.

For each detector setting $a\in\{0,\tau\}$ average the three [finite-bin estimates](<../../../../../physics bg/Claudio_s_Short_Paper/SM.tex#L2412>) across all $N$ trajectories before applying the connected polynomial in Eq. (S91).

$$
C_a=\overline{\widehat G_a^{(3)}}-3\overline{\widehat G_a^{(2)}}\,\overline{\widehat I_a}+2(\overline{\widehat I_a})^3,\qquad D=C_0-C_\tau.
$$

Each bootstrap replicate draws $N$ full trajectories with replacement. Joint histogram multiplicities are sampled by a multinomial draw with the observed frequencies, keeping the three moments and two detector settings paired. Recompute $C_0^*, C_\tau^*$ and $D^*=C_0^*-C_\tau^*$ for each replicate. Eq. (S92) uses their sample standard deviations across $B=1000$ replicates with denominator $B-1$. The bootstrap RNG seed is 12345.

$$
\mathrm{BSR}=\frac{D}{|S|},\qquad
\mathrm{SE}(\widehat{\mathrm{BSR}})=\frac{\mathrm{sd}_*(D^*)}{|S|},\qquad
\mathrm{SNR}=\frac{|C_\tau-\mathcal I_{\widetilde G_c^{(3)}}|}{\mathrm{sd}_*(C_\tau^*)}.
$$

SNR uses the same pooled estimator as BSR. Subtracting the fixed Gaussian reference leaves the standard error unchanged. The CSV retains signed `bsr`, `abs_bsr`, `bsr_se`, pooled `mean_dead`, `se_dead` and signed `delta_dead`. Zero noise or fewer than two samples leaves SNR blank. Compare SNR alongside `n` because its value depends on the number of trajectories. There is no independent SNR stopping criterion.

[signals.jl](signals.jl) retains the signed QRT signal `S`. The archived `gaussian` includes disconnected terms. The SNR subtraction uses `gaussian_c`, the separate 801-point finite-bin average of the connected Gaussian correlator. The ordered-delay measure is $6(w-v)\,du\,dv/w^3$ for $0\leq u\leq v\leq w$. The computation checks its 401-point approximation and reconstructs the archived full Gaussian average. [check_gaussian.jl](check_gaussian.jl) also uses centered regression, explicit Wick contractions and independent Gauss–Legendre quadrature. The [20 checks](../heatmaps/original_method_finite_trajectories/gaussian_checks.csv) cover both widths for each atom count. The maximum relative discrepancy between 801 points and GL16 was $1.86\times10^{-5}$ or less.

## Original 10,000 grid stopping and verification

Every setting is sampled. The original staged batch sizes are clipped to the number remaining before 10,000. At each checkpoint, recompute the two BSR tests for both widths using **all** their shared records. A width passes when $0<\mathrm{SE}(\mathrm{BSR})/|\mathrm{BSR}|\leq0.10$ and $\max_r z_r^2/\sum_r z_r^2\leq0.10$. Here $z_r=\nabla D(\bar X)\cdot(X_r-\bar X)$ is the first-order influence of the paired six-moment record $X_r$ on the pooled bias. This diagnostic only affects the stopping rule. All reported SEs use the nonlinear bootstrap. There is no minimum event count and no time-based exclusion. The `passed` field is per width, while `status` applies to the setting.

- `pending` means more batches are needed.
- `resolved` means both widths pass at the current checkpoint, including a pass on the last record.
- `capped` means at least one width fails and the setting has reached 10,000. All estimates remain visible.

These are empirical pointwise errors under adaptive stopping. They do not establish simultaneous confidence coverage or control timestep error.

The index stores contiguous trajectory ranges, seeds, timings, cumulative summaries and checksums for the paired count histograms. Verification rebuilds the estimates and checks stopping decisions at each checkpoint. Live monitoring reuses the saved bootstrap errors. A full audit replays the draws in Julia and reconstructs the estimates and sample deviations in Python. Tests use temporary folders and the fixed references.

```sh
study=original_method_finite_trajectories
julia --startup-file=no -t6 "$study/runtests.jl"
julia --startup-file=no -t6 "$study/runtests.jl" --remaining
uv run --locked --no-sync python "$study/test_analysis.py"
# With an existing pooled snapshot
uv run --locked --no-sync python "$study/verify.py" --partial --replay
```

For foreground operation with the monitor stopped, `julia --startup-file=no -t6 "$study/run.jl" --all` resumes only the original grid. Replace `--all` with `--once` for one pass or `2 0.95 0.10` for a single setting. For the extension use `uv run --locked --no-sync python "$study/monitor.py" --foreground --extend-m6-remaining` to include verification and figure generation.
