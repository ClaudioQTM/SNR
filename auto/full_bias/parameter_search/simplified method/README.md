# Pooled connected B.S.R. from marked times

[Method and assumptions](method.md) · [Annotated heatmap notebook](bsr_all.ipynb) · [Manuscript definition](<../../../../../physics bg/Claudio_s_Short_Paper/SM.tex#L2412>)

The main calculation forms the connected polynomial **after** averaging the raw moments. It estimates the large-trajectory-ensemble limit of Eq. (S91). Each Monte Carlo draw integrates out unmarked photon histories. Its bootstrap measures the numerical uncertainty of that integration. For a finite ensemble of photon trajectories, use the [ordinary reference](reference.jl) or the dedicated [finite-trajectory study](../original_method_finite_trajectories/README.md). A marked-draw standard error cannot supply a photon-counting SNR.

The grid covers $M=2,4,6,7$, $p=P_{\rm in}/\Gamma_{\rm tot}=0.05,0.15,\ldots,0.95$, $\beta=0.01,0.02,\ldots,0.10$ and widths 2 and 3. The step is 0.0025, duration 75 and dead time 0.15 in units of $1/\Gamma_{\rm tot}$. Each arm has probability $1/3$. The solver uses full unprojected maps with time-table interpolation for $M=6,7$.

## Run and resume

Run from this directory. All new results live under `../heatmaps/simplified method/pooled/`. The parent directory holds the previous estimator's results and the reusable fixed `signals.csv` from the cascaded master equation. The former sums of connected products cannot reconstruct the required raw moments. They are excluded from the new calculation. If the fixed signal cache is absent, generate it with `julia -t1 signals.jl`.

For a single setting and a partial preview, use

```sh
julia -t1 run.jl 2 0.95 0.1 0.0025
uv run --locked analyze.py
uv run --locked verify.py --partial
uv run --locked plot.py --partial
```

For the entire grid, use

```sh
julia -t6 --heap-size-hint=8G run.jl
uv run --locked analyze.py --archive
uv run --locked verify.py
uv run --locked plot.py
```

A width is committed atomically when it passes the quality checks or reaches the draw cap. The runner checks source hashes, Julia version, file checksum and seed identity on resume. Only one writer is permitted. If only the pooled archive remains, run `uv run --locked verify.py --restore` before resuming. A fresh runner without the restored records will resample. The independent pilot uses 65,536 draws and each main calculation starts with at least 16,384. The default maximum is 2,097,152 main draws. Weak or cancelling biases may need many more. For example, rerun with `MARKED_DRAW_CAP=4194304 julia -t6 run.jl` to replay and extend capped cells. Completed cells are skipped. The minimum configurable cap is 262,144. Rebuild the summary and archive after extending.

`progress.csv` has all 800 slots. Unsampled estimates are blank. `heatmaps.csv` is published when every cell has an estimate. Check `resolved` even on a complete grid. B.S.R. colors show the magnitude of the signed ratio. Unresolved estimates appear as gray cells with crosses. The signal panel is independent of sampling and the count panel includes all sampled cells. White circles mark timestep shifts above 10% if the separate checks are available. In the notebook, set `partial=True` to show the current progress and adjust `bsr_threshold` for orange circles around small resolved values. PDF export defaults to off.

## Validation

The optional timestep comparison uses separate draws. Its fractional shift is shown only when the fine-step estimate has a positive relative SE of at most 10%. A circle flags a point estimate for further study. Check `step_shift_se` and `step_fine_relative_se` before interpreting it. The signed shift and its paired SE remain available even when the fraction is undefined or too imprecise to display.

- `julia -t1 tests.jl --short` checks the bootstrap against explicit resampling and exact enumeration of all $4^8$ hidden-state histories on short records. Omit `--short` for direct sparse density checks.
- `julia -t1 matched_check.jl 2 0.95 0.1 2` reproduces the raw loss means, support and every bootstrap mean in the specified cell.
- `julia -t2 reference.jl 2 0.85 0.10 10000` runs ordinary paired photon trajectories with their own bootstrap at two resolutions. Omit the four arguments to run the larger original validation schedule and produce `reference.csv` for comparison in `analyze.py`. Only this reference retains the historical order-160 approximation for $M\ge6$. The finite-ensemble nonlinear expectation may differ from the marked population target.
- `julia -t2 timestep.jl` performs the optional paired resolution checks for the marked estimator. Rerun the analysis after these checks. The scripts named `projection*`, `sensitivity*` and `historical_*` preserve historical projection diagnostics only.
