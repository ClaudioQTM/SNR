# Dead-time BSR for fixed detection bins

The simulator counts triples in complete, non-overlapping bins of width $w$. As of 2026-12-14 all calculations in this directory use the same continuous fixed-bin average for the theoretical signal and its Gaussian reference. The measured bias and the saved trajectories are unchanged.

## Signal definition

For ordered delays $0 \leq u \leq v \leq w$, a triple can start anywhere in an interval of length $w-v$. Stationarity and the six time orderings give

$$
\Delta S(w)=S(w)-\widetilde S(w)
=\frac{6}{w^3}\int_0^w (w-v)\,dv\int_0^v du\,
\left[G^{(3)}(0,u,v)-\widetilde G^{(3)}(0,u,v)\right].
$$

The disconnected terms cancel, so the same formula holds for the difference of connected correlations. Integrate the signed difference before taking its absolute value. The factor of six applies only to the ordered integral. The detector estimator already counts all assignments.

[bsr_signal.jl](bsr_signal.jl) evaluates the cascaded master equation with forward and adjoint propagation. [fixed_bin.jl](fixed_bin.jl) integrates the upper triangle with trapezoids in $u$ and Simpson's rule in $v$. The 801-point result determines BSR. The nested 401-point grid checks numerical convergence. This quadrature grid is independent of the trajectory timestep.

In each run, `signals.csv` gives the fixed-bin averages of the unconnected moments $S$ and $\widetilde S$ in `ideal801` and `gaussian801`, their signed difference in `delta801`, and the coarse check in `delta401`. The maximum relative change under grid refinement is below 0.00014%. The optional [CPU check](check_qrt.jl) uses the same placement weight and compares 401-point grids in single and double precision. It changes the [sibling solver](../g3cDiff_QRT_CPU.jl) only in memory. All missing endpoints on its original grid have $v=w$, hence zero weight. Restoring those entries gives identical fixed-bin CPU signals for all six cases.

The [manuscript definition](<../../physics bg/Claudio_s_Short_Paper/SM.tex#L2405>) averages two forward delays uniformly. Its ratios use a different denominator. The [archived reports](legacy_forward/) preserve the earlier results and the endpoint investigation. Only historical comparisons read these archived estimates. New theory and BSR calculations do not depend on them. In the existing logs, entries labeled `Fixed-bin` identify the corrected reports. Older log entries and the original captured stdout record the earlier calculation.

## Saved results

Both runs used $\beta=0.08$, $\alpha=\sqrt{0.8}$, $\Gamma_{\rm tot}=1$, duration 75, dead time 0.15, equal splitting and seed 1234. Each used 2,500 trajectories for each of $N=2,4$ and 5,000 for $N=6$. Each trajectory was evaluated at both widths. The manuscript also includes $N=7$ and reports a timestep of 0.001.

| Steps | Timestep | Results | Signal | LaTeX |
|---:|---:|---|---|---|
| 24,975 | 1/333 | [Fixed-bin BSR](bsr_steps24975/comparison.csv) | [QRT](bsr_steps24975/signals.csv) | [Table](bsr_steps24975/bsr_table.tex) |
| 15,000 | 1/200 | [Fixed-bin BSR](bsr_dt005/comparison.csv) | [QRT](bsr_dt005/signals.csv) | [Table](bsr_dt005/bsr_table.tex) |

- [Two-run analysis](output/pdf/bsr_steps24975_analysis.pdf) and [paired comparison](bsr_steps24975/timestep_comparison.csv). Using the fixed-bin signal lowers the ratios by 14% to 24% compared with the archived forward averages. At $N=4$ both width intervals include 1 in both runs.
- [15,000-step report](output/pdf/bsr_comparison.pdf), [CPU signals](bsr_dt005/cpu_check.csv) and [CPU BSR](bsr_dt005/original_cpu_comparison.csv). The CPU results are diagnostic. The main estimates use double precision.
- [Original fixed-bin diagnostic](bsr_steps24975/fixed_bin_signals.csv). The six signed differences independently agree with the new implementation to relative tolerance $10^{-10}$.

For a trajectory with difference $D$ between ideal and registered triple weights, the paired bias sample is $27D/(B w^3)$. Width 2 uses 37 complete bins (time 74) and width 3 uses 25 (time 75). The BSR and SE divide the mean and standard error of these samples by $|\Delta S|$. The approximate intervals use ±1.96 SE with a zero lower bound. Sparse losses at $N=6$ limit precision. A zero observed loss would not establish a zero underlying bias.

The same seeds are used by trajectory index across timesteps, so changes use per-index paired differences. The largest change is 1.03 paired standard errors. The strict detector rule first allows another click on the same detector at a gap of 50/333 or 31/200, respectively. Timestep convergence remains open.

## Run or resume

Use PowerShell from this directory with Julia 1.12.7. The primary solver only needs the Julia standard library.

~~~powershell
julia --threads 8 test_bsr.jl
julia --threads 8 run_bsr.jl
~~~

Set `STEPS` in [run_bsr.jl](run_bsr.jl#L7) to a multiple of 75 for both widths to contain whole steps. The default is 24,975. Setting 15,000 selects `bsr_dt005`. Other counts select `bsr_steps<count>`. Keep checkpoints and settings together and run only one trajectory writer at a time. To track progress, run `Get-Content .\bsr_steps24975\run.log -Tail 5 -Wait`.

The default command resumes the Monte Carlo calculation, verifies sample records, then computes the theory and report. Use `--trajectories` for counts alone, `--theory` for signals alone or `--report` for updated theory, BSR and LaTeX from complete checkpoints. There is no need to regenerate trajectories after changing the theoretical average.

## Reproduce the checks and figures

The optional CPU check targets the 15,000-step folder and needs DifferentialEquations and SteadyStateDiffEq. After running it, refresh the baseline with `STEPS = 15_000` and `--report`. For the 24,975-step report use `STEPS = 24_975` and the same flag. The independent checks and Python reports below use the two completed runs, their archives, ReportLab and Windows fonts.

~~~powershell
julia --threads 8 check_qrt.jl
# Refresh reports as described above if needed.
julia fixed_bin_check.jl
python comparison_pdf.py
python analyze_bsr.py
~~~
