# Dead-time bias and connected B.S.R.

From `SNR/auto/full_bias`, run the parameters in [run_simulation.jl](run_simulation.jl).

```sh
julia --threads 8 run_simulation.jl
```

The final lines give the signed [fixed-bin signal](../bsr_signal.jl#L60) and the connected B.S.R. ± paired standard error. The runner recomputes the signal from the configured steady state and bin width. It divides both `result.bias.G3c.mean` and `result.bias.G3c.sem` by the magnitude of that signal. If the signal vanishes, the ratio is undefined.

In Julia, `include("run_simulation.jl")` leaves `result.signal`, `result.bsr.mean` and `result.bsr.sem` available for inspection. For a custom configuration, call `FullBias.main(cfg; report_bsr=true)`.

## Bias only

To run the original parameter set without the signal calculation, use

```powershell
julia --threads 8 g3c_SNR_full_bias_optimized.jl
```

The simulation uses only Julia standard libraries and the existing [sparse model](../g3c_SNR_auto.jl). It leaves [the original full-bias script](../../g3c_SNR_full_bias.jl) unchanged. The defaults are four atoms, β = 0.08, Γtot = 1, α = √0.08, 2,000 trajectories of 15,000 steps over time 75, bin width 2, equal splitting and seed 1234. **The default detector dead time is zero**, so both records coincide. Width 2 retains 37 full bins and discards the last unit of time.

The shared solver fixes the drive phase so that α is real and nonnegative. Use `alpha=sqrt(P_in)` in the simulation units. Model preparation rejects negative or nonfinite amplitudes.

To inspect individual trajectories and counts, use the module from Julia.

```julia
include("g3c_SNR_full_bias_optimized.jl")
using .FullBias

cfg = configuration(alpha=sqrt(0.8), detector_dead_time=0.15)
model = prepare(cfg)
result = run_ensemble(model)
result.configured_dead_time.mean_G2_apparent
result.zero_dead_time.mean_G3_apparent
result.bias.G3c                   # primary Bias_tau_dd, with paired SEM
result.bias.G3                    # original triple-only bias
model.reference                   # equal-time steady-state moments
sample = simulate_trajectory(model, 1; records=true)
connected_G3(sample.configured_dead_time)
three_photon_coincidence_counter(sample.branch_record, cfg)
```

## Connected bias

For each trajectory $r$ and detector dead time $\tau$, including $\tau=0$, the simulation forms the [unnormalized connected moment](<../../../physics bg/Claudio_s_Short_Paper/SM.tex#L1077>) from the finite-bin estimates in that record.

$$
\widehat G^{(3)}_{c,\tau,r} =
\widehat G^{(3)}_{\tau,r}
-3\,\widehat G^{(2)}_{\tau,r}\widehat I_{\tau,r}
+2\,\widehat I_{\tau,r}^{\,3}.
$$

The signed difference uses the same photon history and splitter assignments for both detector records.

$$
D_r=\widehat G^{(3)}_{c,0,r}-\widehat G^{(3)}_{c,\tau,r},\qquad
\widehat{\mathrm{Bias}}_\tau=\frac{1}{N}\sum_{r=1}^N D_r,\qquad
\mathrm{SEM}=\frac{s_D}{\sqrt N}.
$$

Here $s_D$ is the sample standard deviation of the paired differences. Products are formed **before averaging**. This includes correlations between the estimated intensity and pair counts in a finite record. The separate [connected BSR analysis](../connected_bsr.jl#L223) estimates products of ensemble means using distinct trajectories, so its finite-record result can differ.

The raw intensity, pair and triple biases remain available through `result.bias.intensity`, `result.bias.G2` and `result.bias.G3`. The change to the bias definition is local to this folder.

## Calculation

The solver reuses the sparse steady-state solution, jump map and first-order no-jump update in `g3c_SNR_auto.jl`. At resonance a fixed phase transformation makes the density matrix real symmetric. The program checks that the initial state and both maps preserve this representation, then propagates the independent upper-triangle entries in two reusable buffers. It draws one emission variate at every original timestep. Small floating-point differences from the original DynamicSS solution and matrix multiplication order can change a trajectory when a draw is very close to the emission probability.

Each trajectory stores emission times, draws one detector per emission, and bins the same ideal and dead-time-filtered events together. A detector recovers only after the elapsed time **exceeds** the dead time. Missed photons still generate quantum jumps. The two random seeds are `seed + index` and `seed + trajectories + index`, so changing the ensemble size also changes routing. Use `records=true` to recover both step-by-step detector records, the emission record and the final complex density matrix for a selected trajectory.

The returned `intensity_apparent`, `G2_apparent` and `G3_apparent` follow the [finite-bin estimators](<../../../physics bg/Claudio_s_Short_Paper/SM.tex#L2352>). In each bin the weights are the sum of singles, the sum over all three distinct detector pairs and the product of the three counts. For equal splitting, multiply these totals by 1, 3 and 27 respectively, then divide by the number of bins and the corresponding power of the bin width. Unequal splitting uses the configured probabilities. Lowercase `g3_registered` uses the product of the observed arm rates and is undefined when any arm has zero counts.

## Validation

```powershell
julia --threads 4 runtests.jl
julia --threads 4 runtests.jl --legacy
julia --threads 8 runtests.jl --archive
```

- The standard suite loads the original counting functions directly. It checks multiplicities, partial bins, varying record lengths, splitting ratios, detector recovery, serial and threaded execution, and agreement with complex propagation for one, two, four and six atoms.
- `--legacy` additionally requires the original Julia packages DifferentialEquations, SteadyStateDiffEq and Distributions. It runs the old script in isolated modules, overriding parameters in memory and skipping the unused Plots import. It compares both maps, reference moments, individual jumps, arm labels, final states, complete trajectory and ensemble summaries, and paired bias. It also times three warmed-up single trajectories using the original 2,000-trajectory seed offset.
- `--archive` reads the existing data under `../bsr_dt005` and `../bsr_steps24975`. It compares all 2,500 saved triple counts for each of two and four atoms at both widths, plus singles, pairs and triples at five selected six-atom indices including known losses.

### Local reference comparison

In a reference run (four atoms, 2,500 trajectories, 15,000 steps over time 75, α = √0.8, seed 1234, width 2, dead time 0.15), the connected estimates averaged 0.000492780 at zero dead time and 0.000482517 with dead time. The signed bias was 0.000010263 with paired SEM 0.000209638. This run cannot resolve a nonzero connected bias. The same records gave a raw triple-only bias of 0.00116757 with SEM 0.00026715.

On Julia 1.12.7 the eight four-atom trajectories at the original duration and sixteen stronger-drive two-atom trajectories gave identical emission histories, detector records and count statistics in both implementations. The latter used α = √2.5, splitting probabilities (0.2, 0.3, 0.5), width 3 and dead time 0.15. The steady-state references were checked to relative tolerance 2 × 10⁻⁶ and the final density matrices to absolute Frobenius tolerance 10⁻⁷.

| Median per four-atom trajectory, 15,000 steps | Original | Optimized |
|---|---:|---:|
| Elapsed time | 1.162 s | 0.0141 s |
| Cumulative allocated bytes | 3,538,371,876 | 7,040 |

The timing includes both sets of moment estimates and excludes compilation and model preparation. Julia counts bytes allocated over the entire trajectory, including memory later reclaimed. Timings depend on hardware and system load.

Both 2,000-trajectory runs used the optimized code only. The weak-drive default sample contained zero registered triples, so it provides little information about the physical third-order moment. The example above with α = √0.8 and dead time 0.15 produced 580 ideal triples and 553 registered triples. This gives a raw triple-only bias of 0.00123142 with SEM 0.00026061.
