# Physics review of the pooled BSR and SNR maps

24 December 2026 · [BSR magnitude](../../heatmaps/original_method_finite_trajectories/pooled_T250_N10000/figures/bsr_all.pdf) · [SNR](../../heatmaps/original_method_finite_trajectories/pooled_T250_N10000/figures/snr_all.pdf) · [Cell checks](cells.csv) · [Manuscript](<../../../../../../physics bg/Claudio_s_Short_Paper/SM.tex>) · [Current results](../../README.md#current-run)

This review covers the archived 10,000-record grid. See the [first extension](../../README.md#first-extension) for the later results at the ten extended settings.

**The two maps use the same trajectories and agree with the manuscript's pooled estimator.** The implementation matches the cascaded dynamics and detector model through first order in the timestep. Before using the maps in the paper, reconcile the later estimator definitions, identify the grid separately from the benchmark tables and flag cells with no observed triples.

## Which SNR values need caution?

The [original table](../../heatmaps/original_method_finite_trajectories/pooled_T250_N10000/heatmaps.csv) gives 21 cells above 5 at $w=2$ and 23 at $w=3$. Of all 600 cells, 18 have zero triple products in **both** detector conditions. Two of those exceed 5. Both have $p=0.05$ and $w=2$.

| Original line | $M$ | $\beta$ | Pooled SNR | Expected ideal triple products | Probability of zero ideal triples |
|---:|---:|---:|---:|---:|---:|
| [18](../../heatmaps/original_method_finite_trajectories/pooled_T250_N10000/blocks/2_05_09/) | 2 | 0.09 | 7.062 | 2.885 | 5.78% |
| [410](../../heatmaps/original_method_finite_trajectories/pooled_T250_N10000/blocks/6_05_05/) | 6 | 0.05 | 5.186 | 0.701 | 49.90% |

With no observed triple products, every bootstrap draw fixes the $G^{(3)}$ term at zero. The lower moments still fluctuate. One additional triple product alone contributes $27/(10{,}000\times125\times 2^3)=2.70\times10^{-6}$ to pooled $G^{(3)}$, larger than either reported connected SE ($1.18\times10^{-6}$ and $4.57\times10^{-7}$). Treat both ratios as unreliable for detection. The remaining 42 cells above 5 each have at least 634 registered triple products. This count alone does not establish significance. The numerator includes detector bias. Use unrounded SNR for thresholds, since line 457 displays 5 for 4.9742.

**BSR precision.** None of the 44 cells with SNR above 5 passes the BSR precision tests. The sole pass in 600 is [line 404](../../heatmaps/original_method_finite_trajectories/pooled_T250_N10000/blocks/6_05_02/), $(M,p,\beta,w)=(6,0.05,0.02,2)$. Its signed BSR is $5.199\pm0.464$ (one SE), with SNR 0.104. The counts changed from $(76{,}557,1{,}562,11)$ to $(76{,}430,1{,}562,11)$ for singles, pairs and triples. Only the intensity changed. Across the grid 100 cells lost no triples, 30 lost no pairs and two lost no singles. The [criteria](<../../original method/criteria.toml>) allow a pass without observing any pair or triple losses. Empirical resampling cannot capture missing loss events.

## Settings and physics

Times below use $\Gamma_{\rm tot}^{-1}$. The [study](../study.toml) and [finite runner](../run.jl#L6) set the duration, overriding the separate ordinary study's 75.

| Quantity | Verified result |
|---|---|
| Grid | $M=2,4,6$, $p=P_{\rm in}/\Gamma_{\rm tot}=0.05,0.15,\ldots,0.95$, $\beta=0.01,0.02,\ldots,0.10$ |
| Sampling | 10,000 records per setting, 300 settings, three million trajectories with distinct emission seeds. Both widths share emissions and assignments. |
| Evolution | Steady-state start, $\Gamma_{\rm tot}=1$, real $\alpha=\sqrt p$, $T=250$, $h=0.005$, 50,000 steps. At most one output count per step. |
| Detection | Three initially ready arms with probabilities $1/3$. Compare ideal detection to $\tau_{\rm dd}=0.15$. Steps 1–30 after a registered click are blocked in that arm. Step 31 is eligible. |
| Bins | $w=2$ uses 125 complete bins, exposure 250. $w=3$ uses 83 complete bins, exposure 249. The last 200 steps are discarded only for the latter. |
| Inference | 1,000 paired trajectory bootstrap replicates per cell. A pass requires positive relative BSR SE at most 10% and maximum individual influence at most 10%. Only BSR controls stopping. |

- **Dynamics.** [Generator](../../../../g3c_SNR_auto.jl#L195) and [conditional step](../../../g3c_SNR_full_bias_optimized.jl#L85) agree with the manuscript at lines 164–171, 2180–2212 and 2259–2345. With $A=\sqrt p\,I-i\sqrt\beta\sum_j\sigma_j^-$ and $\mathcal J\rho=A\rho A^\dagger$, the unnormalized maps are $h\mathcal J$ and $I+h(\mathcal L-\mathcal J)$. Their sum gives the cascaded step, including unmonitored losses. Dividing the no-click state by its computed trace agrees with the expanded equation through order $h$.
- **Detection.** [Routing](../../../g3c_SNR_full_bias_optimized.jl#L166) follows the ideal jumps. A missed count still updates the atom state and leaves the previous registered time unchanged. Recovery continues across bin boundaries. The [seed allocation](<../../original method/trajectories.jl#L16>) separates emission and routing streams. The runner uses $2^{50}$ as their offset, with the actual sample cap set separately.
- **Counting.** [Pooled moments](../../pooled.jl#L87) match lines 2352–2415. With $b$ complete bins, divide total singles, all distinct-arm pair products and triple products by $Nbw$, $Nbw^2/3$ and $Nbw^3/27$, respectively. The estimator targets a bin average. The [reference calculation](../signals.jl#L14) uses the connected Isserlis expression and the [ordered-bin weight](../../../../fixed_bin.jl) $6(w-v)/w^3$ for $0\le u\le v\le w$. The 20 [saved quadrature checks](../../heatmaps/original_method_finite_trajectories/gaussian_checks.csv) differ from the 801-point Gaussian reference by at most $1.86\times10^{-5}$ relatively.

## Changes needed in the manuscript

1. **Use one estimator throughout.** Lines 2412–2450 match the maps. Lines 2472, 2531–2535 and 2553–2598 use per-trajectory products or errors. For each condition $a$, pool the moments first. For each bootstrap draw use the same sampled trajectory indices for both detector conditions and all three moments. With $G_{\rm ref}$ the fixed finite-bin connected Gaussian average, the [map definitions](../run.jl#L53) are

   $$
   C_a=\overline{G_a^{(3)}}-3\overline{G_a^{(2)}}\,\overline I_a+2(\overline I_a)^3,\qquad
   D=C_0-C_\tau,\qquad
   \mathrm{BSR}=D/|S|,\qquad
   \mathrm{SNR}=\frac{|C_\tau-G_{\rm ref}|}{\mathrm{sd}_*(C_\tau^*)}.
   $$

   The BSR map shows the magnitude. The BSR standard error is $\mathrm{sd}_*(D^*)/|S|$. Each bootstrap SD already estimates the SE. Applying the later per-record prescription to the same histograms changes 29 BSR signs and 58 signs of the inferred deviation. It gives 42 cells above 5. For $(6,0.95,0.10,2)$ it gives BSR 0.0832 and SNR 9.599, compared with 0.0918 and 10.127 in the maps.

2. **Separate the older benchmark tables.** Line 2499 describes $T=75$, $p=0.8$, $\beta=0.08$, $M=2,4,6,7$ and $\tau_{\rm dd}=0.25$. Both captions specify 0.15 (2504–2506 and 2605–2611). The grid contains neither $p=0.8$ nor $M=7$. Verify the historical table settings from their own records. Use $t_{\rm bin}$ for widths 2 and 3 and reserve $\Delta t$ for the evolution step.
3. **Distinguish the two references.** Lines 2478 and 2566 reuse `eq:signal S`. Give the integral of the connected Gaussian reference its own label and retain the connected subscript in the SNR caption and note (2605–2611, 2644–2649). The BSR denominator uses the magnitude of the bin-averaged signed non-Gaussian difference.

## Numerical checks and limits

I checked [source hashes](../../heatmaps/original_method_finite_trajectories/pooled_T250_N10000/sources.sha256), checkpoint metadata, 17,258 paired-count histograms and the reconstructed CSV with the [verifier](../verify.py). I independently recomputed all point estimates and the per-record comparison from histogram multiplicities. Replaying the 1,000 bootstrap draws for each of the 600 **final** cells reproduced the three stored SEs to within $2.2\times10^{-19}$ in absolute units. Earlier checkpoints used their saved errors. I compared all 1,200 PDF labels by position and value with the [plot formatting](../plot.py#L42). No trajectory generation was needed.

**Timestep.** I propagated ideal factorial moments deterministically for each setting, starting with $F_0=\rho_{\rm ss}$ and $F_{k>0}=0$. For each step, use the old values on the right of
$$
F_k'=U F_k+k h\mathcal J F_{k-1},\quad U=I+h\mathcal L,\quad k=1,2,3.
$$
After $w/h$ steps, $\operatorname{tr}(F_k)/w^k$ gives each ideal bin moment. Compare the resulting connected polynomial to the continuous quantum regression reference $C_0^{\rm QRT}=S+G_{\rm ref}$.

| Step | Cells with absolute discrepancy exceeding the signal magnitude | Cells with opposite signs of the ideal connected value |
|---:|---:|---:|
| 0.005 | 27/600 | 21/600 |
| 0.0025 | 12/600 | 8/600 |

At $(2,0.95,0.01,2)$ the values are $+2.1971\times10^{-6}$, $-8.2769\times10^{-6}$ and $-1.4475\times10^{-5}$ for the production step, half step and continuous reference. Every ideal discrepancy at 0.005 is below 0.142 times the corresponding saved dead-record SE. This comparison gives a scale only. **Convergence of the paired bias remains open.** The bootstrap measures sampling uncertainty at fixed step.

**Zero-triple calculation.** For $w=2$, inclusion–exclusion over missing arms gives the map for one bin with no ideal triple,
$$
B=3(U-h\mathcal J/3)^{400}-3(U-2h\mathcal J/3)^{400}+(U-h\mathcal J)^{400}.
$$
The probability over all records is $[\operatorname{tr}(B^{125}\rho_{\rm ss})]^{10000}$. This accounts for correlations across bins and gives a lower bound on the probability of zero registered triples. These are model count probabilities, distinct from hypothesis-test $p$-values.

[Cell checks](cells.csv) follow the original row order. Count columns sum over all records including multiplicities. `per_record_*` applies the later manuscript formula, `C0_*` denotes ideal population calculations, and `p_zero_ideal_triples_dt005` is populated only for the two flagged cells. The original maps and data are unchanged.
