# B.S.R. with the fixed-bin signal in SM.tex

Checked on 15 December 2026 with Julia 1.12.7. The [active runner](run_simulation.jl) used four atoms, 5,000 trajectories, 75,000 steps over time 75, $\Gamma_{\rm tot}=1$, $\beta=0.08$, $P_{\rm in}=0.8$, dead time 0.15, bin width 2, equal splitting and seed 1234.

**The connected B.S.R. is $0.1933\pm0.1473$ at width 2.** The approximate 95% interval for the signed ratio is $[-0.0955,0.4821]$. The data are consistent with zero connected bias. The interval also allows a positive bias as large as 48% of the theoretical signal.

## Direct simulation

For a width $w$, [SM.tex](<../../../physics bg/Claudio_s_Short_Paper/SM.tex#L2482>) averages all three arrival times in a single bin. Ordering the times leaves six permutations and a range $w-v$ for the earliest arrival. The [quantum regression theorem (QRT) calculation](../bsr_signal.jl#L56) and [quadrature](../fixed_bin.jl) give

$$
\Delta S(w)=\frac{6}{w^3}\int_0^w (w-v)\,dv
\int_0^v \left[G^{(3)}(0,u,v)-\widetilde G^{(3)}(0,u,v)\right]du .
$$

The disconnected terms in the two theoretical functions cancel. Take the absolute value after integration. At four atoms and width 2, $S=0.02769542819$ and $\widetilde S=0.02653655524$. An independent Gauss–Legendre calculation gave $\Delta S=0.00115887315$, within $1.8\times10^{-7}$ relative to the 801-point grid.

For each trajectory define $D_r=C_{0,r}-C_{\tau,r}$ with either the [connected estimator](g3c_SNR_full_bias_optimized.jl#L228) $C=\widehat G^{(3)}-3\widehat G^{(2)}\widehat I+2\widehat I^3$ or the [manuscript's triple-only estimator](<../../../physics bg/Claudio_s_Short_Paper/SM.tex#L2462>) $C=\widehat G^{(3)}$. Products use the same trajectory and detector record. The ratio and standard error are $\bar D/|\Delta S|$ and $s_D/(\sqrt R|\Delta S|)$ for $R$ trajectories. This treats the theoretical denominator as fixed.

| Atoms | $R$ | Width | $\Delta S$ | Connected B.S.R. ± SE | Triple-only B.S.R. ± SE |
|---:|---:|---:|---:|---:|---:|
| 4 | 5,000 | 2 | 0.001158873 | 0.1933 ± 0.1473 | 1.2122 ± 0.1953 |
| 4 | 5,000 | 3 | 0.000931728 | 0.2348 ± 0.1220 | 1.6056 ± 0.1700 |
| 4 | 2,500 | 2 | 0.001158873 | 0.1941 ± 0.1908 | 0.9445 ± 0.2472 |
| 4 | 2,500 | 3 | 0.000931728 | 0.0859 ± 0.1463 | 1.3051 ± 0.2059 |
| 2 | 2,500 | 2 | 0.002085789 | 0.1630 ± 0.2962 | 5.2129 ± 0.4442 |
| 2 | 2,500 | 3 | 0.001658828 | 0.8441 ± 0.2525 | 7.1762 ± 0.4589 |

The two widths share the same emission and routing records. The 2,500-trajectory four-atom run reuses the first 2,500 emission histories with the splitter seed offset changed to 2,500, as in the simulator. The two ensemble sizes are correlated. Widths 2 and 3 retain 37 and 25 complete bins respectively.

At the active settings, the contributions of the three terms to the signed numerator are

$$
0.00140472973 - 0.00408829438 + 0.00290761554 \simeq 0.00022405090
$$

up to rounding. The paired standard error is $0.00017074951$. The cancellation explains why the connected ratio is much smaller. The per-term standard errors cannot be added in quadrature because the terms are correlated.

## Consistency of the manuscript table

The [B.S.R. table](<../../../physics bg/Claudio_s_Short_Paper/SM.tex#L2546>) specifies the triple-only numerator. It uses $R=2{,}500$ for two and four atoms, $5{,}000$ for six and $10{,}000$ for seven. For $B=\lfloor75/w\rfloor$ complete bins, equal splitting and integer triple losses $k_r$ in each trajectory, the printed ratio $b$ must imply an integer total up to rounding.

$$
K=\sum_r k_r = b\,|\Delta S|\,R B w^3/27 .
$$

None of the eight values passes this check with the new denominator. The maximum relative grid change between 401 and 801 points is $1.6\times 10^{-6}$, too small to explain the discrepancies.

**The last two columns are conditional reconstructions.** To estimate the original numerator, I evaluated the [earlier forward-delay average](../legacy_forward/README.md) on a 401-point grid, accounting for 113 missing right endpoints for width 2 and 21 for width 3 in the old CPU calculation. That convention gives totals within 0.014 of integers in every row. Those endpoints have zero weight in the new integral. The original simulation records were unavailable, so these inferred values require confirmation before use in the paper.

| Atoms | Width | New $\Delta S$ | Printed B.S.R. | Implied $K$ with new signal | Inferred $K$, $\sum k_r^2$ | Reweighted triple-only B.S.R. ± SE |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 2 | 0.0020857887 | 6.73066 | 384.7653 | 294, 656 | 5.1429 ± 0.4362 |
| 2 | 3 | 0.0016588281 | 8.27173 | 857.5861 | 635, 2397 | 6.1248 ± 0.4562 |
| 4 | 2 | 0.0011588729 | 1.33048 | 42.2583 | 35, 69 | 1.1020 ± 0.2607 |
| 4 | 3 | 0.0009317284 | 1.77570 | 103.4044 | 79, 151 | 1.3566 ± 0.2093 |
| 6 | 2 | 0.0003794455 | 0.171091 | 3.5586 | 3, 3 | 0.1442 ± 0.0833 |
| 6 | 3 | 0.0003042023 | 0.584676 | 22.2325 | 17, 25 | 0.4471 ± 0.1314 |
| 7 | 2 | 0.0001934567 | 0.111866 | 2.3725 | 2, 4 | 0.0943 ± 0.0943 |
| 7 | 3 | 0.0001541520 | 0.239128 | 9.2155 | 7, 9 | 0.1816 ± 0.0778 |

For a consistency check on the reconstruction, the printed error $e$ gives $Q=\sum k_r^2=K^2[1+(R-1)(e/b)^2]/R$. All eight estimates of $Q$ lie within 0.002 of integers. With $a=27/(RBw^3|\Delta S|)$, the last column uses $aK$ and $a\sqrt{(RQ-K^2)/(R-1)}$. This tests the effect of changing only the denominator.

The six- and seven-atom checks use fresh theoretical integrals and the printed table. No new six- or seven-atom Monte Carlo samples were used. A connected bias cannot be inferred from lost triples alone. It requires the paired singles, pair counts and triple counts for each trajectory.

## Reproduce the active result

In a fresh Julia session started in this folder, the following evaluates the theory for the same physical parameters as the runner and uses its paired numerator. The QRT solver uses the full complex maps. The optimized trajectory code uses their reduced representation.

```julia
using LinearAlgebra, Printf, SparseArrays
BLAS.set_num_threads(1)
include("run_simulation.jl")
const Sim = FullBias.Sim
include("../bsr_signal.jl")
model = Sim.build_model(cfg)
signal = fixed_bin_signal(model, qrt_operators(model), cfg.bin_width)
for numerator in (result.bias.G3c, result.bias.G3)
    @show numerator.mean / abs(signal.delta801) numerator.sem / abs(signal.delta801)
end
```
