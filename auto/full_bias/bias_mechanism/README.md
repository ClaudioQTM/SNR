# Why dead time affects the connected B.S.R. much less

**The cancellation is largely physical, with a smaller finite-record correction.** For the four-atom output, the mean intensity alone accounts for nearly the entire raw triple density. Detector dead time changes that large background. The connected estimator subtracts the background and the contribution from a correlated pair with a third photon at the mean rate. A residual remains because the probability of losing a photon depends on the local photon configuration.

The most precise check below gives **$1.137\pm0.028$ for the raw B.S.R. and $0.129\pm0.022$ for the connected B.S.R.** The connected bias is about 11% of the raw bias. The measurement protocol for the Gaussian reference matters when translating this result into an experimental claim.

## System and two estimands

On 15 December 2026 I used the settings in [run_simulation.jl](../run_simulation.jl). The simulation uses four atoms on resonance, $\beta=0.08$, $\Gamma_{\rm tot}=1$, $P_{\rm in}=0.8$, equal splitting, $\tau=0.15$ and $dt=0.001$. Each trajectory lasts 75. At bin width $w=2$, the analysis uses $B=37$ complete bins and exposure $L=Bw=74$. Each ideal emission generates a jump even when the photon is missed. Each detector has its own recovery clock. A missed count does not restart dead time.

Write $I,P,T$ for the intensity and the unnormalized fixed-bin second and third moments, and $C=T-3PI+2I^3$ for their connected combination. A hat indicates estimates from one trajectory. Both bias ratios use the same signed theoretical average from [SM.tex](<../../../../physics bg/Claudio_s_Short_Paper/SM.tex#L2468>) and the [fixed-bin QRT calculation](../../bsr_signal.jl#L56),

$$
\Delta S=\frac{6}{w^3}\int_0^w (w-v)\,dv\int_0^v
    [G^{(3)}(0,u,v)-\widetilde G^{(3)}(0,u,v)]\,du .
$$

At width 2, $|\Delta S|=0.00115887294$. The two ratios divide the mean of $D_T=\widehat T_0-\widehat T_\tau$ or $D_C=\widehat C_0-\widehat C_\tau$ by this number. The [manuscript table](<../../../../physics bg/Claudio_s_Short_Paper/SM.tex#L2561>) uses $D_T$. [FullBias](../g3c_SNR_full_bias_optimized.jl#L222) uses the same trajectory for all products in $D_C$. The ratio of the two biases is independent of the choice of common denominator.

## 1. An exact identity in the counting data

For equal splitting let $X_{ib}=3 n_{i,b}/w$ and $\bar X=(3B)^{-1}\sum_{i,b}X_{ib}$. On **each trajectory** and at either dead time, the code gives

$$
\widehat I=\bar X,\qquad
\widehat P=\frac{1}{3B}\sum_b\sum_{i<j}X_{ib}X_{jb},\qquad
\widehat T=\frac{1}{B}\sum_b X_{1b}X_{2b}X_{3b}.
$$

Expanding a product gives the exact identity

$$
\boxed{\widehat C=\frac{1}{B}\sum_b
(X_{1b}-\bar X)(X_{2b}-\bar X)(X_{3b}-\bar X).}
$$

The same pooled mean is used on all three arms and is recalculated after filtering. This identity needs neither Poisson statistics nor independent bins. It relies on equal splitting and the specific pooled pair and intensity estimators. For unequal splitting the formula for this centering would have to be reconsidered.

A missing photon always removes a nonnegative weight from the raw triple count. In the centered product, the other two factors have either sign. A lost click can even affect $\widehat C$ when it removes **no triple**, since it changes $\widehat I$ and possibly $\widehat P$. In the original 5,000 records, 1,387 lost singles, 503 lost pairs and only 52 lost triples. The 52 contributed $+0.00083393$ to the mean connected bias and the other records contributed $-0.00060988$. These are contributions divided by all 5,000 trajectories. The net is $+0.00022405$.

Another useful exact decomposition uses $\widehat K_2=\widehat P-\widehat I^2$.

$$
D_T=\delta(\widehat I^3)+3\delta(\widehat I\widehat K_2)+D_C,\qquad
\delta f=f_0-f_\tau .
$$

| Contribution to the raw B.S.R. | Original 5,000 | Independent 200,000 |
|---|---:|---:|
| Change in the intensity background $\delta(\widehat I^3)$ | +1.2545 | +1.1975 |
| Change in the pair contribution $3\delta(\widehat I\widehat K_2)$ | −0.2357 | −0.1901 |
| Change in the connected part $D_C$ | +0.1933 | +0.1292 |
| Total $D_T$ | 1.2122 | 1.1366 |

This decomposition identifies the **intensity background** as the dominant effect. In the independent run the intensity fell by 1.397%, the pair moment by 2.854%, and the raw triple moment by 4.771%.

## 2. Why the unconnected part is so large

At zero dead time, continuous-time quantum regression gives the following population moments for width 2.

| Quantity | Value |
|---|---:|
| $I$ | 0.30458693 |
| $P$ | 0.09074238 |
| $T$ | 0.02769543 |
| $I^3$ | 0.02825750 |
| $3I(P-I^2)$ | −0.00185568 |
| $C$ | 0.00129361 |

Here $P/I^2=0.9781$, $T/I^3=0.9801$ and $C/T=0.0467$. The small difference between two near-unity normalized moments and unity does not imply a Gaussian field. It does explain the size of the background that is removed.

**Control A, coherent input.** Splitting a continuous stationary Poisson process produces independent Poisson streams. Applying dead time separately to each arm preserves independence between arms, even though each arm by itself acquires time correlations. For a nonparalyzable detector the mean inter-registration time is $\tau+1/(qI)$ with $q=1/3$. The source-referred rate becomes $I_\tau=I/(1+qI\tau)$. Consequently $T_\tau=I_\tau^3$, $P_\tau=I_\tau^2$, and $C_\tau=0$ at the population level. The raw bias is positive. This statement assumes steady detector operation. The simulation starts ready, with a boundary correction beyond first order for a smooth photon process.

**Control B, matched random loss.** Suppose every photon is instead kept independently with probability $\eta=E[\widehat I_\tau]/E[\widehat I_0]$. At the population level $(I,P,T,C)$ scale as $(\eta I,\eta^2P,\eta^3T,\eta^3C)$. The ratio of the two biases would then be $C/T$. For the actual single-record estimator, conditional averaging over the random losses gives

$$
E[\widehat C_{\rm thin}\mid\text{original record}]
=\eta^3\widehat C+
\frac{6\eta^2(1-\eta)}{L}(\widehat I^2-\widehat P)
+\frac{2\eta(1-\eta)(1-2\eta)}{L^2}\widehat I.
$$

This follows from binomial thinning of the total singles and from the two singles already in each pair. [checks.jl](checks.jl) verifies it by enumerating every subset of a test record.

| Width 2, 200,000 trajectories | Raw B.S.R. | Connected B.S.R. |
|---|---:|---:|
| Independent loss with matched rate | 0.9844 ± 0.0069 | 0.0434 ± 0.0041 |
| Detector dead time | 1.1366 ± 0.0285 | 0.1292 ± 0.0225 |

The random-loss model reproduces about 93% of the **gap** between raw and connected B.S.R.s. It underestimates the connected bias itself. The paired difference in connected B.S.R. is $0.0858\pm0.0211$. A dead detector selectively misses photons arriving near earlier photons. The resulting correlation with the other arms is absent from uniform thinning.

## 3. What survives the cancellation at short dead time

This section concerns the connected moment of **population means**. For a stationary output with regular factorial densities, a tagged photon at $t$ is vetoed to first order when one other photon arrived at $s\in(t-\tau,t)$ and took the same arm. Its probability of sharing the tagged detector is $q=1/3$. Competing vetoes require at least one more close photon and contribute at higher order. A veto from a preceding bin is allowed. The extra photon in this calculation is a consequence of conditioning on a loss.

Let $\langle\cdot\rangle_w$ average all free tagged times independently over a bin. At $\tau=0$, the derivative of the loss in the $n$th finite-bin moment is

$$
\dot B_n = nq\left\langle G^{(n+1)}(t,t,t_2,\ldots,t_n)\right\rangle_w .
$$

The repeated time is the normally ordered limiting density of a close pair. The simulation still permits at most one jump per step. For the population connected bias the product rule gives

$$
\dot B_C=\dot B_3-3I\dot B_2+(6I^2-3P)\dot B_1.
$$

Write $K_m$ for connected factorial densities of the ideal field, with $K_1=I$. To see the cancellation, put $a,b$ at the repeated time and $c,d$ at the other two tagged times. The integrand of $\dot B_C/(3q)$, after symmetrizing over tags, is

$$
\begin{aligned}
&G^{(4)}_{abcd}-I(G^{(3)}_{abc}+G^{(3)}_{abd})
-G^{(2)}_{ab}G^{(2)}_{cd}+2I^2 G^{(2)}_{ab}\\
&=K_4(a,b,c,d)+I[K_3(a,c,d)+K_3(b,c,d)]\\
&\qquad+K_2(a,c)K_2(b,d)+K_2(a,d)K_2(b,c).
\end{aligned}
$$

In particular **the entire $I^4$ term and every term linear in $I^2K_2$ cancel**. With $a=b=t$ and independent bin times $u,v$, this reduces to

$$
\dot B_C=3q\left[
2I C+\left\langle K_4(t,t,u,v)\right\rangle_w
+2\left\langle K_2(t,u)K_2(t,v)\right\rangle_w\right].
$$

For $w=2$, [slope.jl](slope.jl) gives the following contributions to $\tau\dot B_C$ at $\tau=0.15$. This is a prediction from the ideal generator, without using the measured loss rates.

| Term | First-order contribution | Share |
|---|---:|---:|
| $2I C$ | $1.18205\times10^{-4}$ | 67.0% |
| Repeated-time fourth cumulant | $5.68260\times10^{-5}$ | 32.2% |
| Products of pair cumulants | $1.30411\times10^{-6}$ | 0.7% |
| Sum | $1.76335\times10^{-4}$ | 100% |

The code obtains the fourth cumulant contribution as the remainder after evaluating the other two terms and the full fourth moment. The dominant physical residuals for this system come from correlations of order three and four. For a field with strong higher cumulants the suppression need not hold.

## 4. Do finite-duration products create the effect?

For one detector setting let $\mu=E[\widehat I]$. Algebra gives

$$
E[\widehat C]-\left(E[\widehat T]-3E[\widehat P]\mu+2\mu^3\right)
=-3\operatorname{Cov}(\widehat P,\widehat I)
+6\mu\,\operatorname{Var}(\widehat I)
+2E[(\widehat I-\mu)^3].
$$

These terms survive averaging more trajectories of the same duration. They can be removed when estimating the population quantity by averaging $\widehat P_r\widehat I_s$ over distinct $r,s$ and $\widehat I_r\widehat I_s\widehat I_t$ over distinct $r,s,t$, as in [connected_bsr.jl](../../connected_bsr.jl#L223). This changes the statistical target.

| Width 2 | Products within each trajectory | Products across distinct trajectories | Paired difference |
|---|---:|---:|---:|
| Original 5,000 | 0.1933 ± 0.1473 | 0.1978 ± 0.1554 | −0.0044 ± 0.0280 |
| Independent 200,000 | 0.1292 ± 0.0225 | 0.1404 ± 0.0232 | −0.0112 ± 0.0044 |

The finite-record correction is small compared with the $1.0074\pm0.0172$ reduction from the raw ratio in the large run. It still matters when resolving the residual precisely.

### First-order calculation for the implemented estimator

For the actual within-record products, insert a nearly coincident pair of photons with both routed to one arm, then delete its later member. Let $n_j$ count **all other** photons in bin $j$, $b$ be the bin of the pair, $N=\sum_j n_j$, $L=Bw$ and $(n)_2=n(n-1)$. Averaging over independent splitter labels of all the other photons gives the change per deletion

$$
\begin{aligned}
\delta\widehat T &= 3(n_b)_2/(Lw^2),\\
\delta(\widehat I\widehat P) &=
  [\sum_j(n_j)_2+2(N+3)n_b]/(L^2 w),\\
\delta(\widehat I^3) &=[3(N)_2+12N+7]/L^3.
\end{aligned}
$$

For instance, the triple loss uses one photon from each other arm. The two other labels occur with probability $1/9$ for an ordered pair, and the source correction is 27. For the second line the lost click removes on average $2n_b/3$ detector pairs and reduces the total singles by one. The third line is the difference of $(N+2)^3$ and $(N+1)^3$.

The script integrates these weights over the repeated pair using a marked propagator

$$
F(z,y)=\exp\{w(\mathcal L+z\mathcal J+y\mathcal J^2)\}.
$$

Here $\mathcal L$ is the unconditional generator and $\mathcal J\rho=a_{\rm out}\rho a_{\rm out}^\dagger$. Derivatives at zero count ordinary ordered photons and one repeated-pair insertion. A block exponential evaluates the derivatives, and a recurrence sums over all insertion bins. The insertion supplies the integral of the pair density. The remaining weight is $q\tau$. This gives a test independent of the trajectory random numbers.

| Contribution to signed bias, width 2 | First order at $\tau=0.15$ | 200,000 paired trajectories |
|---|---:|---:|
| $\delta\widehat T$ | +0.00138168 | +0.00131716 |
| $-3\delta(\widehat I\widehat P)$ | −0.00409669 | −0.00394285 |
| $+2\delta(\widehat I^3)$ | +0.00287125 | +0.00277543 |
| Total | +0.00015625 | +0.00014974 |
| Connected B.S.R. | **0.1348** | **0.1292 ± 0.0225** |

Higher-order dead-time terms and finite step size are excluded from the derivative calculation. For a coherent beam at the same flux, the first-order population connected bias is zero, while the single-record estimator gives $14q\tau I^2/L^2=1.186\times10^{-5}$. This is a check on the size of the statistical effect. A coherent beam has zero theoretical non-Gaussian signal, so no B.S.R. is assigned to that control.

## 5. Uncertainty, sensitivity and interpretation

All ± values are one paired standard error. The original run shows a reduction of $1.0188\pm0.1124$ on the same records. The connected estimate itself is only 1.31 standard errors above zero there. In the independent sample it is 5.75 standard errors above zero. The ratio of connected to raw bias is 0.114, with an approximate 95% Fieller interval of [0.078, 0.147] using the paired covariance. Thus the larger run supports **a substantial reduction and a positive residual**. The interval covers simulation sampling error under this model only.

| Width | Dead time | Raw B.S.R. ± SE | Connected B.S.R. ± SE |
|---:|---:|---:|---:|
| 2 | 0.05 | 0.375 ± 0.016 | 0.029 ± 0.012 |
| 2 | 0.15 | 1.137 ± 0.028 | 0.129 ± 0.022 |
| 2 | 0.30 | 2.190 ± 0.040 | 0.250 ± 0.032 |
| 3 | 0.15 | 1.420 ± 0.026 | 0.116 ± 0.019 |

These rows reuse the 200,000 emission histories and splitter assignments. Their errors are correlated. Halving the step from 0.001 to 0.0005 at width 2 and dead time 0.15 changed the raw and connected ratios by $+0.00275\pm0.00131$ and $+0.00180\pm0.00115$ respectively, with matched waiting-time draws. This shift is small on the scale of the observed gap. Two step sizes do not establish exact convergence.

**Three cautions for interpretation**

1. The smaller number uses the same $|\Delta S|$. Relative to their *own* ideal trajectory means, $T$ fell by 4.77% and $\widehat C$ by about 11.1% in the large run. A smaller absolute bias in units of the theoretical non-Gaussian signal can coexist with a larger fractional change in the smaller observable.
2. There is no universal inequality. As a counting example, put two photons close together in every bin and keep successive pairs separated by more than the detector dead time. At equal splitting, the two photons take the same arm with probability $1/3$. Both triple moments vanish. The population pair moment stays $2/w^2$ because a same-arm event never counts as a cross-arm pair. Intensity falls from $2/w$ to $5/(3w)$, so the connected bias is $128/(27w^3)$ even though the triple-only bias is zero.
3. The [Gaussian reference in SM.tex](<../../../../physics bg/Claudio_s_Short_Paper/SM.tex#L2471>) is part of the observable. If $T$ and $\widetilde T$ use exactly the same estimated lower moments in their disconnected terms, then on every record
   $$
   \widehat T-\widehat{\widetilde T}
   =\widehat C-\widehat{\widetilde C}.
   $$
   The full witness bias is $B_C-B_{\widetilde C}=B_T-B_{\widetilde T}$. Algebra alone cannot change it. The present $B_C$ applies when the connected Gaussian reference is fixed or its own bias difference is zero. If it is reconstructed from imperfect measurements, its bias and covariance with the connected estimate must also be evaluated. A coherent control is a special case. A general Gaussian optical field can have nonzero connected intensity correlations.

## Reproduction

Run from this directory with Julia 1.12.7. Only standard libraries and the existing project modules are used.

```powershell
julia --threads 8 diagnostics.jl --replicate
julia slope.jl
julia --threads 8 checks.jl --refine
```

- [records.jl](records.jl) reproduces the production seed 1234 for 5,000 trajectories. It also implements a separate inverse-survival sampler for 200,000 trajectories with seed 9,000,000. The no-click map $A$ is unnormalized. The conditional no-click probabilities telescope to $\operatorname{tr}(A^k\rho)$, so a binary search on this survival function samples the same discrete waiting-time law. Precomputed powers of $A$ give the state before the jump. The first eight waiting-time histories are checked against sequential propagation using the same thresholds. Both methods use the production routing and counting functions.
- [diagnostics.jl](diagnostics.jl) computes the paired differences, the distinct-trajectory control, matched random thinning and paired delete-one jackknife errors. It verifies agreement with direct paired standard errors for linear contrasts. The stored [numerical output](results.txt) includes all three terms, standard errors, sign counts and interval endpoints. The `plugin` row is the actual estimator. The `distinct` row uses separate records for each factor.
- [slope.jl](slope.jl) computes the ideal continuous-time moments, the population and finite-record slopes and the coherent control. It checks the moments against the [fixed-bin QRT results](../bsr_check.md). [checks.jl](checks.jl) verifies centering and thinning and performs the timestep comparison.
- Omitting `--replicate` or `--refine` skips the larger runs. None of these analysis scripts modifies the production model or writes over saved trajectories.
