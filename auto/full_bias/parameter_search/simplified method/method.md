# Pooled marked-time estimator

The [manuscript](<../../../../../physics bg/Claudio_s_Short_Paper/SM.tex#L2412>) forms a connected polynomial from ensemble means. Write $N$ for the number of registered photons, $P$ for the sum of cross-arm pairs in the same bin and $T$ for the corresponding triples. The exposure $L$ is 74 for width $w=2$ and 75 for $w=3$. With equal splitting the three moments are

$$
z=(I,G^{(2)},G^{(3)})=E\left[\left(\frac{N}{L},\frac{3P}{Lw},\frac{27T}{Lw^2}\right)\right],
\qquad C(i,p,t)=t-3pi+2i^3.
$$

The deterministic ideal moments $z_0$ follow from the discrete stationary maps. For $W=w/dt$ steps per bin, sum over positive gaps between distinct emission times. Each ordered pair has weight $2(W-g)/W^2$ and each ordered triple has weight $6(W-g-h)/W^3$ for $g+h<W$. The one-step process cannot emit twice at the same time. The prefactors include permutations, and the splitter probabilities cancel. This calculation uses the discrete model for both detector settings. The signed theoretical signal $S$ is an independent continuous finite-bin integral from the cascaded master equation.

Each draw in [tagged.jl](tagged.jl) estimates the losses $H=z_0-z_{\tau}$ by marking one, two and three routed photons respectively, always on distinct arms within each moment. The correction is

$$
\widehat D = C(z_0)-C(z_0-\overline H).
$$

For stability the code factors the product and cube differences algebraically. It never averages products of two or three noisy per-draw estimators. The limit of this calculation is the population shift. At finite sample size a nonlinear plug-in estimator can have a residual sampling bias. Marked-time integration and direct photon counting have different finite-sample distributions.

## Exact discrete dead-time identity

Write $Y_i(t)$ for an ideal routed click and $X_i(t)$ for a registered click at integer step $t$. With $d=\tau_{\rm dd}/dt$ and $X_i(t)=0$ before the record starts,

$$
X_i(t)=Y_i(t)\left(1-\sum_{h=1}^{d}X_i(t-h)\right).
$$

Only one of these earlier registered clicks can occur. This implements strict recovery after $d$ steps, including across bins. Unregistered arrivals never restart the clock.

1. Select one complete bin uniformly. For each of the $k$ specified arms independently select a uniform tag time in that bin. Symmetry permits fixed distinct arms. No two selected tags share an arm.
2. Expand the identity backwards for every tag. A chain stops at the record boundary. Every earlier time on that chain is 1 through $d$ steps before its successor. Dummy predecessors may lie outside the tagged bin.
3. The term with no predecessors cancels in ideal minus filtered. For $k$ tags, draw $l\geq1$ additional arrivals with probability $0.86(0.14)^{l-1}$. Choose uniformly among the $\binom{l+k-1}{k-1}$ allocations to the chains and draw each gap uniformly. Invalid chains contribute zero. The multiplier for the joint density is

$$
(-1)^{l-1}\binom{l+k-1}{k-1}
\frac{(d\,dt/3)^l}{0.86(0.14)^{l-1}}.
$$

The record length makes the expansion finite. There is no fixed truncation in $l$.

## Summing the other photon trajectories

Let $A$ be the one-step no-count map, $J$ the jump rate map, and $U=A+dt J$. At distinct ordered times $t_1<\cdots<t_n$ the required density is

$$
\operatorname{tr}\left[J U^{t_n-t_{n-1}-1}J\cdots
U^{t_2-t_1-1}J\rho_{\rm ss}\right].
$$

Each unrestricted step sums the two possible outcomes. Thus every photon, even one arriving on a dead detector, updates the atoms. The first and last gaps use stationarity and trace preservation. Coincident times on different arms have zero physical probability in this discrete scheme. The bias and the QRT signal both use full maps at every active atom count.

### Computing the discrete correlations without a Krylov projection

At resonance the rephased density matrix remains real and symmetric. The [full map builder](../../g3c_SNR_full_bias_optimized.jl) checks closure of this invariant space. Storing the upper triangle keeps 10, 136, 2,080 and 8,256 independent entries for $M=2,4,6,7$. The small cases use the original dense power tables. The [sparse kernel](sparse_kernel.jl) for $M=6,7$ keeps the full jump and time-step operators. No Krylov basis is constructed for the maps. The shared steady-state solver still uses GMRES to solve the full linear system.

For a gap of $g$ unmarked steps, put $q=6\,dt$ and $B=I+(U-I)/q$. Since $B$ commutes with $I$,

$$
U^g = \sum_{k=0}^g \binom{g}{k} q^k (1-q)^{g-k} B^k .
$$

This identity retains the discrete time step. We apply $B$ to full vectors, also using its transpose for observables. Before tabulation we refine the initial steady state with 360 applications of $B$ and normalize its trace. A diagonal coordinate rescaling and a factor of $1/p$ per jump improve floating-point resolution. We undo these changes when taking the trace. All fluxes are checked against the full-model result.

For each end of a sequence, tabulate the dependence on its first two gaps on 101 rounded Chebyshev nodes per time variable. Use barycentric interpolation at the requested integer gaps. A singular value decomposition compresses these tables of time-dependent vectors, with absolute cutoffs $2\times10^{-13}$ and $2\times10^{-14}$ in the rescaled representation. Each retained column still evolves under the full sparse operators. The tables meet in a scalar contraction for up to five marks. With six or more marks the interior gaps use full sparse propagation, with no cutoff on the number of marks.

The time interpolation, compression and binomial tails entail numerical error. For the tables the binomial coefficients are retained through $\lceil Nq+12\sqrt{Nq}+50\rceil$ for a record of $N$ steps. Their mass is checked before normalization. For uncached gaps the sum stops past the mean once the current weight falls below $10^{-18}$. The [tests](tests.jl) compare emission densities with explicit one-step sparse multiplication from an independently refined steady state. These checks sample selected histories. They give no uniform error bound on B.S.R.

## Control variate and uncertainty

Subtract the same expansion evaluated for three independent Bernoulli streams at the steady-state flux $f/3$ per arm, then add their exact mean. Their density for $n$ distinct arm-time marks is $f^n$. The streams allow simultaneous clicks across arms. The code accounts for such ties by conditioning on one tag time, adding only the first equality in a fixed ordering.

In the auxiliary model the single-arm registered probability obeys $r_t=(f\,dt/3)(1-\sum_{h=1}^d r_{t-h})$ with $r_t=0$ for $t\le0$. Define $u_b=(3/w)\sum_{t\in b}r_t$. Its exact loss for moment $k$ is $f^k-\mathrm{mean}_b(u_b^k)$ because the arms are independent. This accounts for detector startup and bin boundaries.

For $B=500$ independent bootstrap samples, draw $n$ indices with replacement from the original $n$ loss tuples. Preserve all three entries of each selected tuple. Recompute both polynomials and their difference in each sample. The sample standard deviation with denominator $B-1$ estimates the Monte Carlo standard error of $\widehat D$. The ideal polynomial is deterministic, so the filtered polynomial has the same error. Divide both $\widehat D$ and its standard error by $|S|$ to obtain the signed B.S.R. and its uncertainty. This procedure estimates numerical integration error only. [reference.jl](reference.jl) performs the ordinary paired trajectory bootstrap.

The 65,536 pilot draws are excluded. Each width chooses a main budget aiming for 8% relative error, then increases it until all quality checks pass or the configured cap is reached. The widths share initial streams. Relative bootstrap error must be positive and at most 10%. To retain the historical concentration diagnostics for the simplified calculation, set $Z_j=\widehat D+\nabla C(z_0-\overline H)\cdot(H_j-\overline H)$. Including the mean preserves the interpretation as a per-draw contribution. This linearization serves only the diagnostics. The code requires $(\sum Z_j^2)^2/\sum Z_j^4\ge30$, $\max Z_j^2/\sum Z_j^2\le0.10$ and $(\sum H_{j,3})^2/\sum H_{j,3}^2\ge30$. Standard errors are pointwise estimates under adaptive sampling and exclude signal-model and timestep uncertainties.
