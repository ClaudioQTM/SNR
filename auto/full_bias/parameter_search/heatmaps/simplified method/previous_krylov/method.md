# How the marked-time calculation works

The target is the expectation of the connected estimator in [Experimental Imperfection I](<../../../../../physics bg/Claudio_s_Short_Paper/SM.tex#L2412>). A realization of the physical process is a complete quantum trajectory and its splitter draws. A Monte Carlo sample in [tagged.jl](tagged.jl) integrates over many such realizations by marking only the clicks needed in an individual moment. This replaces rare-event counting by importance sampling over times. It also replaces the ordinary trajectory variance by the variance of the new estimator. The two estimators have the same expectation under the discrete model.

## From observed counts to tagged clicks

Let $N$ denote the number of registered photons, $P$ the sum of cross-arm pairs in the same bin, and $T$ the corresponding triples. The exposure $L$ is 74 for width $w=2$ and 75 for $w=3$. Each detector receives a photon with probability $1/3$. For either the ideal or filtered record,

$$
C=\frac{27T}{Lw^2}-\frac{9PN}{L^2w}+\frac{2N^3}{L^3}.
$$

Expand $N^3=(N)_3+3(N)_2+N$ in falling factorials. In $PN$ the extra photon can be one of the two already selected, giving $2P$, or a distinct third photon. Uniformly sample the following ordered tags. Times in a shared bin are independent uniform draws within the same uniformly selected complete bin. Free times are uniform over the complete exposure. A free arm is independent and uniform over the three arms. Symmetry fixes the first arm. Repeated identical arm-time tags are excluded in factorial products.

| Contribution | Number of tags | Shared bin | Arms | Coefficient after time and arm averaging |
|---|---:|---|---|---:|
| $T$ | 3 | All | 1, 2, 3 | $1$ |
| $PN$ with a third photon | 3 | First two | 1, 2, free | $-3$ |
| $(N)_3$ | 3 | None | 1, free, free | $2$ |
| $2P$ within $PN$ | 2 | Both | 1, 2 | $-6/L$ |
| $3(N)_2$ within $N^3$ | 2 | None | 1, free | $6/L$ |
| $N$ within $N^3$ | 1 | None | 1 | $2/L^2$ |

For example, $27T/(Lw^2)$ has $(L/w)(w/dt)^3$ possible tag tuples. Multiplication by $(dt/3)^3$ for the three specified arms cancels the prefactor. These coefficients multiply joint emission densities. All products are formed within a single record before taking the expectation.

## Exact discrete dead-time identity

Write $Y_i(t)$ for an ideal routed click and $X_i(t)$ for a registered click at integer step $t$. With $d=\tau_{\rm dd}/dt$ and $X_i(t)=0$ before the record starts,

$$
X_i(t)=Y_i(t)\left(1-\sum_{h=1}^{d}X_i(t-h)\right).
$$

Only one of these earlier registered clicks can occur. This implements strict recovery after $d$ steps, including across bins. Unregistered arrivals never restart the clock.

1. If two tags on the same arm are separated by 1 through $d$ steps, the filtered product vanishes. Sample that pair directly and divide by the number of offending pairs to avoid double counting. The other tag, where present, retains the required bin constraint.
2. Otherwise recursively expand the identity backwards for each tag. A chain stops at the record boundary, or when its predecessor would fall within the dead time of the preceding registered tag on the same arm. Every earlier time on that chain is 1 through $d$ steps before its successor. These are ideal routed arrivals in the expanded polynomial. Dummy predecessors can lie outside the tagged bin.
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

Each unrestricted step sums the two possible outcomes. Thus every photon, even one arriving on a dead detector, updates the atoms. The first and last gaps use stationarity and trace preservation. Coincident times on different arms have zero physical probability in this discrete scheme. For $M=2,4$ the full real symmetric maps are used. For $M=6,7,8$ the [Krylov projection](../src/reduced.jl) approximates the maps. At $M=7,8$ a [stationarity check](checked_maps.jl) triggers full-state refinement and order 160 if the default residual reaches $10^{-10}$. The denominator always uses the full master equation.

## Control variate and uncertainty

Subtract the same expansion evaluated for three independent Bernoulli streams at the steady-state flux $f/3$ per arm, then add their exact mean. Their density for $n$ distinct arm-time marks is $f^n$. The streams allow simultaneous clicks across arms. The code accounts for such ties by conditioning on one tag time, adding only the first equality in a fixed ordering. The blocked-pair case integrates the third tag's coincidence probability directly.

For an independent arm, the first three moments of the count over $m$ steps follow by conditioning on the first step. A click adds one count and leaves $\max(0,m-1-d)$ steps, while a miss leaves $m-1$. For a bin $b$, the code also computes $E[n_b]$ and $E[n_b N_i]$ for the single arm. At each time it subtracts the probability and count moment spent in the previous $d$ steps of recovery, then adds the conditional future mean after a registered click. Independence between arms gives the complete reference triple, pair-times-count, and count cube. This preserves finite-duration terms, detector startup, and boundaries.

One sample $Z$ combines all six terms and the control. Independent samples give $\bar Z$ and $s_Z/\sqrt n$. Both are divided by $|S|$ to obtain the signed B.S.R. and its Monte Carlo standard error. Only the plotted magnitude takes the absolute value of the estimated mean. The sign of $S$ is retained in the CSV.

The two 65,536-draw pilot estimates per parameter setting are excluded from production. Each width starts with a budget estimated from its own pilot at 8% relative error, with at least 16,384 draws. Reassess at block ends and extend if needed. The two widths share starting random seeds, so their uncertainties may be correlated. Reported standard errors are pointwise empirical estimates under adaptive sampling. They do not establish simultaneous coverage, convergence to continuous time, or uncertainty in the signal model.

With $Z_T$ the triple contribution, require $(\sum Z_T)^2/\sum Z_T^2\ge30$, $(\sum Z^2)^2/\sum Z^4\ge30$, and $\max Z^2/\sum Z^2\le0.10$. These diagnostics measure how concentrated the weighted contributions are. They do not count ordinary photon histories with a lost triple. Ordinary trajectory comparisons retain their own loss diagnostics.
