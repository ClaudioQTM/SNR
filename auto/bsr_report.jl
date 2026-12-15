function summarize(data, signal)
    n, w = signal.n, signal.width
    total = length(data)
    cfg = config(n, total, w)
    bins = div(cfg.steps, round(Int, w/Sim.time_step(cfg)))
    weight = 1 / (bins * w^3 * prod(cfg.splitter_probabilities))
    k = w == 2 ? 3 : 5
    lost = [row[k] - row[k+1] for row in data]
    @assert minimum(lost) >= 0
    bias = mean(lost) * weight
    bias_se = std(lost) * weight / sqrt(total)
    @assert signal.definition == "fixed_bin"
    delta = abs(signal.delta801)
    @assert isfinite(delta) && delta > 0
    bsr, se = bias/delta, bias_se/delta
    lo, hi = max(0.0, bsr - 1.96se), bsr + 1.96se
    return (; n, width=w, trajectories=total, bins, effective_time=bins*w,
        affected=count(>(0),lost), lost_triples=sum(lost), sum_squared_loss=sum(abs2,lost),
        bias, bias_se, definition=signal.definition, delta401=signal.delta401,
        delta801=signal.delta801, bsr, se, lo, hi)
end

num(x) = @sprintf("%.6g", x)
function latex_table(io, results)
    dt = Sim.time_step(config(first(ROWS)..., 2))
    println(io, replace(raw"""
\begin{table*}[t]
  \centering
    \caption{Fixed-bin bias-to-signal ratio for $\beta=0.08$, $P_{\rm in}=0.8\Gamma_{\rm tot}$
    and detector dead time $0.15/\Gamma_{\rm tot}$. Each trajectory lasts
    $75/\Gamma_{\rm tot}$ with integration step $DT_VALUE/\Gamma_{\rm tot}$.
    The two bin widths use the same trajectories.}
  \label{tab:bias-to-signal-beta008-alpha08-RUN_TAG}
  \small
  \setlength{\tabcolsep}{4pt}
  \begin{tabular}{@{}rrrrrr@{}}
    \toprule
    & & \multicolumn{2}{c}{$t_{\rm bin}=2/\Gamma_{\rm tot}$}
      & \multicolumn{2}{c}{$t_{\rm bin}=3/\Gamma_{\rm tot}$} \\
    \cmidrule(lr){3-4}\cmidrule(l){5-6}
    $N$ & Trajectories
      & $\mathrm{BSR}\pm\mathrm{S.E.}$ & 95\% CI for $|\mathrm{BSR}|$
      & $\mathrm{BSR}\pm\mathrm{S.E.}$ & 95\% CI for $|\mathrm{BSR}|$ \\
    \midrule""", "DT_VALUE" => string(dt), "RUN_TAG" => RUN_TAG))
    for (n,total) in ROWS
        print(io, "    $n & $total")
        for width in (2,3)
            r = only(x for x in results if x.n == n && x.width == width)
            print(io, " & \$",num(r.bsr),raw" \pm ",num(r.se),raw"$ & $[",
                num(r.lo),raw",\ ",num(r.hi),raw"]$")
        end
        println(io, " \\\\")
    end
    println(io, raw"""
    \bottomrule
  \end{tabular}

  \vspace{0.4em}
  \begin{minipage}{0.97\textwidth}
    \footnotesize
    For each trajectory, $d_r=\widehat G^{(3)}_{r,0}
    -\widehat G^{(3)}_{r,\tau_{\rm dd}}$ uses complete bins only.
    We report $\mathrm{BSR}=\overline d/|\Delta S|$ and
    $\mathrm{S.E.}=s_d/(\sqrt{N_{\rm traj}}|\Delta S|)$.
    For bin width $w$, the cascaded master equation gives
    $\Delta S=(6/w^3)\int_0^w (w-v)\,dv\int_0^v du\,
    [G_c^{(3)}(0,u,v)-\widetilde G_c^{(3)}(0,u,v)]$.
    Normal-approximation intervals use $1.96$ standard errors with a
    lower bound of zero. Sparse losses limit their accuracy.
  \end{minipage}
\end{table*}""")
end

function write_results(name, rows)
    replace_file(joinpath(OUT, name)) do io
        println(io, join(keys(first(rows)), ','))
        for row in rows
            println(io, join(values(row), ','))
        end
    end
end

# Optional cross-check only. The two CPU runs use identical Float32
# calculations except for how each row's final delay is specified.
function cpu_comparison(results)
    path = joinpath(OUT, "cpu_check.csv")
    isfile(path) || return
    lines = readlines(path)
    @assert first(lines) == "n,width,fixed_original,fixed_complete,missing_upper,short_ranges,same_indices,residual" "Run check_qrt.jl to refresh the fixed-bin CPU check"
    @assert length(lines) == length(results)+1 "Incomplete CPU check"
    rows = NamedTuple[]
    for (r,line) in zip(results,lines[2:end])
        fields = split(line, ',')
        n, width = parse.(Int, fields[1:2])
        @assert (n,width) == (r.n,r.width)
        original, complete = parse.(Float64, fields[3:4])
        @assert fields[7] == "true" && abs(parse(Float64, fields[8])) < 1e-8
        @assert isapprox(complete, r.delta401; rtol=0.001)
        bsr, se = r.bias/abs(original), r.bias_se/abs(original)
        lo, hi = max(0.0,bsr-1.96se), bsr+1.96se
        shift_pct = 100 * (abs(complete/original)-1)
        push!(rows, (; n, width, definition=r.definition, original, complete, bsr, se, lo, hi,
            endpoint_bsr_shift_pct=shift_pct))
    end
    write_results("original_cpu_comparison.csv", rows)
end

function report()
    data = Dict(n => samples(n,total) for (n,total) in ROWS)
    for (n,total) in ROWS
        length(data[n]) == total || error("N=$n incomplete. Resume with --trajectories.")
    end
    signals = calculate_signals()
    results = [summarize(data[s.n], s) for s in signals]
    write_results("comparison.csv", results)
    replace_file(io -> latex_table(io, results), joinpath(OUT,"bsr_table.tex"))
    for r in results
        progress(@sprintf("Fixed-bin N=%d w=%d  BSR %.6g +/- %.6g  CI [%.6g, %.6g]",
            r.n, r.width, r.bsr, r.se, r.lo, r.hi))
    end
    cpu_comparison(results)
    return results
end
