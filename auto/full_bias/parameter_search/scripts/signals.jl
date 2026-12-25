"""Cache signed fixed-bin signals. Run without arguments for the grid, or pass M p β triples."""
module SearchSignals

using LinearAlgebra, Printf
include("../../g3c_SNR_full_bias_optimized.jl")
const Sim = FullBias.Sim
const POWERS = (0.005, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.08, 0.10, 0.125,
                0.15, 0.20, 0.25, 0.30, 0.40, 0.50, 0.60, 0.70)
const BETAS = (0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.095, 0.099)
const WIDTHS = (2, 3)
const HEADER = "M,p,beta,w,S401,S,relative_change,flux,ideal,gaussian"
const CSV = joinpath(dirname(@__DIR__), "results", "signals.csv")

function targets(args)
    if isempty(args)
        grid = [(M,p,β) for M in (2,4) for p in POWERS for β in BETAS]
        return vcat([(M,0.8,0.08) for M in (2,4)], grid)
    end
    length(args) % 3 == 0 || error("usage: julia scripts/signals.jl [M p beta ...]")
    [(parse(Int,args[i]), parse(Float64,args[i+1]), parse(Float64,args[i+2]))
     for i in 1:3:length(args)]
end

# At small powers S is a difference of small moments. Resolve the steady
# state using a trace-constrained linear solve in the small systems.
function reference(model, ops)
    model.config.atom_count <= 4 || return model
    L, _, a = ops
    d = model.dimension
    A = Matrix(L)
    A[end,:] .= Sim.trace_weights(d)
    b = zeros(ComplexF64, d*d)
    b[end] = 1
    rho = reshape(A \ b, d, d)
    rho = (rho + rho') / 2
    rho ./= tr(rho)
    @assert norm(L * vec(rho)) < 1e-14
    @assert norm(rho - model.rho_ss) < 1e-10
    return (; model.config, model.third_order_intensity, rho_ss=rho,
            output_power=tr((a' * a) * rho))
end

function group(M,p,β)
    M >= 2 && p > 0 && isfinite(p) && 0 < β < 0.1 ||
        throw(ArgumentError("expected M ≥ 2, finite p > 0 and 0 < β < 0.1"))
    cfg = FullBias.configuration(atom_count=M, alpha=sqrt(p), beta=β,
                                total_time=75.0, steps=15_000)
    model = Sim.build_model(cfg)
    ops = FullBias.qrt_operators(model)
    ref = reference(model, ops)
    map(WIDTHS) do w
        s = FullBias.fixed_bin_signal(ref, ops, w)
        if s.relative_change > 1e-3 || sign(s.delta401) != sign(s.delta801)
            @warn "Check signal convergence before using this denominator" M p β w s
        end
        (M,p,β,w,s.delta401,s.delta801,s.relative_change,real(ref.output_power),
         s.ideal801,s.gaussian801)
    end
end

function readcache(path)
    rows = Dict{Tuple{Int,Float64,Float64,Int},String}()
    isfile(path) || return rows
    open(path) do file
        readline(file) == HEADER || error("Unexpected header in $path")
        for line in eachline(file)
            v = split(line, ',')
            length(v) == 10 || error("Incomplete signal row: $line")
            key = (parse(Int,v[1]),parse(Float64,v[2]),parse(Float64,v[3]),parse(Int,v[4]))
            haskey(rows,key) && error("Duplicate key $key")
            rows[key] = line
        end
    end
    rows
end

function savecache(path, rows)
    mktemp(dirname(path)) do tmp, io
        println(io, HEADER)
        for key in sort!(collect(keys(rows)))
            println(io, rows[key])
        end
        close(io)
        Base.Filesystem.rename(tmp, path)
    end
end

function main(args=ARGS)
    BLAS.set_num_threads(1)
    jobs = targets(args)
    mkpath(dirname(CSV))
    rows = readcache(CSV)
    for (i,key) in enumerate(jobs)
        all(w -> haskey(rows,(key...,w)), WIDTHS) && continue
        pair = group(key...)
        for row in pair
            rows[row[1:4]] = join(row, ',')
        end
        savecache(CSV, rows)
        @printf("[%d/%d] M=%d p=%g beta=%g  S(2)=%.8g S(3)=%.8g  max grid change=%.3g\n",
                i, length(jobs), key..., pair[1][6], pair[2][6], maximum(r[7] for r in pair))
        flush(stdout)
    end
    println(length(rows), " cached rows in ", CSV)
end

end

if abspath(PROGRAM_FILE) == @__FILE__
    SearchSignals.main()
end
