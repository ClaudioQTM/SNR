# Compare two CPU save grids with the same fixed-bin definition. Apply
# the averaging change in memory, leaving the sibling solver untouched.
using LinearAlgebra, SHA, Printf
BLAS.set_num_threads(1)
const SOURCE = normpath(joinpath(@__DIR__, "..", "g3cDiff_QRT_CPU.jl"))
const OUT = joinpath(@__DIR__, "bsr_dt005")
const ORIGINAL = read(SOURCE, String)
const OLD_GRID = "saveat=0.0:Δt:time_span,"
const FULL_GRID = "saveat=range(0.0, time_span; length=round(Int,time_span/Δt)+1),"
const OLD_AVERAGE = "ΔS = (1/resol)^2 * sum(G3c_diff)"

function execute_cpu(n, w, full)
    code = replace(ORIGINAL, "const N = 2" => "const N = $n",
                  "const t_bin = 2.0/Γtot" => "const t_bin = $w.0/Γtot")
    occursin(OLD_GRID,code) || error("Unexpected CPU solver grid")
    occursin(OLD_AVERAGE,code) || error("Unexpected CPU signal definition")
    code = replace(code, OLD_AVERAGE => "ΔS = bin_average(G3c_diff)")
    full && (code = replace(code, OLD_GRID => FULL_GRID))
    m = Module()
    Base.include(m, joinpath(@__DIR__, "fixed_bin.jl"))
    Base.include_string(m, code, SOURCE)
    return m
end

function compare(n, w, old, full)
    @assert old.N == full.N == n && old.t_bin == full.t_bin == w
    p = old.resol
    missing = [(i,j) for i in 1:p for j in i:p if iszero(old.G3[i,j])]
    @assert all(j == p for (_,j) in missing)
    short = [(i,p) for i in 1:p if length(0.0:old.Δt:(old.tot_t-old.t_points[i])) < p-i+1]
    @assert all(!iszero(full.G3[i,j]) for i in 1:p for j in i:p)
    # Missing entries all have v=w, where the placement range is zero.
    @assert missing == short
    residual = full.ΔS - old.ΔS
    @assert abs(residual) < 1e-8
    @printf("N=%d w=%d missing=%d unaccounted change=%.6g\n", n,w,length(missing),residual)
    return (; n, width=w, fixed_original=old.ΔS, fixed_complete=full.ΔS,
            missing_upper=length(missing), short_ranges=length(short), same_indices=(short==missing),
            residual)
end

mkpath(OUT)
println("CPU source SHA256 ", bytes2hex(sha256(ORIGINAL)))
rows = NamedTuple[]
for n in (2,4,6), w in (2,3)
    println("Checking N=$n w=$w")
    legacy = execute_cpu(n,w,false)
    complete = execute_cpu(n,w,true)
    push!(rows, Base.invokelatest(compare,n,w,legacy,complete))
    flush(stdout)
end
path = joinpath(OUT,"cpu_check.csv")
open(path * ".part", "w") do io
    println(io, join(keys(first(rows)),','))
    for row in rows
        println(io, join(values(row),','))
    end
end
Base.Filesystem.rename(path * ".part", path)
