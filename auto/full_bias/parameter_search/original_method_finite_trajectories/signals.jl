"""Build the stationary connected Gaussian reference alongside the original signed S."""
module FiniteSignals
using LinearAlgebra, SHA, Printf
include("../simplified method/signals.jl")
const H = HeatmapSignals
const F = H.F
const OUT = normpath(joinpath(@__DIR__, "..", "heatmaps", "original_method_finite_trajectories", "pooled"))
const ORIGINAL = joinpath(dirname(dirname(OUT)), "original method")
const INPUT = isfile(joinpath(ORIGINAL,"signals.csv")) ?
    joinpath(ORIGINAL,"signals.csv") : joinpath(ORIGINAL,"pooled","signals.csv")
const CSV = joinpath(OUT, "signals.csv")
const HEADER = H.SearchSignals.HEADER * ",gaussian_c401,gaussian_c"

function reference(ref, ops, w)
    L, J, a = ops
    rho = ref.rho_ss
    mu, flux = tr(a*rho), real(ref.output_power)
    grid = ref.config.atom_count == 2 ? L : H.TaylorGrid(L)
    h = w/800
    single = F.propagate_grid(grid, vec(a*rho), h, 801)
    f = vec(vec(a')' * single) .- mu^2
    c = vec(vec(a)' * single) .- abs2(mu)
    # Independently reconstruct the archived *full* Gaussian bin average.
    first = F.propagate_grid(grid, J*vec(rho), h, 801)
    g2 = real.(vec(vec(a'*a)' * first))
    connected = zeros(801,801)
    full = similar(connected)
    for i in 1:801, j in 1:802-i
        k = i+j-1
        connected[i,k] = F.gaussian_connected(mu, f, c, i, j, k)
        full[i,k] = connected[i,k] + flux*(g2[i]+g2[j]+g2[k]) - 2flux^3
    end
    (F.bin_average(view(connected,1:2:801,1:2:801)), F.bin_average(connected), F.bin_average(full))
end

function main()
    BLAS.set_num_threads(1)
    mkpath(OUT)
    rows = H.SearchSignals.readcache(INPUT)
    settings = filter(k->k[1] in (2,4,6), H.GRID)
    @assert Set(keys(rows)) == Set((k...,w) for k in settings for w in (2,3))
    dest = CSV * ".part"
    largest = 0.
    open(dest, "w") do file
        println(file, HEADER)
        for (index,key) in enumerate(settings)
            ref, ops = H.problem(key...)
            for w in (2,3)
                line = rows[(key...,w)]
                @assert H.converged(line)
                coarse, fine, full = reference(ref, ops, w)
                archived = parse(Float64,last(split(line,',')))
                @assert isapprox(archived,full;atol=1e-14,rtol=1e-10) (key,w,archived,full)
                @assert isfinite(fine) && isfinite(coarse)
                largest = max(largest, abs(coarse-fine)/max(abs(fine),1e-15))
                println(file, line, ",", coarse, ",", fine)
            end
            if index%10 == 0
                @printf("%d/%d settings, max connected 401/801 relative change %.5g\n", index,length(settings),largest)
                flush(file)
                flush(stdout)
            end
        end
    end
    if isfile(CSV) && isfile(joinpath(OUT,"version.txt"))
        read(CSV) == read(dest) || error("Already sampled against different references")
    end
    Base.Filesystem.rename(dest,CSV)
    println("Verified ",length(rows)," QRT reference rows. SHA256 ",bytes2hex(sha256(read(CSV))))
end
end

if abspath(PROGRAM_FILE) == @__FILE__
    FiniteSignals.main()
end
