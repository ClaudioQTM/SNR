"""Independently integrate the connected Isserlis reference on Gauss–Legendre nodes."""
module CheckGaussian

using LinearAlgebra
include("../simplified method/check_signals.jl")
const H = CheckSignals.HeatmapSignals
const OUT = normpath(joinpath(@__DIR__, "..", "heatmaps", "original_method_finite_trajectories", "pooled"))
const KEY = Tuple{Int,Float64,Float64,Int}

# At each of the three times, the two slots are a† and a. A connected Wick
# pairing of these slots is either a triangle (8 choices), or a path with
# the unpaired slots replaced by their means (3 × 8 choices). Enumerating
# them avoids both the production formula and subtracting disconnected terms.
contractions(f,c) = ((conj(f),c), (conj(c),f))
function connected(mu, f, c, i, j, k)
    a, b, d = contractions(f[i],c[i]), contractions(f[j],c[j]), contractions(f[k],c[k])
    means = (conj(mu),mu)
    value = zero(mu)
    for x in 1:2, y in 1:2, z in 1:2
        # Times 1,2,3 are ordered latest to earliest. The successive
        # delays are indexed by i,j and the full span by k.
        ab, bc, ca = a[x][3-y], b[y][3-z], d[3-x][z]
        value += ab*bc*ca + means[x]*means[3-y]*bc*ca +
                 means[y]*means[3-z]*ca*ab + means[z]*means[3-x]*ab*bc
    end
    return real(value)
end

function gauss(ref, ops, w, n)
    roots, vectors = eigen(SymTridiagonal(zeros(n), [k/sqrt(4k^2-1) for k in 1:n-1]))
    x, weights = (roots .+ 1) ./ 2, vectors[1,:].^2
    # For v = wx and u = vy, the normalized three-time integration measure
    # including the placement factor (w-v) is 6x(1-x) dx dy.
    v = w .* x
    u = v * x'
    lag = reverse(u, dims=2)  # y and 1-y are reflected quadrature nodes
    times = sort!(unique!(vcat(v, vec(u))))
    index = Dict(t=>i for (i,t) in enumerate(times))
    L, _, a = ops
    mu = tr(a*ref.rho_ss)
    # Directly propagate the centered conditional operator at the GL delays.
    state = CheckSignals.evolve(L, vec((a-mu*I)*ref.rho_ss), times)
    f, c = vec(vec(a')'*state), vec(vec(a)'*state)
    return sum(6x[i]*(1-x[i])*weights[i]*weights[j] *
               connected(mu,f,c,index[u[i,j]],index[lag[i,j]],index[v[i]])
               for i in 1:n, j in 1:n)
end

relative(a,b) = abs(a-b)/max(abs(b),1e-15)

function readrows()
    rows = Dict{KEY,Tuple{Float64,Float64}}()
    open(joinpath(OUT,"signals.csv")) do io
        readline(io) == H.SearchSignals.HEADER * ",gaussian_c401,gaussian_c" ||
            error("Unexpected Gaussian reference header")
        for line in eachline(io)
            fields = split(line,',')
            length(fields) == 12 || error("Invalid reference row")
            key = (parse(Int,fields[1]), parse(Float64,fields[2]),
                   parse(Float64,fields[3]), parse(Int,fields[4]))
            haskey(rows,key) && error("Duplicate reference at $key")
            lo, hi = parse.(Float64,fields[11:12])
            isfinite(lo) && isfinite(hi) || error("Non-finite reference at $key")
            rows[key] = (lo,hi)
        end
    end
    Set(keys(rows)) == Set((job...,w) for job in H.GRID if job[1] in (2,4,6) for w in (2,3)) ||
        error("Expected the complete 600-cell reference grid")
    return rows
end

function probes(rows)
    keys_to_check = Set{KEY}()
    for m in (2,4,6), w in (2,3)
        group = sort!([k for k in keys(rows) if k[1] == m && k[4] == w])
        push!(keys_to_check, (m,.95,.10,w), (m,.45,.05,w),
              argmin(k -> abs(rows[k][2]), group),
              argmax(k -> relative(rows[k]...), group))
    end
    return sort!(collect(keys_to_check))
end

function main()
    BLAS.set_num_threads(1)
    rows = readrows()
    checks = probes(rows)
    lines = ["M,p,beta,w,gaussian_c401,gaussian_c,GL10,GL16,grid_relative_change,GL_relative_change,relative_difference_801_GL16"]
    worst = 0.
    for setting in unique(k[1:3] for k in checks)
        ref, ops = H.problem(setting...)
        for key in checks
            key[1:3] == setting || continue
            coarse, fine = rows[key]
            lo, hi = (gauss(ref,ops,key[4],n) for n in (10,16))
            isapprox(lo,hi; atol=1e-15,rtol=1e-5) || error("GL10/16 discrepancy at $key: $lo vs $hi")
            isapprox(fine,hi; atol=1e-15,rtol=1e-3) || error("801/GL16 discrepancy at $key: $fine vs $hi")
            worst = max(worst,relative(fine,hi))
            push!(lines,join((key...,coarse,fine,lo,hi,relative(coarse,fine),
                              relative(lo,hi),relative(fine,hi)),','))
        end
    end
    mktemp(OUT) do tmp,io
        foreach(line -> println(io,line), lines)
        close(io)
        Base.Filesystem.rename(tmp,joinpath(OUT,"gaussian_checks.csv"))
    end
    println("Verified ",length(checks)," connected Gaussian probes. Maximum relative 801/GL16 difference ",worst)
end

end

if abspath(PROGRAM_FILE) == @__FILE__
    CheckGaussian.main()
end
