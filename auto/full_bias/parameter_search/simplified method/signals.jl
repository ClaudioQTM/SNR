"""Compute the signed finite-bin QRT signals for the heat maps, including β=0.10."""
module HeatmapSignals

using LinearAlgebra, Printf, SparseArrays
include("paths.jl")
include("../scripts/signals.jl")
const F = SearchSignals.FullBias
const CSV = joinpath(MAP_RESULTS, "signals.csv")
const WIDTHS = (2, 3)
const ATOMS = (2,4,6,7)
const GRID = [(m, i/100, j/100) for m in ATOMS for i in 5:10:95 for j in 1:10]

# Share Taylor coefficients among successive output times while keeping the
# full Liouvillian. On each block z=||L||₁Δt ≤ 1, so the degree-20 remainder
# is bounded by exp(1)/21! < 6e-20 in the induced 1-norm before roundoff.
struct TaylorGrid{T}
    L::T
end
Base.adjoint(g::TaylorGrid) = TaylorGrid(copy(g.L'))
Base.copy(g::TaylorGrid) = g

function F.propagate_grid(g::TaylorGrid, initial, h, points)
    len = min(points-1, floor(Int, inv(h*opnorm(g.L, 1))))
    @assert len > 0
    basis = Matrix{ComplexF64}(undef, length(initial), 21)
    powers = ComplexF64[(i/len)^j for j in 0:20, i in 1:len]
    out = Matrix{ComplexF64}(undef, length(initial), points)
    out[:,1] .= initial
    @views for start in 1:len:points-1
        count = min(len, points-start)
        basis[:,1] .= out[:,start]
        for j in 1:20
            mul!(basis[:,j+1], g.L, basis[:,j])
            basis[:,j+1] .*= len*h/j
        end
        mul!(out[:,start+1:start+count], basis, powers[:,1:count])
    end
    out
end

function problem(m,p,b)
    (m,p,b) in GRID || throw(ArgumentError("Expected a heat-map grid point"))
    cfg = F.configuration(atom_count=m, alpha=sqrt(p), beta=b, total_time=75., steps=15_000)
    model = F.Sim.build_model(cfg)
    ops = F.qrt_operators(model)
    SearchSignals.reference(model, ops), ops
end

# For M=7,8, avoid large arrays for all 801 full vectors. Evolve the same
# unprojected master equation at Chebyshev nodes on [0,3] once for both
# widths. Interpolate only scalar correlations, then apply the same 401/801
# quadratures. Cross-check against half the node count and direct GL samples.
function snapshots(L,x,times)
    A = Matrix{Float64}(undef,length(x),length(times))
    A[:,1] .= x
    # Cover up to 0.25 time per block. The remainder of a Taylor series
    # after term k is bounded by ||term_k||₁ z/(k+1-z) when z<k+1.
    Q = Matrix{Float64}(undef,length(x),50)
    scale = opnorm(L,1)
    j = 1
    @views while j < length(times)
        stop = searchsortedlast(times,times[j]+.25)
        @assert stop > j
        h = times[stop]-times[j]
        z = scale*h
        Q[:,1] .= A[:,j]
        tolerance = 1e-17*norm(Q[:,1],1)
        k = 0
        while true
            k += 1
            @assert k < size(Q,2)
            mul!(Q[:,k+1],L,Q[:,k])
            Q[:,k+1] .*= h/k
            k+1>z && norm(Q[:,k+1],1)*z < tolerance*(k+1-z) && break
        end
        values = [((times[i]-times[j])/h)^r for r in 0:k, i in j+1:stop]
        mul!(A[:,j+1:stop],Q[:,1:k+1],values)
        j = stop
    end
    A
end

function interpolation(t,nodes)
    weights = [isodd(i) ? 1. : -1. for i in eachindex(nodes)]
    weights[1] *= .5
    weights[end] *= .5
    W = zeros(length(t),length(nodes))
    @views for (j,s) in enumerate(t)
        pos = findfirst(==(s),nodes)
        if isnothing(pos)
            W[j,:] .= weights ./ (s .- nodes)
            W[j,:] ./= sum(W[j,:])
        else
            W[j,pos] = 1.
        end
    end
    W
end

function chebyshev_signals(ref,ops,p,b)
    m = ref.config.atom_count
    Lc,Jc,ac = ops
    # Rephase the basis by excitation count as in FullBias.reduced_maps.
    # Keep all 4^M components, including nonsymmetric two-time states.
    phase = ComplexF64[(-im)^(m-count_ones(i-1)) for i in axes(ac,1)]
    U = Diagonal(phase)
    V = Diagonal(vec(phase*phase'))
    function checkedreal(A)
        @assert iszero(imag(A))
        real(A)
    end
    L = dropzeros!(checkedreal(V'*Lc*V))
    J = dropzeros!(checkedreal(V'*Jc*V))
    a = checkedreal(U'*ac*U)
    rho = checkedreal(U'*ref.rho_ss*U)
    Iout,mu,flux = vec(a'*a),tr(a*rho),real(ref.output_power)
    nodes = [1.5*(1-cospi(i/64)) for i in 0:64]
    first = snapshots(L,J*vec(rho),nodes)
    single = snapshots(L,vec(a*rho),nodes)
    obs = snapshots(copy(L'),Iout,nodes)
    g2 = first'*Iout
    f = single'*vec(a') .- mu^2
    c = single'*vec(a) .- mu^2
    g3 = obs'*(J*first)
    @assert abs(g3[1,1]-tr(ref.third_order_intensity*ref.rho_ss))<1e-11
    # The odd numbered nodes form a nested degree-32 interpolation.
    ix = 1:2:length(nodes)
    W = interpolation(nodes,nodes[ix])
    @assert maximum(abs,g3-W*g3[ix,ix]*W') < 1e-12
    for y in (f,c,g2)
        @assert maximum(abs,y-W*y[ix]) < 1e-12
    end
    map(WIDTHS) do w
        T = interpolation(range(0.,w,length=801),nodes)
        ff,cc,two = T*f,T*c,T*g2
        three = T*g3*T'
        diff = zeros(801,801)
        ideal,gaussian = similar(diff),similar(diff)
        for i in 1:801, j in 1:802-i
            k = i+j-1
            ideal[i,k] = three[j,i]
            gaussian[i,k] = F.gaussian_connected(mu,ff,cc,i,j,k) +
                             flux*(two[i]+two[j]+two[k])-2flux^3
            diff[i,k] = ideal[i,k]-gaussian[i,k]
        end
        coarse = F.bin_average(view(diff,1:2:801,1:2:801))
        fine = F.bin_average(diff)
        (m,p,b,w,coarse,fine,abs(coarse-fine)/abs(fine),flux,
         F.bin_average(ideal),F.bin_average(gaussian))
    end
end

# Compatibility with audit/check_estimators.jl.
const seven = chebyshev_signals

function compute(m,p,b)
    ref, (L, J, a) = problem(m,p,b)
    m>=7 && return chebyshev_signals(ref,(L,J,a),p,b)
    ops = (m == 2 ? L : TaylorGrid(L), J, a)
    map(WIDTHS) do w
        s = F.fixed_bin_signal(ref, ops, w)
        (m,p,b,w,s.delta401,s.delta801,s.relative_change,real(ref.output_power),
         s.ideal801,s.gaussian801)
    end
end

function converged(line)
    coarse,fine,change = parse.(Float64,split(line,',')[5:7])
    all(isfinite,(coarse,fine,change)) && coarse*fine>0 && change<=1e-3
end

function main()
    BLAS.set_num_threads(1)
    mkpath(dirname(CSV))
    cache = SearchSignals.readcache(CSV)
    rows = filter(kv -> first(kv)[1] in ATOMS,cache)
    for (k,line) in SearchSignals.readcache(SearchSignals.CSV)
        k[1:3] in GRID && k[4] in WIDTHS && converged(line) && get!(rows,k,line)
    end
    @assert all(k -> k[1:3] in GRID && k[4] in WIDTHS, keys(rows))
    println(length(rows), " cached width-specific signals")
    for (i,key) in enumerate(GRID)
        all(w -> haskey(rows,(key...,w)), WIDTHS) && continue
        pair = compute(key...)
        for row in pair
            rows[row[1:4]] = join(row, ',')
        end
        SearchSignals.savecache(CSV, merge(cache,rows))
        @printf("[%d/%d] M=%d p=%g β=%g S(2)=%.8g S(3)=%.8g max change=%.3g\n",
                i,length(GRID),key...,pair[1][6],pair[2][6],maximum(r[7] for r in pair))
        flush(stdout)
    end
    @assert length(rows)==length(GRID)*length(WIDTHS)
    @assert count(k -> k[3]==0.1, keys(rows))==20*length(ATOMS)
    bad = [k for (k,line) in rows if !converged(line)]
    isempty(bad) || error("Unresolved quadrature, check independently before using these signals: $bad")
    println(length(rows), " converged signed signals in ", CSV)
end

end

if abspath(PROGRAM_FILE)==@__FILE__
    HeatmapSignals.main()
end
