"""Audit the grid, archive matches, and signed QRT signals by independent quadrature."""
module CheckSignals

using LinearAlgebra, Test
include("signals.jl")
const H = HeatmapSignals
const F = H.F

# For M=8 evaluate the complex propagator directly at the Gauss delays.
# Share the matrix powers for delays within 8/||A||₁ of the starting time.
# The degree-56 remainder in the induced norm is bounded by
# exp(8) * 8^57 / 57! < 2.21e-22 per interval, before roundoff.
function direct_delays(A, x, times)
    out = Matrix{ComplexF64}(undef,length(x),length(times))
    basis = Matrix{ComplexF64}(undef,length(x),57)
    span = 8 / opnorm(A,1)
    j, start = 1, 0.
    @views while j <= length(times)
        stop = searchsortedlast(times,start+span)
        @assert stop >= j
        h = times[stop] - start
        basis[:,1] .= x
        for k in 1:56
            mul!(basis[:,k+1],A,basis[:,k])
            basis[:,k+1] .*= h/k
        end
        powers = ComplexF64[((times[i]-start)/h)^k for k in 0:56, i in j:stop]
        mul!(out[:,j:stop],basis,powers)
        x = out[:,stop]
        j, start = stop+1, times[stop]
    end
    out
end

# Use the original single-step QRT propagator for the smaller systems.
function evolve(A, x, times)
    length(x) == 4^8 && return direct_delays(A,x,times)
    out = Matrix{ComplexF64}(undef,length(x),length(times))
    scale = opnorm(A,1)
    start = 0.
    for (i,t) in enumerate(times)
        n = max(1,ceil(Int,(t-start)*scale/.24))
        g = F.propagate_grid(A,x,(t-start)/n,n+1)
        x = g[:,end]
        out[:,i] .= x
        start = t
    end
    out
end

# The ordered delays are u=w*x*y, v=w*x. The placement factor times the
# Jacobian, with both x and y on [0,1], is 6x(1-x).
function gauss(m,ops,w,n)
    jac = SymTridiagonal(zeros(n),[k/sqrt(4k^2-1) for k in 1:n-1])
    roots, vecs = eigen(jac)
    x, wt = (roots .+ 1)./2, vecs[1,:].^2
    v = w .* x
    u = v * x'
    # Reflected Legendre nodes obey 1-x[j] = x[n+1-j]. Reuse those
    # delays for M=8 to avoid storing nearly duplicate full-state vectors.
    lag = m.config.atom_count == 8 ? reverse(u,dims=2) : v .- u
    times = sort!(unique!(vcat(v,vec(u),vec(lag))))
    idx = Dict(t=>i for (i,t) in enumerate(times))
    L,J,a = ops
    rho, flux = m.rho_ss, real(m.output_power)
    mu, Iout = tr(a*rho), vec(a'*a)
    first = evolve(L,J*vec(rho),times)
    obs = evolve(copy(L'),Iout,times)
    single = evolve(L,vec(a*rho),times)
    g2 = real.(vec(Iout'*first))
    f = vec(vec(a')'*single) .- mu^2
    c = vec(vec(a)'*single) .- abs2(mu)
    second = J*first
    value = 0.
    for i in 1:n, j in 1:n
        r,s,t = idx[u[i,j]],idx[lag[i,j]],idx[v[i]]
        g3 = real(dot(view(obs,:,s),view(second,:,r)))
        gc = g3 - flux*(g2[r]+g2[s]+g2[t]) + 2flux^3
        value += 6x[i]*(1-x[i])*wt[i]*wt[j]*(gc-F.gaussian_connected(mu,f,c,r,s,t))
    end
    value
end

function main()
    BLAS.set_num_threads(1)
    rows = filter(kv -> first(kv)[1] in H.ATOMS,H.SearchSignals.readcache(H.CSV))
    archive = H.SearchSignals.readcache(H.SearchSignals.CSV)
    @testset "Full-bin quantum regression" begin
        @test Set(keys(rows)) == Set((job...,w) for job in H.GRID for w in H.WIDTHS)
        @test count(k->k[3]==0.1, keys(rows)) == 20*length(H.ATOMS)
        @test_throws ArgumentError H.problem(2,0.15,0.0999)
        common = intersect(keys(rows),keys(archive))
        @test all(k -> rows[k]==archive[k], common)
        changes = Dict{Tuple{Int,Float64,Float64,Int},Float64}()
        for (k,line) in rows
            lo,s,change,flux,ideal,gaussian = parse.(Float64,split(line,',')[5:end])
            @test H.converged(line)
            @test isapprox(change,abs(lo-s)/abs(s);atol=1e-14)
            @test isapprox(s,ideal-gaussian;atol=1e-14,rtol=1e-10)
            @test 0 < flux <= k[2]
            changes[k] = change
        end
        println(length(common)," archived rows matched. Worst relative change = ",maximum(values(changes)))
        # Include the exact new endpoint, largest discrepancy and weakest signal per M.
        probes = [(m,.95,.1,2) for m in H.ATOMS]
        for m in H.ATOMS
            push!(probes,argmax(filter(kv->first(kv)[1]==m,changes)))
            push!(probes,argmin(k->abs(parse(Float64,split(rows[k],',')[6])),
                                [k for k in keys(rows) if k[1]==m]))
        end
        for m in (7,)
            push!(probes,(m,.45,.05,3)) # Interior check on the interpolated correlations
        end
        append!(probes,[k for (k,change) in changes if change>1e-4])
        dest = joinpath(dirname(H.CSV),"full_signal_checks.csv")
        mktemp(dirname(dest)) do tmp,io
            println(io,"M,p,beta,w,S801,GL10,GL16,grid_relative_change,GL_relative_change")
            for k in sort!(unique!(probes))
                m,p,b,w = k
                ref,ops = H.problem(m,p,b)
                s = parse(Float64,split(rows[k],',')[6])
                lo = gauss(ref,ops,w,10)
                hi = gauss(ref,ops,w,16)
                @test abs(lo/hi-1)<1e-5
                @test abs(s/hi-1)<1e-3
                line = join((m,p,b,w,s,lo,hi,abs(s/hi-1),abs(lo/hi-1)),',')
                println(io,line)
                println(line)
                flush(stdout)
            end
            close(io)
            Base.Filesystem.rename(tmp,dest)
        end
    end
end

end

if abspath(PROGRAM_FILE)==@__FILE__
    CheckSignals.main()
end
