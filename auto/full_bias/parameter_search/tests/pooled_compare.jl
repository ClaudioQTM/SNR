# Independent comparison at matched physical settings. No grid files are read or written.
using Test, Random, Statistics
include("../simplified method/reference.jl")
include("../simplified method/checked_maps.jl")

function check_methods()
    starts = sort!([MapReference.base_seed(m,ip,ib)+offset
                    for m in (2,4,6,7) for ip in 5:10:95 for ib in 1:10
                    for offset in (0, MapReference.ROUTING_OFFSET)])
    @test minimum(diff(starts)) >= 10^8
    M,p,beta,dt = 2,0.85,0.10,0.0025
    direct = MapReference.simulate(M,85,10,100_000)
    K = kernel(first(checked_maps(M,p,beta,dt)),dt)
    for (w,line) in zip((2,3),direct)
        ref = NamedTuple{Tuple(Symbol.(split(MapReference.HEADER,',')))}(
            Tuple(parse.(Float64,split(line,','))))
        @test (ref.M,ref.p,ref.beta,ref.dt,ref.w,ref.order) == (M,p,beta,dt,w,0)
        @test ref.bias ≈ ref.ideal-ref.dead
        @test ref.shift ≈ ref.bias-ref.bias_coarse
        c = settings(K,w,dt)
        buf = Buffers(K)
        rng = Xoshiro(20192+w)
        loss = [sample(rng,K,buf,c) for _ in 1:65_536]
        # Directly bootstrap common draw indices. Compute C from the means in
        # each sample without the production control code or stopping criteria.
        function estimate(ids)
            total = (0.,0.,0.)
            for i in ids
                total = total .+ loss[i]
            end
            i,pair,t = c.ideal .- total ./ length(ids)
            t - 3*pair*i + 2*i^3
        end
        i0,p0,t0 = c.ideal
        zero = t0 - 3*p0*i0 + 2*i0^3
        dead = estimate(eachindex(loss))
        n = length(loss)
        se = std([estimate(rand(rng,1:n) for _ in 1:n) for _ in 1:1000])
        delta = zero-dead
        z = (ref.bias-delta)/hypot(ref.se,se)
        println((; w, direct=ref.bias, trajectory_se=ref.se, marked=delta, marked_se=se, z))
        @test abs(z) < 5
        @test abs(ref.ideal-zero) < 5ref.ideal_se
        @test abs(ref.dead-dead) < 5hypot(ref.dead_se,se)
        @test isapprox(bias(c.ideal,reduce((a,b)->a.+b,loss)./n),delta;atol=1e-13)
    end
end

@testset "Direct and marked moments at matched dt, T, routing and detector recovery" check_methods()
