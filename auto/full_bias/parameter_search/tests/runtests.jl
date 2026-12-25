using Test
include("../scripts/run.jl")

@testset "Discrete propagation, counts and both step sizes" begin
    for steps in (15_000,30_000), (M,p,b) in ((2,.08,.09),(2,.4,.099),(4,.4,.099),(4,.8,.08))
        m=model_for(M,p,b,steps)
        tab=survival_table(m)
        radix=fasttable(m)
        buf=workspace(m)
        for r in 1:8
            check_waiting(m,tab,r)
            seed=m.config.seed+r
            obs,weight,n=onerecord!(buf,m,tab,seed,false)
            @test weight==1.
            @test buf.events==waiting_times(m,tab,r)
            @test onerecord!(buf,m,radix,seed,false)==(obs,weight,n)
            @test buf.events==waiting_times(m,tab,r)
            # Force missed clicks, a bin boundary and the discarded tail.
            for hits in (buf.events,vcat(collect(1:50),round.(Int,steps/75 .* [1.95,2,2.01,2.15,2.25,74.1,74.15,74.2])))
                arms=Int[]
                stats=observe(hits,steps,seed+1_000_000_000_000,arms)
                for (k,(w,tau)) in enumerate(OBS)
                    cfg=configuration(steps=steps,seed=seed+1_000_000_000_000-11,
                              trajectories=10,detector_dead_time=tau,bin_width=Float64(w))
                    a=first(FullBias.route(hits,cfg,1,false))
                    z,d=a.zero_dead_time,a.configured_dead_time
                    @test stats[k].D ≈ connected_G3(z)-connected_G3(d) atol=5e-13
                    @test stats[k].lost==(sum(z.singles)-sum(d.singles),z.pair_weight-d.pair_weight,z.triple_weight-d.triple_weight)
                    @test stats[k].ideal==z.triple_weight
                end
            end
        end
        @test counts([1,1+steps÷500,2+steps÷500],[1,1,1],steps,2,steps÷500).lost[1]==1
    end
end

@testset "Paired statistics under step refinement" begin
    m=[model_for(2,.5,.099,s) for s in (15000,30000)]
    tables=map(fasttable,m)
    n=5000
    both=batch(m,tables,43_000,1:n,false)
    for k in 1:4
        fine=NamedTuple{FIELDS}(both[k+4].v)
        coarse=NamedTuple{FIELDS}(both[k].v)
        @test fine.shift ≈ fine.d-coarse.d atol=1e-12
        @test fine.shift2 >= fine.shift^2/n
    end
    @test_throws AssertionError batch(m,tables,43_000,1:n,true)
end

@testset "Pilot importance weighting" begin
    m=model_for(2,.5,.099,15_000)
    t=survival_table(m)
    n=150_000
    direct=batch([m],[t],10_000_000,1:n,false)
    weighted=batch([m],[t],20_000_000,1:n,true)
    for j in 1:4
        z=NamedTuple{FIELDS}(direct[j].v)
        y=NamedTuple{FIELDS}(weighted[j].v)
        @test abs(y.sw-n) < 5sqrt(y.sw2-y.sw^2/n)
        @test abs(y.d-z.d)<5sqrt(y.d2+z.d2)
        @test abs(y.direct2/z.d2-1)<.25
        @test abs(z.hits/(75*n*m.reference.intensity)-1)<.01
        @test abs(y.hits/(75*n*m.reference.intensity)-1)<.02
        @test z.d2 ≈ z.tt+z.pp+z.cc+2(z.tc+z.tp+z.pc) rtol=1e-10
    end
    a=batch([m],[t],10_000_000,1:1000,false)
    b=batch([m],[t],10_000_000,1001:n,false)
    @test all(isapprox(collect((a[k]+b[k]).v),collect(direct[k].v);rtol=1e-12) for k in 1:4)
end
