using Test
include("run.jl")

# Enumerate all 4^N exclusive arm assignments on a short record.
# Each probability is propagated by the actual (small) hidden-state maps.
function enumerate_paths(m,dt,w,d)
    N=m.config.steps; W=round(Int,w/dt); L=N*dt
    function statistic(clicks)
        n=sum(clicks); p=t=0
        for j=1:W:N
            a,b,c=vec(sum(view(clicks,:,j:j+W-1),dims=2))
            p+=a*b+a*c+b*c; t+=a*b*c
        end
        (n/L,3p/(L*w),27t/(L*w^2))
    end
    z=S=(0.,0.,0.)
    for path in Iterators.product(ntuple(_->0:3,N)...)
        raw=zeros(Int,3,N); obs=copy(raw); last=fill(-d,3); v=m.x0
        for (j,a) in enumerate(path)
            if a==0
                v=m.no_jump*v
            else
                v=(dt/3).*(m.jump*v)
                raw[a,j]=1
                if j-last[a]>d
                    obs[a,j]=1; last[a]=j
                end
            end
        end
        z=z .+ sum(v).*statistic(raw)
        S=S .+ sum(v).*(statistic(raw).-statistic(obs))
    end
    z,S
end
function compare()
    rng=Xoshiro(92817)
    for (dt,d) in ((.25,1),(.25,2),(.5,2))
        T=[.81 .38;.19 .62]
        J=[.42 .57;.33 .88]
        m=(;no_jump=T-dt*J,jump=J,x0=[2/3,1/3],diagonal=1:2,config=(;steps=8))
        K=kernel(m,dt)
        buf=Buffers(K)
        ideal,ref=enumerate_paths(m,dt,1,d)
        c=settings(K,1,dt;bins=round(Int,8dt),d)
        @test collect(ideal) ≈ collect(c.ideal)
        samples=[sample(rng,K,buf,c) for _=1:300_000]
        for i=1:3
            x=getindex.(samples,i)
            @test abs(mean(x)-ref[i])<5std(x)/sqrt(length(x))
        end
        r=assess(c.ideal,samples,812;B=100)
        truth=connected(ideal)-connected(ideal .- ref)
        @show dt,d,truth,r.value,r.dev
        @test abs(r.value-truth)<5r.dev
        @test isapprox(r.value,connected(c.ideal)-connected(c.ideal .- r.h);atol=1e-14)
        @test !isapprox(r.value,mean([bias(c.ideal,x) for x in samples]);atol=1e-8)
        @test sample(rng,K,buf,settings(K,1,dt;bins=round(Int,8dt),d=0))==(0.,0.,0.)
    end
end
@testset "Paired bootstrap" begin
    x=[(.5,.4,.2),(.1,.01,.009),(.4,.02,.03)]
    z=(1.,.4,.3)
    rng=Xoshiro(345)
    expected=[average([x[rand(rng,1:3)] for _ in 1:3]) for _ in 1:80]
    r=assess(z,x,345;B=80)
    @test assess(z,fill(x[1],30),345;B=500).dev==0.
    @test r.draws==expected
    @test r.dev≈std([connected(z)-connected(z .- h) for h in expected])
end
@testset "Exact short-record means including cross-bin recovery" begin
    compare()
end
if "--short" ∉ ARGS
@testset "Unmarked-step sums and sparse propagation" begin
    for (M,p,b) in ((2,.95,.01),(4,.35,.10),(6,.05,.1),(6,.95,.05),(7,.05,.09),(7,.45,.10),(7,.95,.01))
        dt=.0025
        m,order=checked_maps(M,p,b,dt)
        @test order==0 && length(m.x0)==2^M*(2^M+1)÷2
        K=kernel(m,dt)
        full=m
        T=full.no_jump+dt*full.jump
        initial=copy(full.x0)
        if M>=6
            # Independently relax the initial state in unscaled coordinates.
            L=(full.no_jump-I)/dt+full.jump
            for _=1:600
                initial .+= .1 .* (L*initial)
            end
            initial ./=sum(initial[full.diagonal])
        end
        buf=Buffers(K)
        for times in ([1,3,60,800,1000,1400],[1,1400,5000,5005,6000,20000],
                      [1,2,3,4,5,6,7,8,9],[1,61,62,1201,1203,1204,1270,29999])
            v=copy(initial); tmp=similar(v); prev=0
            for (n,t) in enumerate(times)
                for _=prev+1:t-1
                    mul!(tmp,T,v); v,tmp=tmp,v
                end
                v=full.jump*v
                prev=t
                ref=sum(v[full.diagonal])
                value=density(K,times,n,buf.x,buf.y)
                println(join(("direct",M,p,b,n,t,ref,value,abs(value-ref)/p^n,abs(value/ref-1)),","))
                @test isapprox(value,ref;rtol=1e-8,atol=1e-11*p^n)
            end
        end
    end
end
end
