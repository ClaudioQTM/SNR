# Test the numerical projection specifically where losses are likely. This
# weighted comparison never enters the ordinary confirmation estimates.
include("../scripts/run.jl")
using Test
function compare_losses(M,p,beta,order,steps,n=16_384)
    m=model_for(M,p,beta,steps)
    a=Reduced.project(m;rank=448,order)
    b=Reduced.project(m;rank=576,order=224)
    wa,wb=workspace(a),workspace(b)
    ta,tb=survival_table(a),survival_table(b)
    signals=Dict{Int,Float64}()
    for line in readlines(joinpath(OUT,"signals.csv"))[2:end]
        f=split(line,',')
        if parse(Int,f[1])==M && parse(Float64,f[2])==p && parse(Float64,f[3])==beta
            signals[parse(Int,f[4])]=abs(parse(Float64,f[6]))
        end
    end
    different=0
    changed=zeros(Int,4)
    triples=zeros(Int,4)
    err=zeros(4)
    err2=zeros(4)
    for r in 1:n
        seed=17_000_000_000+r
        x,α,_=onerecord!(wa,a,ta,seed,true)
        y,β,_=onerecord!(wb,b,tb,seed,true)
        different+=wa.events!=wb.events
        for k in 1:4
            triples[k]+=y[k].lost[3]>0
            changed[k]+=x[k].D!=y[k].D
            e=(α*x[k].D-β*y[k].D)/signals[OBS[k][1]]
            err[k]+=e
            err2[k]+=e^2
        end
    end
    for k in 1:4
        w,tau=OBS[k]
        sem=sqrt(max(0.,err2[k]-err[k]^2/n)/(n-1)/n)
        @printf("M=%d p=%g beta=%g dt=%g w=%d tau=%g order=%d paths=%d history_diffs=%d affected3=%d D_diffs=%d BSR_shift=%.6g paired_SE=%.6g\n",
            M,p,beta,75/steps,w,tau,order,n,different,triples[k],changed[k],err[k]/n,sem)
        @test triples[k]>50
        @test abs(err[k]/n)+1.96sem < .005
    end
    flush(stdout)
end
@testset "Loss-enriched order comparison" begin
    for (p,b,o) in ((.24,.0999,64),(.245,.0999,64),(.25,.0999,64),(.30,.099,160)),
        M in (6,7),s in (15_000,30_000)
        compare_losses(M,p,b,o,s)
    end
end
