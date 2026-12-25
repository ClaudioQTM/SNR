# Compare the chosen dynamics against the original sparse time-step recursion
# and a higher-order projection using the same emissions and routing seeds.
include("../scripts/run.jl")
using Test

function check_model(M,p,b,steps,paths,order)
    m=model_for(M,p,b,steps)
    normal=Reduced.project(m;rank=448,order)
    high=Reduced.project(m;rank=576,order=224)
    tab=fasttable(normal)
    htab=fasttable(high)
    q=workspace(normal)
    h=workspace(high)
    for r in 1:4
        onerecord!(q,normal,tab,m.config.seed+r,false)
        @test q.events==Reduced.direct(m,r)
    end
    for (label,times) in (("ordinary",fill(2.5,6)),
                    ("cluster",[2.5,.1,.125,.125,.005,2.,2.5,5.5,11.5]))
        gaps=round.(Int,times.*(steps/75))
        ref=Reduced.conditional(m,gaps)
        z=Reduced.conditional(normal,gaps)
        for n in (4,length(gaps))
            e=maximum(abs,z[1,1:n]-ref[1,1:n])
            f=maximum(abs,z[2,1:n]./ref[2,1:n].-1)
            @printf("M=%d p=%g beta=%g dt=%g %s n=%d max_survival_abs=%.6g max_rate_rel=%.6g\n",M,p,b,75/steps,label,n,e,f)
            @test e<(n==4 ? 1e-6 : 1e-3) && f<(n==4 ? 1e-5 : 1e-2)
        end
    end
    hist=dif=0
    for r in 1:paths
        seed=16_000_000_000+r
        a=onerecord!(q,normal,tab,seed,false)
        c=onerecord!(h,high,htab,seed,false)
        hist+=q.events!=h.events
        dif+=a!=c
    end
    @printf("M=%d p=%g beta=%g dt=%g full=4/4 tested=%d changed_histories=%d changed_measurements=%d\n",M,p,b,75/steps,paths,hist,dif)
    flush(stdout)
    @test hist<=max(1,paths÷1000)
    @test dif==0
end
@testset "Projection and base-32 jump propagation" begin
    p=length(ARGS)>0 ? parse(Float64,ARGS[1]) : .3
    b=length(ARGS)>1 ? parse(Float64,ARGS[2]) : .099
    order=length(ARGS)>2 ? parse(Int,ARGS[3]) : 160
    println("Production projection order = ",order,". Comparison order = 224.")
    for M in (6,7), steps in (15000,30000)
        check_model(M,p,b,steps,25000,order)
    end
end
