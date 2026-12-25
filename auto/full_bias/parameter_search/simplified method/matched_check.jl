# Replay one completed setting, including adaptive counts and bootstrap means.
include("run.jl")
function matched_check(M,p,b,w;out=POOLED)
    check_sources(out)
    key=join((M,p,b),"_")
    path=joinpath(out,"full_blocks","$(key)_0.0025_$w.csv")
    @assert valid(path,key,w)
    rows=readlines(path)
    K=kernel(first(checked_maps(M,p,b,.0025)),.0025)
    c=settings(K,w,.0025)
    for (index,stage) in enumerate(("pilot","main"))
        j=2+(index-1)*(BOOT+1)
        n=parse(Int,split(rows[j],',')[8])
        rng=Xoshiro(seedof(key,stage))
        buf=Buffers(K)
        x=[sample(rng,K,buf,c) for _ in 1:n]
        r=assess(c.ideal,x,seedof(key,"$stage-bootstrap"))
        for (i,h) in enumerate((r.h,r.draws...))
            fields=split(rows[j+i-1],',')
            @assert collect((c.ideal...,r.support,r.triple_support,r.influence,h...)) ≈
                parse.(Float64,fields[[12:17;20:22]])
        end
        @show stage,n,r.value,r.dev
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    M,p,b,w=ARGS
    matched_check(parse(Int,M),parse(Float64,p),parse(Float64,b),parse(Int,w))
end
