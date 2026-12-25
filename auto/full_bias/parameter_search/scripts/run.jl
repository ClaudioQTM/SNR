include("../src/sampler.jl")
include("../src/reduced.jl")
const GRID_P = [0.005,0.01,0.02,0.03,0.04,0.05,0.06,0.08,0.10,0.125,0.15,0.20,0.25,0.30,0.40,0.50,0.60,0.70]
const GRID_B = [0.01,0.02,0.03,0.04,0.05,0.06,0.07,0.08,0.09,0.095,0.099]
const HEADER=join(("stage","M","p","beta","first","seed","dt","w","tau","seconds",FIELDS...,"maxd"),",")
function runpoint(stage,M,p,beta,n;chunk=n>=5_000_000 ? 500_000 : 65536)
    occursin(r"^[A-Za-z][A-Za-z0-9]*$",stage) || error("Use an alphanumeric stage name")
    @assert n>0 && chunk>0 && M in (2,4,6,7) && isfinite(p) && p>0 && 0<beta<.1
    tilt=startswith(stage,"pilot")
    paired=!tilt && !startswith(stage,"coarse")
    key=join((stage,M,p,beta),"_")
    seed=Int(parse(UInt64,bytes2hex(sha256("bsr4:"*key))[1:15],base=16))
    dest=joinpath(OUT,"blocks","$key.csv")
    mkpath(dirname(dest))
    body=isfile(dest) ? readlines(dest) : [HEADER]
    @assert body[1]==HEADER && (length(body)-1) % (paired ? 8 : 4)==0
    start=1
    for (i,s) in enumerate(body[2:end])
        f=split(s,',')
        @assert length(f)==11+length(FIELDS) && parse(Int,f[6])==seed
        @assert join(f[1:4],"_")==key
        @assert parse(Float64,f[7])==(mod1(i,paired ? 8 : 4)<=4 ? .005 : .0025)
        @assert (parse(Int,f[8]),parse(Float64,f[9]))==OBS[mod1(i,4)]
        if mod1(i,paired ? 8 : 4)==1
            @assert parse(Int,f[5])==start
            start+=round(Int,parse(Float64,f[11]))
        end
    end
    start>n && return
    ts=time()
    steps=paired ? [15000,30000] : [15000]
    models=if M<=4
        [model_for(M,p,beta,t) for t in steps]
    else
        order=tilt ? 79 : endswith(stage,"64") ? 64 : 160
        [Reduced.project(model_for(M,p,beta,t);order) for t in steps]
    end
    tables=tilt || (M==2 && !startswith(stage,"edge")) ? map(survival_table,models) : map(fasttable,models)
    for k in start:chunk:n
        span=k:min(n,k+chunk-1)
        elapsed=@elapsed data=batch(models,tables,seed,span,tilt)
        for (j,a) in enumerate(data)
            w,tau=OBS[mod1(j,4)]
            push!(body,join((stage,M,p,beta,k,seed,75/steps[cld(j,4)],w,tau,elapsed,a.v...,a.maxd),','))
        end
        open(dest*".part","w") do io
            foreach(s->println(io,s),body)
        end
        Base.Filesystem.rename(dest*".part",dest)
        if k==start || last(span)==n || (last(span)÷chunk)%10==0
            @printf("%s %s %d/%d elapsed %.2fs\n",string(now()),key,last(span),n,time()-ts)
            flush(stdout)
        end
    end
end
function main(args)
    if args==["grid"]
        for M in (2,4)
            for (p,b) in [(0.8,0.08); [(p,b) for p in GRID_P for b in reverse(GRID_B)]]
                runpoint("pilot",M,p,b,4096)
            end
        end
    else
        @assert length(args)%5==0 && !isempty(args)
        for (stage,M,p,b,n) in Iterators.partition(args,5)
            runpoint(stage,parse(Int,M),parse(Float64,p),parse(Float64,b),parse(Int,n))
        end
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    main(ARGS)
end
