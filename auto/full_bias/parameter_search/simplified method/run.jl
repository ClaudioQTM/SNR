include("paths.jl")
include("checked_maps.jl")
using FileWatching.Pidfile

const POOLED = joinpath(MAP_RESULTS,"pooled")
const ATOMS = (2,4,6,7)
const BOOT = 500
const PILOT = 65536
const MINIMUM = 16384
const CAP = parse(Int,get(ENV,"MARKED_DRAW_CAP","2097152"))
@assert CAP>=262144
const HEADER = "M,p,beta,w,dt,order,stage,n,seed,boot_seed,seconds,i0,p0,t0,support,triple_support,influence,passed,b,di,dp,dt3"
const SOURCES = ("run.jl","tagged.jl","checked_maps.jl","sparse_kernel.jl","../../g3c_SNR_full_bias_optimized.jl",
                 "../../../g3c_SNR_auto.jl","../../../fixed_bin.jl","../../../bsr_signal.jl")

# Retain the original draw stream names for paired widths. The bootstrap
# stream is disjoint. Resume only with the same estimator and kernel.
seedof(key,stage) = parse(UInt64,bytes2hex(sha256("pooled:$key:$stage"))[1:15],base=16)
function check_sources(out=POOLED;initialize=false)
    path=joinpath(out,"sources.sha256")
    files=join([bytes2hex(sha256(read(joinpath(@__DIR__,name))))*"  "*name for name in SOURCES],"\n")
    manifest="Julia $VERSION\n$files\n"
    if !isfile(path) && initialize
        isdir(joinpath(out,"full_blocks")) && !isempty(readdir(joinpath(out,"full_blocks"))) &&
            error("Blocks without provenance")
        write(path*".tmp",manifest)
        Base.Filesystem.rename(path*".tmp",path)
    end
    read(path,String)==manifest || error("Incompatible sources or Julia version. Use a fresh pooled directory.")
end

const Loss = NTuple{3,Float64}
function average(x)
    a=b=c=0.
    for (i,p,t) in x
        a+=i; b+=p; c+=t
    end
    (a,b,c) ./ length(x)
end
# Each resampled index selects the entire marked loss tuple. Identical
# seeds also pair the two resolutions in timestep.jl.
function bootstrap(x,seed; B=BOOT)
    n=length(x)
    @assert n>1 && B>1
    rng=Xoshiro(seed)
    out=Vector{Loss}(undef,B)
    for j in 1:B
        a=b=c=0.
        @inbounds for _ in 1:n
            i,p,t=x[rand(rng,1:n)]
            a+=i; b+=p; c+=t
        end
        out[j]=(a,b,c) ./ n
    end
    out
end

function assess(z,x,seed; B=BOOT)
    h=average(x)
    draws=bootstrap(x,seed;B)
    value=bias(z,h)
    bs=[bias(z,t) for t in draws]
    dev=all(==(first(bs)),bs) ? 0. : std(bs)
    rel=iszero(value) ? Inf : dev/abs(value)
    # Influence diagnostics use the first-order contribution around the
    # pooled moments. Only the full nonlinear bootstrap sets the error.
    i,p,t=z .- h
    a=b=c=d=0.
    for (di,dp,dt) in x
        influence=value+(dt-h[3])-3i*(dp-h[2])+(6i^2-3p)*(di-h[1])
        a+=influence^2; b+=influence^4; c=max(c,influence^2); d+=dt^2
    end
    support=b>0 ? a*a/b : 0.
    triple_support=d>0 ? (length(x)*h[3])^2/d : 0.
    influence=a>0 ? c/a : Inf
    ok=0<rel<=.10 && min(support,triple_support)>=30 && influence<=.1
    (;h,draws,value,dev,rel,support,triple_support,influence,ok)
end

function stage!(io,K,c,key,w,stage,target; B=BOOT)
    seed=seedof(key,stage)
    bs=seedof(key,"$stage-bootstrap")
    rng=Xoshiro(seed)
    buf=Buffers(K)
    x=Loss[]
    start=time()
    while true
        n=length(x)
        sizehint!(x,target)
        for _ in n+1:target
            push!(x,sample(rng,K,buf,c))
        end
        r=assess(c.ideal,x,bs;B)
        if stage=="pilot" || r.ok || target==CAP
            seconds=time()-start
            prefix=join((replace(key,'_'=>','),w,c.dt,0,stage,target,seed,bs,seconds,
                c.ideal...,r.support,r.triple_support,r.influence,r.ok),',')
            println(io,prefix,",0,",join(r.h,','))
            for (i,t) in enumerate(r.draws)
                println(io,prefix,",",i,",",join(t,','))
            end
            return r
        end
        target=ceil(Int,clamp(target*(r.rel/.08)^2,min(2target,CAP),CAP))
    end
end
function valid(path,key,w)
    isfile(path) || return false
    data=read(path,String)
    body,digest=split(data,"#sha256=";limit=2)
    strip(digest)==bytes2hex(sha256(body)) || error("Corrupt checkpoint $path")
    rows=split(chomp(body),'\n')
    length(rows)==1+2*(BOOT+1) && rows[1]==HEADER || error("Incompatible checkpoint $path")
    for (i,row) in enumerate(rows[2:end])
        c=split(row,',')
        stage=i<=BOOT+1 ? "pilot" : "main"
        length(c)==22 && join(c[1:3],"_")==key && parse(Int,c[4])==w && c[5]=="0.0025" &&
            c[6]=="0" && c[7]==stage && parse(UInt64,c[9])==seedof(key,stage) &&
            parse(UInt64,c[10])==seedof(key,"$stage-bootstrap") &&
            parse(Int,c[19])==mod(i-1,BOOT+1) || error("Incompatible rows at $path")
    end
    true
end
function complete_cell(path,key,w)
    valid(path,key,w) || return false
    row=split(readlines(path)[BOOT+3],',')
    parse(Bool,row[18]) || parse(Int,row[8])>=CAP
end
function point(M,p,b,dt=.0025;out=POOLED)
    dt==.0025 || error("Use timestep.jl for the paired resolution study")
    M in ATOMS && p in [i/100 for i in 5:10:95] && b in [j/100 for j in 1:10] || error("Off grid")
    key=join((M,p,b),"_")
    paths=[joinpath(out,"full_blocks","$(key)_$(dt)_$w.csv") for w=2:3]
    complete=[complete_cell(path,key,w) for (w,path) in zip(2:3,paths)]
    all(complete) && return
    m,order=checked_maps(M,p,b,dt)
    @assert order==0
    K=kernel(m,dt)
    for (w,path) in zip(2:3,paths)
        complete[w-1] && continue
        c=settings(K,w,dt)
        open(path*".tmp","w") do io
            println(io,HEADER)
            pilot=stage!(io,K,c,key,w,"pilot",PILOT)
            target=ceil(Int,clamp(PILOT*(pilot.rel/.08)^2,MINIMUM,262144))
            stage!(io,K,c,key,w,"main",target)
        end
        checksum=bytes2hex(sha256(read(path*".tmp")))
        open(io->println(io,"#sha256=",checksum),path*".tmp","a")
        Base.Filesystem.rename(path*".tmp",path)
        println("Completed ",path); flush(stdout)
    end
end
function main(args;out=POOLED)
    mkpath(out)
    mkpidlock(joinpath(out,"run.pid");wait=false,stale_age=300) do
        check_sources(out;initialize=true)
        mkpath(joinpath(out,"full_blocks"))
        if !isempty(args)
            for (M,p,b,dt) in Iterators.partition(args,4)
                point(parse(Int,M),parse(Float64,p),parse(Float64,b),parse(Float64,dt);out)
            end
            return
        end
        jobs=[(M,i/100,j/100) for i in 5:10:95 for j in 10:-1:1 for M in ATOMS]
        Threads.@threads :greedy for job in jobs
            point(job...;out)
        end
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    main(ARGS)
end
