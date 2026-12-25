# Ordinary quantum trajectories, equal splitting, complete fixed-width bins.
include("trajectories.jl")
using .Trajectories: OUT, ATOMS, STEPS, DT, TAU, STRIDE, LIMITS, Pooled,
                     base_seed, setup, batch, atomicwrite
using LinearAlgebra, Dates, SHA, Printf, FileWatching.Pidfile

const GRID = [(m,ip,ib) for ip in 95:-10:5 for ib in 10:-1:1 for m in ATOMS]
include("budget.jl")
const SOURCES = ("run.jl", "trajectories.jl", "budget.jl", "criteria.toml", "../pooled.jl",
                 "../../g3c_SNR_full_bias_optimized.jl",
                 "../../../g3c_SNR_auto.jl", "../../../fixed_bin.jl", "../../../bsr_signal.jl")
const SUMMARY = (:n,:ideal,:dead,:bias,:ideal_se,:dead_se,:bias_se,:triple,:pair,:cube,
                 :rel,:second,:pairs,:triples,:influence,:lost2,:lost22,:lost3,:lost32,
                 :affected2,:affected3)
const HEADER = "M,p,beta,w,dt,tau,first,count,seed,seconds,digest," * join(SUMMARY,",") * ",version,row_sha256"

function provenance(out)
    isfile(joinpath(out,"signals.csv")) || error("Initialize the pooled QRT inputs with uv run --locked \"original method/signals.py\" from parameter_search.")
    lines = ["Julia $VERSION, Distributions $(pkgversion(parentmodule(Pooled.Multinomial)))"]
    for name in SOURCES
        push!(lines, bytes2hex(sha256(read(joinpath(@__DIR__,name)))) * "  " * name)
    end
    push!(lines,bytes2hex(sha256(read(joinpath(out,"signals.csv")))) * "  signals.csv")
    manifest = join(lines,"\n")*"\n"
    version = bytes2hex(sha256(manifest))
    for (name,content) in (("sources.sha256",manifest),("version.txt",version*"\n"))
        path = joinpath(out,name)
        if isfile(path)
            read(path,String)==content || error("Source mismatch at $path. Refusing to mix simulations.")
        else
            atomicwrite(io->write(io,content),path)
        end
    end
    version
end

blockpath(out,key) = joinpath(out,"blocks",@sprintf("%d_%02d_%02d.csv",key...))
histpath(path,w,start) = joinpath(splitext(path)[1],"$(w)_$(start).csv")

# The index holds a digest per immutable batch and cumulative summaries.
# Reading the queue needs only the index. Advancing needs the paired counts.
function loadpoint(path,key,version; restore=true)
    m,ip,ib = key
    seed = base_seed(key...)
    lines = isfile(path) ? readlines(path) : [HEADER]
    first(lines)==HEADER && isodd(length(lines)) || error("Unpaired or invalid checkpoint $path")
    total = (Pooled.Hist(),Pooled.Hist())
    n = 0
    sec = 0.
    status = (:pending,:pending)
    for i in 2:2:length(lines)
        z = map((2,3)) do w
            c = Pooled.readindexrow(lines[i+w-2])
            length(c)==12+length(SUMMARY) && last(c)==version || error("Incompatible checkpoint $path")
            @assert parse.(Float64,c[1:6]) == [m,ip/100,ib/100,w,DT,TAU]
            @assert parse(Int,c[7])==n+1 && parse(Int,c[9])==seed
            count, seconds = parse(Int,c[8]), parse(Float64,c[10])
            @assert count>0 && 0<seconds<Inf && n+count<=STRIDE
            if restore
                h = Pooled.loadhist(histpath(path,w,n+1),c[11])
                sum(values(h))==count || error("Wrong count in $path at record $(n+1)")
                Pooled.combine!(total[w-1],h)
            end
            vals = ntuple(j -> parse(SUMMARY[j] in (:n,:lost2,:lost22,:lost3,:lost32,:affected2,:affected3) ? Int : Float64,c[11+j]),length(SUMMARY))
            s = NamedTuple{SUMMARY}(vals)
            @assert s.n==n+count && 0<=s.affected3<=s.affected2<=s.n
            @assert isapprox(s.bias,s.ideal-s.dead;atol=1e-13)
            (count,seconds,s)
        end
        @assert z[1][1:2]==z[2][1:2]
        n += z[1][1]
        sec += z[1][2]
        status = updated(status,(z[1][3],z[2][3]),sec)
    end
    (;lines,total,n,sec,status,blocks=length(lines)÷2)
end

function commit(path,key,version,point,chunk,count,seconds)
    m,ip,ib = key
    lines = copy(point.lines)
    mkpath(splitext(path)[1])
    summaries = map((2,3),point.total,chunk) do w,h,b
        @assert sum(values(b))==count && sum(values(h))==point.n
        digest = Pooled.savehist(histpath(path,w,point.n+1),b)
        Pooled.combine!(h,b)
        s = Pooled.summarize(h,75,w)
        vals = map(k->getproperty(s,k),SUMMARY)
        push!(lines,Pooled.indexrow((m,ip/100,ib/100,w,DT,TAU,point.n+1,count,base_seed(key...),
                                     seconds,digest,vals...,version)))
        s
    end
    atomicwrite(path) do io
        foreach(line->println(io,line),lines)
    end
    summaries
end

finished(x) = :pending ∉ x.status
function nextcount(key,point)
    # Give every setting a short first visit. Then a round takes longer,
    # with each setting receiving a bounded wall-time slice, not a record cap.
    t = Threads.nthreads()
    if point.blocks==0
        return t * (key[1]==2 ? 200 : key[1]==4 ? 10 : 1)
    end
    seconds = min(MAX_SECONDS-point.sec,point.blocks==1 ? 2. : point.blocks==2 ? 8. : 30.)
    return t * clamp(round(Int,seconds*point.n/point.sec/t),1,100_000)
end

function advance(out,key,v)
    path = blockpath(out,key)
    point = loadpoint(path,key,v)
    finished(point) && return true
    n = nextcount(key,point)
    job = setup(key...)
    sec = @elapsed chunk = batch(job,point.n+1,n)
    q = commit(path,key,v,point,chunk,n,sec)
    status = updated(point.status,q,point.sec+sec)
    m,ip,ib = key
    @printf("%s M=%d p=%.2f beta=%.2f n=%d +%d %.2f/s relSE=(%.4g,%.4g) eff_pairs=(%.1f,%.1f) eff_triples=(%.1f,%.1f) status=(%s,%s)\n",
        string(now()),m,ip/100,ib/100,point.n+n,n,n/sec,q[1].rel,q[2].rel,
        q[1].pairs,q[2].pairs,q[1].triples,q[2].triples,string(status[1]),string(status[2]))
    flush(stdout)
    :pending ∉ status
end

function rungrid(out,jobs;once=false)
    mkpath(joinpath(out,"blocks"))
    mkpidlock(joinpath(out,"run.pid");wait=false,stale_age=300) do
        version = provenance(out)
        println(now()," pid=",getpid()," threads=",Threads.nthreads()," version=",version,
                " criteria=",LIMITS," settings=",length(jobs))
        flush(stdout)
        # Resume the least-visited settings first after interruption.
        points = Dict(k=>loadpoint(blockpath(out,k),k,version;restore=false) for k in jobs)
        active = filter(k->!finished(points[k]),jobs)
        println("Eligible settings: ",length(active),"/",length(jobs),", skipped cells: ",
                sum(count(==(:skipped),x.status) for x in values(points)))
        flush(stdout)
        sort!(active,by=k->countlines_or_zero(blockpath(out,k)),alg=Base.Sort.MergeSort)
        while !isempty(active)
            next = eltype(active)[]
            for key in active
                if isfile(joinpath(out,"PAUSE"))
                    println(now()," Paused at checkpoint boundary")
                    return
                end
                advance(out,key,version) || push!(next,key)
            end
            active = next
            println(now()," Pass complete, ",length(active)," remaining settings")
            flush(stdout)
            once && return
        end
        println(now()," No pending widths remain")
    end
end
countlines_or_zero(path) = isfile(path) ? countlines(path) : 0

function main(args)
    BLAS.set_num_threads(1)
    if args==["--all"] || args==["--once"]
        rungrid(OUT,GRID; once=args==["--once"])
    elseif length(args)==3
        m = parse(Int,args[1])
        p,b = parse.(Float64,args[2:3])
        key = (m,round(Int,p*100),round(Int,b*100))
        key in GRID && p==key[2]/100 && b==key[3]/100 || error("Off-grid setting")
        rungrid(OUT,[key])
    else
        error("Specify --all, --once, or M p beta. Existing blocks are resumed.")
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    main(ARGS)
end
