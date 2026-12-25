# Direct finite ensembles, with one photon and splitter record per trajectory.
include("../original method/trajectories.jl")
using .Trajectories: Trajectories, FullBias, DT, TAU, STRIDE, Pooled, base_seed, atomicwrite, LIMITS
using LinearAlgebra, Dates, SHA, Printf, FileWatching.Pidfile, TOML

const OUT = normpath(joinpath(@__DIR__, "..", "heatmaps", "original_method_finite_trajectories","pooled"))
const STUDY = TOML.parsefile(joinpath(@__DIR__, "study.toml"))
const ATOMS = Tuple(STUDY["atoms"])
@assert !isempty(ATOMS) && allunique(ATOMS) && issubset(ATOMS, Trajectories.ATOMS)
const REFERENCE_GRID = [(m,ip,ib) for ip in 95:-10:5 for ib in 10:-1:1 for m in Trajectories.ATOMS]
const GRID = filter(k -> k[1] in ATOMS, REFERENCE_GRID)
const T = Float64(STUDY["duration"])
const STEPS = round(Int, T/DT)
const CAP = 10_000
const SUMMARY = (:n,:ideal,:dead,:bias,:ideal_se,:dead_se,:bias_se,:triple,:pair,:cube,
                 :rel,:second,:pairs,:triples,:influence,:lost2,:lost22,:lost3,:lost32,
                 :affected2,:affected3)
const HEADER = "M,p,beta,w,dt,tau,first,count,seed,seconds,digest," * join(SUMMARY,",") * ",version,row_sha256"

const SOURCES = ("run.jl", "../pooled.jl", "signals.jl", "../original method/trajectories.jl",
    "../original method/criteria.toml", "../simplified method/signals.jl","../scripts/signals.jl",
    "../../g3c_SNR_full_bias_optimized.jl", "../../../g3c_SNR_auto.jl",
    "../../../fixed_bin.jl", "../../../bsr_signal.jl")
@assert T/STEPS == DT == 0.005 && TAU == 0.15
@assert LIMITS["relative_se"] == LIMITS["influence"] == 0.10
@assert all(k -> LIMITS[k] == 0, ("second","pairs","triples"))

function setup(m,ip,ib; seed=base_seed(m,ip,ib), offset=STRIDE)
    # The offset is the original RNG stream separation. CAP limits the sampled indices.
    configs = map((2.,3.)) do width
        FullBias.configuration(atom_count=m, alpha=sqrt(ip/100), beta=ib/100,
            gamma_total=1., total_time=T, steps=STEPS, detector_dead_time=TAU,
            bin_width=width, splitter_probabilities=(1/3,1/3,1/3), trajectories=offset, seed=seed)
    end
    model = FullBias.prepare(configs[1])
    @assert length(model.x0) == 2^m*(2^m+1)÷2
    @assert norm((model.no_jump*model.x0-model.x0)/DT+model.jump*model.x0) < 1e-9
    (;model,configs)
end

function batch(job,start,n; threads=Threads.nthreads())
    1 <= start <= start+n-1 <= CAP || error("Invalid trajectory range")
    Trajectories.batch(job,start,n;threads)
end

passed(s) = Pooled.passed(s,LIMITS)
function status(pair)
    @assert pair[1].n == pair[2].n <= CAP
    all(passed,pair) && return :resolved
    pair[1].n == CAP ? :capped : :pending
end

function metrics(s,ref)
    bsr = s.bias/abs(ref.S)
    bsr_se = s.bias_se/abs(ref.S)
    snr = s.dead_se>0 ? abs(s.dead-ref.gaussian_c)/s.dead_se : NaN
    (;bsr,bsr_se,mean_dead=s.dead,se_dead=s.dead_se,snr)
end

# Only the deterministic QRT references can be reused from the pre-pooled grid.
signalpath(out) = isfile(joinpath(out,"signals.csv")) ? joinpath(out,"signals.csv") :
    joinpath(dirname(OUT),"signals.csv")

function references(out)
    refs = Dict{NTuple{4,Int},NamedTuple{(:S,:gaussian_c),Tuple{Float64,Float64}}}()
    lines = readlines(signalpath(out))
    @assert first(lines) == "M,p,beta,w,S401,S,relative_change,flux,ideal,gaussian,gaussian_c401,gaussian_c"
    for line in lines[2:end]
        m,p,b,w,lo,S,_,flux,ideal,full,coarse,c = parse.(Float64,split(line,','))
        key = (Int(m),round(Int,p*100),round(Int,b*100),Int(w))
        @assert key[1:3] in REFERENCE_GRID && p==key[2]/100 && b==key[3]/100 && w in (2,3)
        @assert !haskey(refs,key) && flux>0 && isfinite(S) && !iszero(S)
        @assert isapprox(S,ideal-full; rtol=1e-10,atol=1e-14) && abs(lo/S-1)<=1e-3
        @assert isfinite(c) && abs(coarse-c)<=1e-3*max(abs(c),1e-15)
        refs[key] = (;S,gaussian_c=c)
    end
    @assert length(refs) == 2length(REFERENCE_GRID)
    refs
end

function provenance(out)
    # Duration is part of every checkpoint. Extending the selected grid leaves existing records valid.
    lines = ["Julia $VERSION, Distributions $(pkgversion(parentmodule(Pooled.Multinomial))), T=$(Int(T)), steps=$STEPS"]
    for name in SOURCES
        push!(lines,bytes2hex(sha256(read(joinpath(@__DIR__,name)))) * "  " * name)
    end
    push!(lines,bytes2hex(sha256(read(signalpath(out)))) * "  signals.csv")
    manifest = join(lines,"\n")*"\n"
    version = bytes2hex(sha256(manifest))
    for (name,content) in (("sources.sha256",manifest),("version.txt",version*"\n"))
        path = joinpath(out,name)
        if isfile(path)
            read(path,String)==content || error("Incompatible inputs at $path. Refusing to mix simulations.")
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
    decision = :pending
    for i in 2:2:length(lines)
        decision == :pending || error("Extra records after stop at $path")
        z = map((2,3)) do w
            c = Pooled.readindexrow(lines[i+w-2])
            length(c)==12+length(SUMMARY) && last(c)==version || error("Incompatible checkpoint $path")
            @assert parse.(Float64,c[1:6]) == [m,ip/100,ib/100,w,DT,TAU]
            @assert parse(Int,c[7])==n+1 && parse(Int,c[9])==seed
            count, seconds = parse(Int,c[8]), parse(Float64,c[10])
            @assert count>0 && 0<seconds<Inf && n+count<=CAP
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
        decision = status((z[1][3],z[2][3]))
    end
    (;lines,total,n,sec,decision,blocks=length(lines)÷2)
end

function commit(path,key,version,point,chunk,count,seconds)
    m,ip,ib = key
    @assert point.decision == :pending && 0 < count <= CAP-point.n && 0 < seconds < Inf
    lines = copy(point.lines)
    mkpath(splitext(path)[1])
    summaries = map((2,3),point.total,chunk) do w,h,b
        @assert sum(values(b))==count && sum(values(h))==point.n
        digest = Pooled.savehist(histpath(path,w,point.n+1),b)
        Pooled.combine!(h,b)
        s = Pooled.summarize(h,T,w)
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

function nextcount(key,point)
    # Same staged visits as the direct grid, clipping even non-thread-aligned tails.
    t = Threads.nthreads()
    if point.blocks==0
        target = t * (key[1]==2 ? 200 : key[1]==4 ? 10 : 1)
    else
        seconds = point.blocks==1 ? 2. : point.blocks==2 ? 8. : 30.
        target = t * clamp(round(Int,seconds*point.n/point.sec/t),1,100_000)
    end
    min(CAP-point.n,target)
end

function advance(out,key,v,refs)
    path = blockpath(out,key)
    point = loadpoint(path,key,v)
    point.decision==:pending || return true
    n = nextcount(key,point)
    job = setup(key...)
    sec = @elapsed chunk = batch(job,point.n+1,n)
    total = commit(path,key,v,point,chunk,n,sec)
    a,b = map(w->metrics(total[w-1],refs[(key...,w)]),(2,3))
    m,ip,ib = key
    @printf("%s M=%d p=%.2f beta=%.2f n=%d +%d %.2f/s BSR=(%.5g,%.5g) SNR=(%.5g,%.5g) passed=(%s,%s) %s\n",
        string(now()),m,ip/100,ib/100,point.n+n,n,n/sec,a.bsr,b.bsr,a.snr,b.snr,
        string(passed(total[1])),string(passed(total[2])),string(status(total)))
    flush(stdout)
    status(total)!=:pending
end

function rungrid(out,jobs;once=false)
    all(in(GRID),jobs) || error("Requested setting outside the active study")
    mkpath(joinpath(out,"blocks"))
    mkpidlock(joinpath(out,"run.pid");wait=false,stale_age=300) do
        refs = references(out)
        version = provenance(out)
        println(now()," pid=",getpid()," threads=",Threads.nthreads()," version=",version,
                " T=",T," steps=",STEPS," cap=",CAP," settings=",length(jobs)," atoms=",ATOMS)
        points = Dict(k=>loadpoint(blockpath(out,k),k,version;restore=false) for k in jobs)
        active = filter(k->points[k].decision==:pending,jobs)
        sort!(active,by=k->points[k].blocks,alg=Base.Sort.MergeSort)
        while !isempty(active)
            next = eltype(active)[]
            for key in active
                if isfile(joinpath(out,"PAUSE"))
                    println(now()," Paused at checkpoint boundary")
                    return
                end
                advance(out,key,version,refs) || push!(next,key)
            end
            active = next
            println(now()," Pass complete, ",length(active)," remaining settings")
            flush(stdout)
            once && return
        end
        println(now()," All selected settings finished")
    end
end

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
