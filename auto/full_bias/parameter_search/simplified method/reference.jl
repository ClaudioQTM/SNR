"""Ordinary paired trajectories for a finite-N check of the marked-time method.

Run 'julia -t5 reference.jl 2 0.85 0.1 10000' for one setting or omit the
arguments for the original validation schedule. Outputs are in bias units.
"""
module MapReference

include("../src/sampler.jl")
include("../src/reduced.jl")
include("../pooled.jl")
const DIR = joinpath(dirname(@__DIR__), "heatmaps", "simplified method", "pooled")
const JOBS = [
    (2, 35, 10, 4_000_000),
    (2, 85, 10, 500_000),
    (4, 35, 10, 1_500_000),
    (4, 85, 10, 150_000),
    (6, 85, 10, 700_000),
    (2, 15,  5, 500_000),
    (7, 95, 10, 1_000_000),
]
const HEADER = "M,p,beta,w,tau,dt,dt_coarse,n,seed,order,bias,se,bias_coarse,se_coarse,shift,se_shift,ideal,dead,ideal_se,dead_se,support,triple_support,influence,triple,pair,cube"

# Keep both resolutions together until *after* resampling. A single set
# of multiplicities then serves both dead times and both timesteps.
function trajectories(models, configs, seed, n)
    tables = map(fasttable,models)
    nt = min(Threads.nthreads(), n)
    hist() = Dict{NTuple{12,Int},Int}()
    parts = [(hist(),hist()) for _ in 1:nt]
    Threads.@threads :static for j in 1:nt
        buffers = map(workspace,models)
        for r in j:nt:n
            records = map(models,tables,buffers,configs) do m,table,buf,widths
                path!(buf.events,buf.ratios,m,table,seed+r,false,buf.x,buf.y)
                map(cfg -> Pooled.observe(first(FullBias.route(buf.events,cfg,r,false))), widths)
            end
            for i in 1:2
                row = (records[1][i]...,records[2][i]...)
                h = parts[j][i]
                h[row] = get(h,row,0)+1
            end
        end
    end
    reduce((a,b) -> map((x,y) -> merge!(+,x,y),a,b),parts)
end

# Each atom count reserves separate emission and routing streams. Within
# each stream a setting uses at most 10^8 consecutive trajectory indices.
const ROUTING_OFFSET = 10^12
base_seed(M,ip,ib) = 2^61 + 2*(M-1)*ROUTING_OFFSET + (ip*100+ib)*10^8

function simulate(M,ip,ib,n; B=1000)
    p, beta = ip/100, ib/100
    @assert 0 < beta <= .1 && 0 < p < 1 && 1 < n < 10^8
    seed = base_seed(M,ip,ib)
    # Keep the original reference's large-chain approximation explicit.
    order = M >= 6 ? 160 : 0
    configs = map((15_000,30_000)) do steps
        map((2.,3.)) do w
            configuration(atom_count=M, alpha=sqrt(p), beta=beta, total_time=75.,
                steps=steps, bin_width=w, detector_dead_time=.15, seed=seed, trajectories=ROUTING_OFFSET)
        end
    end
    models = map(configs) do widths
        m = prepare(first(widths))
        order > 0 ? Reduced.project(m; order) : m
    end
    records = trajectories(models,configs,seed,n)
    map((2,3),records) do w,h
        sums = Pooled.totals(collect(keys(h)),collect(values(h)))
        estimate(x) = Pooled.connected.(Pooled.moments(x,75,w,n))
        coarse, fine = estimate(sums[1:6]), estimate(sums[7:12])
        draws = Pooled.resamples(h,B,12345)
        lo = [-(estimate(row[1:6])...) for row in draws]
        hi = [estimate(row[7:12]) for row in draws]
        ideal, dead = first.(hi), last.(hi)
        delta = ideal .- dead
        fine_hist = Pooled.Hist()
        for (row,f) in h
            k = row[7:12]
            fine_hist[k] = get(fine_hist,k,0)+f
        end
        z,d = Pooled.moments(sums[7:12],75,w,n)
        q = Pooled.diagnostics(fine_hist,75,w,z,d)
        bias = fine[1]-fine[2]
        bias_coarse = coarse[1]-coarse[2]
        sd(x) = all(==(first(x)),x) ? 0.0 : std(x)
        join((M,p,beta,w,.15,.0025,.005,n,seed,order,bias,sd(delta),
              bias_coarse,sd(lo),bias-bias_coarse,sd(delta.-lo),fine...,sd(ideal),sd(dead),
              q.second,q.triples,q.influence,z[3]-d[3],-3*(z[1]*z[2]-d[1]*d[2]),
              2*(z[1]^3-d[1]^3)),',')
    end
end

function main(args)
    jobs = JOBS
    if !isempty(args)
        length(args)==4 || error("Specify M p beta n")
        M,n = parse(Int,args[1]),parse(Int,args[4])
        p,b = parse.(Float64,args[2:3])
        ip,ib = round(Int,p*100),round(Int,b*100)
        M in (2,4,6,7) && p==ip/100 && b==ib/100 || error("Expected grid parameters")
        jobs = [(M,ip,ib,n)]
    end
    mkpath(DIR)
    path = joinpath(DIR, isempty(args) ? "reference.csv" : "reference_$(join(only(jobs),'_')).csv")
    rows = isfile(path) ? readlines(path) : [HEADER]
    @assert first(rows)==HEADER
    for job in jobs
        M,ip,ib,n=job
        all(w -> any(line -> startswith(line,"$M,$(ip/100),$(ib/100),$w,0.15,0.0025,0.005,$n,"),rows),2:3) && continue
        filter!(line -> !startswith(line,"$M,$(ip/100),$(ib/100),"),rows)
        out=simulate(job...)
        foreach(println,out)
        append!(rows,out)
        open(path*".tmp","w") do io
            foreach(s -> println(io,s),rows)
        end
        Base.Filesystem.rename(path*".tmp",path)
    end
end
end

if abspath(PROGRAM_FILE) == @__FILE__
    MapReference.main(ARGS)
end
