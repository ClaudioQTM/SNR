"""Validate the six-atom Krylov approximation against the original sparse maps.

Run with `julia -t1 projection.jl`. Each fine-grid point receives a short
clustered test. The corner, middle and edge probes additionally receive
longer strings and a second timestep. These finite tests bound only the
sampled discrepancies. They do not enter the reported Monte Carlo S.E.
The complete order sweep includes intentionally low trial orders. An
invalid trace or nonpositive rate is recorded as Inf. Use
`julia -t1 projection.jl summary` to verify coverage and extract the
production-order discrepancies from the saved sweep.
"""
module ProjectionAudit

using LinearAlgebra, Printf
include("paths.jl")
include("../../bias_mechanism/records.jl")
include("../src/reduced.jl")
const DEST = joinpath(MAP_RESULTS, "projection.csv")
const ORDERS = (8, 12, 16, 24, 32, 40, 48, 64, 96)
const RANK = 448
const PROBES = [(p,b) for p in (.05,.45,.95) for b in (.01,.05,.10)]
const GRID = [(p/100,b/100) for p in 5:10:95 for b in 1:10]
const CLUSTER = ("short",[0.,.15,.145,2.375,.15,.05])
const STRINGS = [CLUSTER, ("ordinary",fill(2.5,6)),
                 ("burst",[2.5,.1,.125,.125,.005,2.,2.5,5.5,11.5])]
const HEADER = "M,p,beta,dt,rank,order,map,pattern,n_tags,max_abs_trace_error,max_rel_rate_error,rel_joint_error"

# N propagates a click-free gap. P = N+dt*J propagates an unrestricted
# gap between tagged detections. A product of the conditional traces and
# rates equals the joint density for that string (up to powers of dt).
function trace_rates(A,J,x0,diag,gaps)
    x = copy(x0)
    y = similar(x)
    obs = Matrix{Float64}(undef, 2, length(gaps))
    for (i,g) in enumerate(gaps)
        for _ in 1:g
            mul!(y,A,x)
            x,y = y,x
        end
        t = sum(view(x,diag))
        mul!(y,J,x)
        z = sum(view(y,diag))
        if !(0 < t <= 1+1e-8 && z > 0 && isfinite(z))
            obs[:,i:end] .= Inf
            return obs
        end
        obs[1,i] = t
        obs[2,i] = z/t
        x .= y ./ z
    end
    return obs
end

function compare(io,m,a,dt,p,b,unrestricted,strings)
    mode = unrestricted ? "P" : "N"
    A = unrestricted ? m.no_jump+dt*m.jump : m.no_jump
    B = unrestricted ? a.no_jump+dt*a.jump : a.no_jump
    for (label,times) in strings
        gaps = round.(Int,times./dt)
        ref = trace_rates(A,m.jump,m.x0,m.diagonal,gaps)
        all(isfinite,ref) || error("invalid reference: $p $b $dt $label $mode")
        for order in ORDERS
            order+1 <= length(a.x0) || continue
            # The leading columns of the balanced basis are shared across
            # orders. Taking the principal block saves repeated large SVDs.
            ix = 1:order+1
            vals = trace_rates(B[ix,ix],a.jump[ix,ix],a.x0[ix],a.diagonal,gaps)
            for n in unique((4,6,length(gaps)))
                e = maximum(abs,vals[1,1:n] - ref[1,1:n])
                f = maximum(abs,vals[2,1:n] ./ ref[2,1:n] .- 1)
                d = abs(prod(vals[:,1:n])/prod(ref[:,1:n])-1)
                println(io, join((6,p,b,dt,RANK,order,mode,label,n,e,f,d),','))
            end
        end
    end
end

function check(io,p,b,steps,probe)
    cfg = configuration(atom_count=6, alpha=sqrt(p), beta=b, total_time=75.,
                        steps=steps, bin_width=2., detector_dead_time=.15)
    m = prepare(cfg)
    a = nothing
    for order in reverse(ORDERS)
        try
            a = Reduced.project(m;rank=RANK,order)
            break
        catch err
            err isa ErrorException || rethrow()
            err.msg in ("Insufficient projection rank","Ill-conditioned projection","Unstable projected no-click map") || rethrow()
            @printf("p=%.2f b=%.2f order=%d excluded (%s)\n",p,b,order,err.msg)
        end
    end
    a === nothing && error("failed to project at $p $b $steps")
    dt = cfg.total_time/steps
    for unrestricted in (false,true)
        compare(io,m,a,dt,p,b,unrestricted,probe ? STRINGS : [CLUSTER])
    end
end

function summarize()
    lines = readlines(DEST)
    @assert first(lines) == HEADER
    rows = split.(lines[2:end], ',')
    key(r) = parse.(Float64,(r[2],r[3],r[4]))
    chosen = Dict{NTuple{3,Float64},Int}()
    for r in rows
        k = key(r)
        order = parse(Int,r[6])
        # Same order preference as maps() in tagged.jl, taking the largest
        # available leading block if the full order failed the basis tests.
        order <= (k[2]>=.07 ? 96 : 48) || continue
        chosen[k] = max(order,get(chosen,k,0))
    end
    @assert Set(keys(chosen)) == union(Set((p,b,.0025) for (p,b) in GRID),
                                       Set((p,b,.005) for (p,b) in PROBES))
    selected = filter(r -> parse(Int,r[6]) == chosen[key(r)],rows)
    @assert all(r->all(isfinite,parse.(Float64,r[10:12])),selected)
    bycase = unique((key(r),r[7],r[8],r[9]) for r in selected)
    @assert length(bycase) == length(selected)
    file = joinpath(dirname(DEST),"projection_summary.csv")
    open(file,"w") do io
        println(io,"dt,map,n_tags,cases,max_abs_trace_error,max_rel_rate_error,max_rel_joint_error,p_at_max_joint,beta_at_max_joint,pattern_at_max_joint,order_at_max_joint")
        for dt in (.0025,.005), mode in ("N","P"), n in (4,6,9)
            group = filter(r->key(r)[3]==dt && r[7]==mode && parse(Int,r[9])==n,selected)
            @assert length(group) == (n==9 ? 9 : dt==.0025 ? 118 : 27)
            worst = argmax(r->parse(Float64,r[12]),group)
            errors = [maximum(parse(Float64,r[i]) for r in group) for i=10:12]
            println(io,join((dt,mode,n,length(group),errors...,worst[2],worst[3],worst[8],worst[6]),','))
        end
    end
    println("Checked ",length(chosen)," settings. Production-order summary in ",file)
end

function main()
    BLAS.set_num_threads(1)
    mkpath(dirname(DEST))
    jobs = [(p,b,30000) for (p,b) in union(PROBES,GRID)]
    append!(jobs,[(p,b,15000) for (p,b) in PROBES])
    open(DEST,"w") do io
        println(io,HEADER)
        for (i,(p,b,s)) in enumerate(jobs)
            sec = @elapsed check(io,p,b,s,(p,b) in PROBES)
            flush(io)
            @printf("%d/%d p=%.2f beta=%.2f dt=%.4g %.2fs\n",i,length(jobs),p,b,75/s,sec)
            flush(stdout)
        end
    end
    summarize()
end

if abspath(PROGRAM_FILE) == @__FILE__
    isempty(ARGS) ? main() : ARGS==["summary"] ? summarize() : error("Use no arguments or summary")
end
end
