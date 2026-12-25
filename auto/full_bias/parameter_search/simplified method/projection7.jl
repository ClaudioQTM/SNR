"""Compare the actual seven-atom heat-map kernel to the unreduced sparse
unconditional propagation at representative fine-step settings. Run with
`julia -t1 projection7.jl`. Each row checks the indicated prefix of a string.
The largest sampled discrepancy does not bound the error for all strings.
"""
module ProjectionAudit7

include("paths.jl")
include("historical_maps.jl")
const DT = .0025
const DEST = joinpath(MAP_RESULTS, "projection7.csv")
const PROBES = ((.05,.10),(.45,.05),(.95,.10),(.05,.01),(.95,.01),(.45,.10),(.05,.08),(.05,.09))
# Each gap is a number of unrestricted time steps *between* two tagged
# emissions, expressed here in units of 1/Gamma before conversion.
const STRINGS = (("short",[.15,.145,2.375,.15,.05]),
                 ("ordinary",fill(2.5,5)),
                 ("burst",[.1,.125,.125,.005,2.,2.5,5.5,11.5]))
const HEADER = "M,p,beta,dt,order,map,pattern,n_tags,full_joint,kernel_joint,rel_joint_error,original_joint,rel_state_change"

# The order-160 fallback in checked_maps.jl polishes the steady state.
# Apply the same correction to the sparse reference. Record the original
# values separately to distinguish initial-state error from projection.
function sparse_start(full,order)
    order == 160 || return full.x0
    L = (full.no_jump-I)/DT + full.jump
    x = copy(full.x0)
    for _ in 1:500
        x .+= .1 .* (L*x)
    end
    x ./= sum(x[full.diagonal])
    @assert norm(x-full.x0)<1e-10 && norm(L*x)<norm(L*full.x0)
    x
end

function joint(full,A,state0,t)
    state,tmp = copy(state0),similar(state0)
    last = 0
    vals = Float64[]
    for step in t
        for _ in last+1:step-1
            mul!(tmp,A,state)
            state,tmp = tmp,state
        end
        mul!(tmp,full.jump,state)
        state,tmp = tmp,state
        last = step
        push!(vals,sum(view(state,full.diagonal)))
    end
    vals
end

function probe(io,p,b)
    reduced,order = checked_maps(7,p,b,DT)
    K = kernel(reduced,DT)
    x,y = copy(reduced.x0),similar(reduced.x0)
    full = prepare(reduced.config)
    A = full.no_jump + DT*full.jump
    x0 = sparse_start(full,order)
    peak = 0.
    for (label,gaps) in STRINGS
        # Start at stationarity, then apply J explicitly at each marked step.
        # The final trace gives the joint density, including all unmarked jumps.
        t = cumsum([1; round.(Int,gaps./DT) .+ 1])
        refs = joint(full,A,x0,t)
        originals = x0 === full.x0 ? refs : joint(full,A,full.x0,t)
        for (n,ref) in enumerate(refs)
            val = density(K,t,n,x,y)
            @assert ref > 0 && isfinite(ref) && isfinite(val)
            err = abs(val/ref - 1)
            peak = max(peak,err)
            orig = originals[n]
            println(io,join((7,p,b,DT,order,"P",label,n,ref,val,err,orig,abs(ref/orig-1)),','))
        end
    end
    @printf("p=%.2f beta=%.2f order=%d max rel joint error %.4g ",p,b,order,peak)
end

function main()
    BLAS.set_num_threads(1)
    mkpath(dirname(DEST))
    open(DEST,"w") do io
        println(io,HEADER)
        for (p,b) in PROBES
            seconds = @elapsed probe(io,p,b)
            flush(io)
            @printf("%.2fs\n",seconds)
            flush(stdout)
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
end
