"""Check the eight-atom heat-map kernel against full-space, discrete sparse propagation.

Run with `julia -t1 projection8.jl`. Each string uses unrestricted evolution
between tagged emissions. Each row compares one prefix of that string. These
probes test the selected basis at particular settings, without bounding the
projection error on other histories or the B.S.R.
"""
module ProjectionAudit8

# Reuse the seven-atom audit's gap patterns and unrestricted sparse recursion.
include("paths.jl")
include("projection7.jl")
using .ProjectionAudit7: maps, checked_maps, kernel, density, prepare, sparse_start,
                         joint, DT, STRINGS, HEADER
using LinearAlgebra, Printf

const DEST = joinpath(MAP_RESULTS, "projection8.csv")
const PROBES = ((.05,.10), (.95,.10), (.05,.01), (.95,.01), (.45,.05),
                (.45,.10), (.05,.09), (.05,.08))

function probe(io,p,b; build=checked_maps)
    reduced,order = build(8,p,b,DT)
    K = kernel(reduced,DT)  # Includes the same trace and stationarity checks as production.
    residual = norm((reduced.no_jump + DT*reduced.jump)*reduced.x0 - reduced.x0)
    x,y = copy(reduced.x0),similar(reduced.x0)
    full = prepare(reduced.config)
    A = full.no_jump + DT*full.jump
    x0 = sparse_start(full,order)
    peak = peak4 = 0.
    for (label,gaps) in STRINGS
        t = cumsum([1; round.(Int,gaps./DT) .+ 1])
        refs = joint(full,A,x0,t)
        originals = x0 === full.x0 ? refs : joint(full,A,full.x0,t)
        for (n,ref) in enumerate(refs)
            val = density(K,t,n,x,y)
            @assert ref > 0 && isfinite(ref) && isfinite(val)
            err = abs(val/ref - 1)
            peak = max(peak,err)
            n <= 4 && (peak4 = max(peak4,err))
            orig = originals[n]
            println(io,join((8,p,b,DT,order,"P",label,n,ref,val,err,orig,abs(ref/orig-1),residual),','))
        end
        flush(io)
    end
    @printf("p=%.2f beta=%.2f order=%d residual=%.4g peak through 4 tags=%.4g all=%.4g ",p,b,order,residual,peak4,peak)
end

function main()
    BLAS.set_num_threads(1)
    mkpath(dirname(DEST))
    # Keep the failed burst check separate from the refined production basis.
    open(joinpath(dirname(DEST),"projection8_initial.csv"),"w") do io
        println(io,HEADER,",stationarity_residual")
        probe(io,.05,.08; build=maps)
        println()
    end
    open(DEST,"w") do io
        println(io,HEADER,",stationarity_residual")
        for (p,b) in PROBES
            seconds = @elapsed probe(io,p,b)
            @printf("%.2fs\n",seconds)
            flush(stdout)
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
end
