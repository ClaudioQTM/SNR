"""Compare the estimated eight-atom bias under two projection orders.

Run `julia -t1 sensitivity8.jl`. The two kernels see identical random draws,
independent of the heat-map blocks. The alternative always uses the polished
steady state and order 192, including where the production state was unrefined.
The comparison measures the change on these draws, not an absolute error bound.
"""
module SensitivityAudit8

include("paths.jl")
include("projection7.jl")
using .ProjectionAudit7: checked_maps, kernel, prepare, sparse_start, DT,
                         Reduced, Buffers, settings, sample
using Random, Statistics, LinearAlgebra, SHA

const DEST = joinpath(MAP_RESULTS, "sensitivity8.csv")
const PROBES = ((.05,.10), (.05,.09), (.05,.07), (.05,.08))
const ORDER = 192

function compare_basis(io,p,b; n=16_384)
    production,order = checked_maps(8,p,b,DT)
    full = prepare(production.config)
    # The order-160 branch of the sparse audit reproduces the full-space
    # steady-state refinement used by checked_maps before projection.
    x0 = sparse_start(full,160)
    alt = Reduced.project((;full...,x0); rank=448,order=ORDER)
    K,H = kernel(production,DT),kernel(alt,DT)
    seed = parse(UInt64,bytes2hex(sha256("basis:8:$p:$b"))[1:15],base=16)
    for w in 2:3
        A,B = Buffers(K),Buffers(H)
        c,d = settings(K,w,DT),settings(H,w,DT)
        r,s = Xoshiro(seed),Xoshiro(seed)
        x = [sum(sample(r,K,A,c)) for _ in 1:n]
        y = [sum(sample(s,H,B,d)) for _ in 1:n]
        delta = x-y
        @assert r == s && all(isfinite,delta)
        row = (8,p,b,w,DT,order,448,ORDER,n,seed,mean(x),mean(y),mean(delta),
               std(delta)/sqrt(n),abs(mean(delta)/mean(x)))
        println(io,join(row,','))
        println(join(row,','))
        flush(io)
        flush(stdout)
    end
end

function main()
    BLAS.set_num_threads(1)
    mkpath(dirname(DEST))
    open(DEST,"w") do io
        println(io,"M,p,beta,w,dt,order,alt_rank,alt_order,n,seed,production,alternative,shift,se_shift,abs_relative_shift")
        for (p,b) in PROBES
            compare_basis(io,p,b)
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
end
