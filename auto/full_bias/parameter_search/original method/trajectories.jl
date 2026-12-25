module Trajectories

using LinearAlgebra, Printf, TOML
include("../../g3c_SNR_full_bias_optimized.jl")
using .FullBias
include("../pooled.jl")
import .Pooled

const OUT = normpath(joinpath(@__DIR__, "..", "heatmaps", "original method", "pooled"))
const ATOMS = (2,4,6)
const DT = 0.005
const STEPS = 15_000
const TAU = 0.15
const LIMITS = TOML.parsefile(joinpath(@__DIR__, "criteria.toml"))

# FullBias.route adds cfg.trajectories to the emission seed. Reserve a
# fixed range for each stream so extending an ensemble never reroutes it.
const STRIDE = 1 << 50
function base_seed(M, ip, ib)
    j = findfirst(==(M), ATOMS)
    !isnothing(j) && ip in 5:10:95 && ib in 1:10 || error("Off-grid setting: $((M,ip,ib))")
    id = (j-1)*100 + (ip-5)÷10*10 + ib-1
    return (1 << 61) + id*2STRIDE
end

function setup(M,ip,ib; seed=base_seed(M,ip,ib), offset=STRIDE)
    cfg(w) = configuration(atom_count=M, alpha=sqrt(ip/100), beta=ib/100,
        gamma_total=1., total_time=75., steps=STEPS, detector_dead_time=TAU,
        bin_width=Float64(w), splitter_probabilities=(1/3,1/3,1/3),
        trajectories=offset, seed=seed)
    configs = (cfg(2),cfg(3))
    model = prepare(configs[1])
    # Packing the real symmetric state is exact at resonance. No projection.
    @assert length(model.x0) == 2^M*(2^M+1)÷2
    @assert norm((model.no_jump*model.x0-model.x0)/DT+model.jump*model.x0) < 1e-9
    return (; model, configs)
end

function record(job,r)
    hits,_ = FullBias.propagate(job.model,r)
    # Both widths see the same emissions and detector assignments. Each
    # six-tuple keeps the zero and nonzero dead-time counts together.
    map(cfg -> Pooled.observe(first(FullBias.route(hits,cfg,r,false))),job.configs)
end

function batch(job,first,n; threads=Threads.nthreads())
    1 <= first <= first+n-1 <= job.model.config.trajectories || error("Bad trajectory range")
    parts = [(Pooled.Hist(),Pooled.Hist()) for _ in 1:min(n,threads)]
    Threads.@threads :static for j in eachindex(parts)
        for r in first+j-1:length(parts):first+n-1
            for (hist,key) in zip(parts[j],record(job,r))
                hist[key] = get(hist,key,0)+1
            end
        end
    end
    for pair in @view(parts[2:end]), i in 1:2
        Pooled.combine!(parts[1][i],pair[i])
    end
    parts[1]
end

function atomicwrite(f,path)
    open(f,path*".part","w")
    Base.Filesystem.rename(path*".part",path)
end

end
