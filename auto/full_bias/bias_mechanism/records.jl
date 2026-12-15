# Analysis only. Reuse the production propagation, routing and moment estimators.
using LinearAlgebra, Random, Statistics, Printf
include(joinpath(@__DIR__, "..", "g3c_SNR_full_bias_optimized.jl"))
using .FullBias
BLAS.set_num_threads(1)

# Freeze the 4-atom settings of run_simulation.jl on 2026-12-15.
settings(; width=2., tau=0.15, runs=5000, seed=1234, steps=75000) =
    configuration(atom_count=4, alpha=sqrt(0.8), beta=0.08, gamma_total=1.,
                  total_time=75., steps=steps, trajectories=runs, bin_width=width,
                  detector_dead_time=tau, seed=seed, splitter_probabilities=(1/3,1/3,1/3))

function original_histories()
    cfg = settings()
    m = prepare(cfg)
    histories = Vector{Vector{Int}}(undef,cfg.trajectories)
    Threads.@threads for r in eachindex(histories)
        histories[r] = first(FullBias.propagate(m,r))
    end
    histories
end

# Additional independent simulation using exactly the same discrete no-click
# map A. The survival probability to step k telescopes to tr(A^k rho).
# This sampler consumes one uniform per waiting time, changing the random
# streams relative to the per-step production method.
function survival_table(m)
    cfg = m.config
    A = m.no_jump
    n = length(m.x0)
    Q = Matrix{Float64}(undef,n,cfg.steps+1)
    trace_row = zeros(n)
    trace_row[m.diagonal] .= 1
    @assert norm(trace_row - A'*trace_row - FullBias.Sim.time_step(cfg)*m.flux,Inf) < 1e-13
    Q[:,1] = trace_row
    for k in 1:cfg.steps
        mul!(view(Q,:,k+1),transpose(A),view(Q,:,k))
    end
    powers = [Matrix(A)]
    while 2^length(powers) <= cfg.steps
        push!(powers, last(powers)^2)
    end
    (;Q,powers)
end

function waiting_times(m,table,r)
    rng = Xoshiro(m.config.seed+r)
    x = copy(m.x0)
    y = similar(x)
    events = Int[]
    left = m.config.steps
    while left > 0
        u = rand(rng)
        # Find the first step with survival below u.
        u <= dot(x,view(table.Q,:,left+1)) && break
        lo,hi = 0,left
        while hi-lo > 1
            mid = (lo+hi)÷2
            if dot(x,view(table.Q,:,mid+1)) < u
                hi = mid
            else
                lo = mid
            end
        end
        # Propagate exactly lo no-click steps, then one jump.
        k = lo
        while k > 0
            mul!(y,table.powers[trailing_zeros(k)+1],x)
            x,y = y,x
            k &= k-1
        end
        mul!(y,m.jump,x)
        mass = sum(view(y,m.diagonal))
        @assert mass > 0
        y ./= mass
        x,y = y,x
        left -= hi
        push!(events,m.config.steps-left)
    end
    events
end

# Independent slow check of the inverse-CDF sampler with the same uniforms.
function check_waiting(m,table,r)
    rng = Xoshiro(m.config.seed+r)
    x = copy(m.x0)
    y = similar(x)
    survival, u = 1., rand(rng)
    events = Int[]
    for step in 1:m.config.steps
        p = FullBias.Sim.time_step(m.config) * dot(m.flux,x)
        @assert 0 <= p <= 1
        survival *= 1-p
        if survival < u
            push!(events,step)
            mul!(y,m.jump,x)
            survival, u = 1., rand(rng)
        else
            mul!(y,m.no_jump,x)
        end
        y ./= sum(view(y,m.diagonal))
        x,y = y,x
    end
    @assert events == waiting_times(m,table,r)
end

function additional_histories(cfg)
    m = prepare(cfg)
    tab = survival_table(m)
    for r in 1:8
        check_waiting(m,tab,r)
    end
    histories = Vector{Vector{Int}}(undef,cfg.trajectories)
    Threads.@threads for r in eachindex(histories)
        histories[r] = waiting_times(m,tab,r)
    end
    histories
end

# Rows are the two paired triples (I,P,T), P=G2, T=G3.
function measurements(histories,cfg)
    @assert length(histories) == cfg.trajectories
    data = Matrix{Float64}(undef,6,length(histories))
    Threads.@threads for r in eachindex(histories)
        stats = first(FullBias.route(histories[r],cfg,r,false))
        for (j,s) in ((0,stats.zero_dead_time),(3,stats.configured_dead_time))
            data[j+1,r] = s.intensity_apparent
            data[j+2,r] = s.G2_apparent
            data[j+3,r] = s.G3_apparent
        end
    end
    data
end
