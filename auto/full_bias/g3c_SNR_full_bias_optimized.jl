module FullBias

using LinearAlgebra, Printf, Random, SparseArrays, Statistics

# Reuse the cascaded master equation and steady-state solver without running
# the G3-only script's main program or modifying its saved-run dependencies.
include(joinpath(@__DIR__, "..", "g3c_SNR_auto.jl"))
const Sim = G3CSNROptimized
include(joinpath(@__DIR__, "..", "bsr_signal.jl"))

export configuration, prepare, simulate_trajectory, run_ensemble, connected_G3,
       three_photon_coincidence_counter, estimate_G3_ensemble

"""Parameters of SNR/g3c_SNR_full_bias.jl. Override individual keywords as needed."""
function configuration(; gamma_total=1.0, kwargs...)
    Sim.SimulationConfig(;
        total_time=75.0, steps=15_000, trajectories=2_000, beta=0.08,
        gamma_total, alpha=sqrt(0.08), atom_count=4, detector_dead_time=0.0,
        bin_width=2 / gamma_total, splitter_probabilities=(1/3, 1/3, 1/3),
        seed=1234, kwargs...,
    )
end

# As in ../connected_bsr.jl, rephase basis states by their excitation count.
# At resonance the transformed density matrix is real symmetric. E expands
# its upper triangle to vec(rho) in the original complex basis, R inverts E
# on this subspace. Check closure once before using the smaller sparse maps.
function reduced_maps(model)
    d = model.dimension
    phase = [(-im)^(model.config.atom_count - count_ones(i-1)) for i in 1:d]
    factors = vec(phase * phase')
    upper = [i + (j-1)*d for j in 1:d for i in 1:j]
    packed = [min(i,j) + (max(i,j)-1)*max(i,j)÷2 for i in 1:d, j in 1:d]
    E = sparse(1:d^2, vec(packed), ComplexF64.(factors))
    R = sparse(1:length(upper), upper, ComplexF64.(conj.(factors[upper])), length(upper), d^2)
    function reduce_map(A)
        AE = A * E
        B = R * AE
        iszero(imag(B)) && isapprox(AE, E * B; rtol=1e-13) ||
            error("Real symmetric subspace is not invariant")
        return dropzeros!(real(B))
    end
    x0 = real(R * vec(model.rho_ss))
    norm(E * x0 - vec(model.rho_ss)) < 1e-11 || error("Steady state is outside the real subspace")
    jump = reduce_map(model.jump_map)
    no_jump = reduce_map(model.no_jump_map)
    diagonal = diag(packed)
    flux = real(transpose(E) * model.flux_weights)
    return (; x0, jump, no_jump, diagonal, flux, expand=E)
end

"""Signed fixed-bin non-Gaussian signal S from the same steady state as the trajectories."""
function theoretical_signal(model)
    cfg = model.config
    (iszero(cfg.alpha) || iszero(cfg.beta)) && return 0.0
    operators = if cfg.atom_count == 1
        # The shared QRT builder sums over atom pairs, which is empty for one atom.
        L = (model.no_jump_map - I) / Sim.time_step(cfg) + model.jump_map
        a = cfg.alpha * I - im * sqrt(cfg.beta * cfg.gamma_total) * ComplexF64[0 0; 1 0]
        (L, model.jump_map, a)
    else
        qrt_operators(model)
    end
    return fixed_bin_signal(model, operators, cfg.bin_width).delta801
end

"""Build the propagation maps, equal-time moments and optional fixed-bin signal."""
function prepare(cfg=configuration(); compute_signal=false)
    # The shared Hamiltonian uses |alpha| and a_out uses alpha. Use the
    # same real, nonnegative drive phase in both parts of the calculation.
    isfinite(cfg.alpha) && cfg.alpha >= 0 ||
        throw(ArgumentError("alpha must be finite and nonnegative for this drive phase"))
    model = Sim.build_model(cfg)
    # tr(J^k rho_ss) = <(a_out†)^k a_out^k>, without building extra operators.
    after_two = model.jump_map * (model.jump_map * vec(model.rho_ss))
    reference = (
        intensity=real(model.output_power),
        G2=real(Sim.vector_trace(after_two, model.dimension)),
        G3=real(tr(model.third_order_intensity * model.rho_ss)),
    )
    signal = compute_signal ? theoretical_signal(model) : nothing
    return (; config=cfg, rho_ss=model.rho_ss, reference, signal, reduced_maps(model)...)
end

# Store event indices only. Dead time never changes the field evolution.
function propagate(model, index)
    cfg = model.config
    rng = Xoshiro(cfg.seed + index)
    dt = Sim.time_step(cfg)
    hits = Int[]
    x = copy(model.x0)
    y = similar(x)
    for step in 1:cfg.steps
        p = dt * dot(model.flux, x)
        0 <= p <= 1 || error("Invalid emission probability $p at step $step")
        # Match rand(rng, Bernoulli(p)) in the reference implementation.
        if rand(rng) <= p
            push!(hits, step)
            mul!(y, model.jump, x)
        else
            mul!(y, model.no_jump, x)
        end
        mass = sum(@view y[model.diagonal])
        isfinite(mass) && mass > 0 || error("Invalid state trace $mass at step $step")
        y ./= mass
        x, y = y, x
    end
    return hits, x
end

cross_pairs(a, b, c) = a*b + a*c + b*c
bin_steps(cfg) = round(Int, cfg.bin_width / Sim.time_step(cfg))

# Each column is a complete bin. Use all combinations of distinct arms,
# including multiplicities when one arm registers several photons.
function moments(counts, cfg, steps)
    dt = Sim.time_step(cfg)
    width_steps = bin_steps(cfg)
    bins = size(counts, 2)
    width = width_steps * dt
    exposure = bins * width_steps * dt
    tail = steps - bins * width_steps
    q = cfg.splitter_probabilities
    pairs = triples = coincidences = 0
    singles = (0, 0, 0)
    @inbounds for b in 1:bins
        n1, n2, n3 = counts[1,b], counts[2,b], counts[3,b]
        singles = singles .+ (n1, n2, n3)
        pairs += cross_pairs(n1, n2, n3)
        triples += n1*n2*n3
        coincidences += n1 > 0 && n2 > 0 && n3 > 0
    end
    rates = singles ./ exposure
    density = triples / (exposure * width^2)
    return (
        intensity_apparent=sum(singles) / exposure,
        G2_apparent=pairs / (exposure * width * cross_pairs(q...)),
        pair_weight=pairs,
        G3_apparent=density / prod(q),
        registered_G3_density=density,
        g3_registered=prod(rates) > 0 ? density / prod(rates) : NaN,
        triple_weight=triples, coincidence_bins=coincidences,
        coincidence_bin_fraction=coincidences / bins,
        singles=singles, registered_rates=rates,
        bin_steps=width_steps, bin_width=width, number_of_bins=bins,
        effective_time=exposure, discarded_steps=tail, discarded_time=tail*dt,
    )
end

"""Count a registered record of detector labels 0,1,2,3 using the configuration's dt."""
function three_photon_coincidence_counter(record::AbstractVector{<:Integer}, cfg)
    Sim.validate(cfg)
    w = bin_steps(cfg)
    bins = div(length(record), w)
    bins > 0 || throw(ArgumentError("record must contain at least one complete bin"))
    counts = zeros(Int, 3, bins)
    for k in 1:bins*w
        arm = record[k]
        iszero(arm) && continue
        1 <= arm <= 3 || throw(ArgumentError("Invalid detector label $arm at step $k"))
        counts[arm, cld(k,w)] += 1
    end
    return moments(counts, cfg, length(record))
end

# Draw an arm once per emission for both members of the pair. Detector
# recovery crosses bin boundaries and only registered clicks restart it.
function route(hits, cfg, index, capture)
    dt = Sim.time_step(cfg)
    rng = Xoshiro(cfg.seed + cfg.trajectories + index)
    w = bin_steps(cfg)
    bins = div(cfg.steps, w)
    ideal = zeros(Int, 3, bins)
    dead = zero(ideal)
    previous = zeros(Int, 3)
    ideal_record = capture ? zeros(UInt8, cfg.steps) : nothing
    dead_record = capture ? zeros(UInt8, cfg.steps) : nothing
    for step in hits
        arm = Sim.select_branch(rng, cfg.splitter_probabilities)
        ready = previous[arm] == 0 || (step - previous[arm])*dt > cfg.detector_dead_time
        ready && (previous[arm] = step)
        if capture
            ideal_record[step] = arm
            ready && (dead_record[step] = arm)
        end
        b = cld(step, w)
        b > bins && continue
        ideal[arm,b] += 1
        ready && (dead[arm,b] += 1)
    end
    stats = (configured_dead_time=moments(dead, cfg, cfg.steps),
             zero_dead_time=moments(ideal, cfg, cfg.steps))
    return stats, dead_record, ideal_record
end

"""Simulate a paired trajectory. Set records=true to also recover histories and final rho."""
function simulate_trajectory(model, index::Integer; records=false)
    1 <= index <= model.config.trajectories || throw(ArgumentError("Invalid trajectory index"))
    hits, x = propagate(model, index)
    stats, dead, ideal = route(hits, model.config, index, records)
    records || return stats
    return (; stats..., emission_record=.!iszero.(ideal), branch_record=dead,
            branch_record_zero_dead_time=ideal,
            final_state=reshape(model.expand * x, size(model.rho_ss)))
end

function ensemble_statistics(results, cfg)
    isempty(results) && throw(ArgumentError("Need at least one trajectory"))
    n = length(results)
    intensities = [r.intensity_apparent for r in results]
    G2 = [r.G2_apparent for r in results]
    G3 = [r.G3_apparent for r in results]
    g3 = [r.g3_registered for r in results if isfinite(r.g3_registered)]
    sd(x) = length(x) > 1 ? std(x) : NaN
    sI, s2, s3 = sd(intensities), sd(G2), sd(G3)
    total = sum(r.effective_time for r in results)
    width = first(results).bin_width
    q = cfg.splitter_probabilities
    return (
        pooled_intensity_apparent=sum(sum(r.singles) for r in results) / total,
        mean_intensity_apparent=mean(intensities), std_intensity_apparent=sI,
        sem_intensity_apparent=sI/sqrt(n), per_trajectory_intensity=intensities,
        pooled_G2_apparent=sum(r.pair_weight for r in results) / (total*width*cross_pairs(q...)),
        mean_G2_apparent=mean(G2), std_G2_apparent=s2,
        sem_G2_apparent=s2/sqrt(n), per_trajectory_G2=G2,
        pooled_G3_apparent=sum(r.triple_weight for r in results) / (total*width^2*prod(q)),
        mean_G3_apparent=mean(G3), std_G3_apparent=s3,
        sem_G3_apparent=s3/sqrt(n),
        mean_g3_registered=isempty(g3) ? NaN : mean(g3), std_g3_registered=sd(g3),
        per_trajectory_G3=G3,
        per_trajectory_results=results, total_effective_time=total,
    )
end

function estimate_G3_ensemble(records, cfg)
    return ensemble_statistics([three_photon_coincidence_counter(r, cfg) for r in records], cfg)
end

function paired_bias(ideal, dead)
    differences = ideal .- dead
    n = length(differences)
    return (mean=mean(differences), sem=n > 1 ? std(differences)/sqrt(n) : NaN)
end

"""Unnormalized connected third moment of one trajectory at one dead time."""
function connected_G3(r)
    intensity = r.intensity_apparent
    return r.G3_apparent - 3 * r.G2_apparent * intensity + 2 * intensity^3
end

"""Estimate Bias_tau_dd and its SEM from paired G3c values, zero minus configured."""
function run_ensemble(model; threaded=true)
    n = model.config.trajectories
    first_result = simulate_trajectory(model, 1)
    results = Vector{typeof(first_result)}(undef, n)
    results[1] = first_result
    if threaded && n > 1
        Threads.@threads for i in 2:n
            results[i] = simulate_trajectory(model, i)
        end
    else
        for i in 2:n
            results[i] = simulate_trajectory(model, i)
        end
    end
    dead = ensemble_statistics([r.configured_dead_time for r in results], model.config)
    ideal = ensemble_statistics([r.zero_dead_time for r in results], model.config)
    # Keep the G2-I covariance and cubic intensity fluctuations within each record.
    bias = (G3c=paired_bias(connected_G3.(ideal.per_trajectory_results),
                         connected_G3.(dead.per_trajectory_results)),
            intensity=paired_bias(ideal.per_trajectory_intensity, dead.per_trajectory_intensity),
            G2=paired_bias(ideal.per_trajectory_G2, dead.per_trajectory_G2),
            G3=paired_bias(ideal.per_trajectory_G3, dead.per_trajectory_G3))
    return (configured_dead_time=dead, zero_dead_time=ideal, bias=bias)
end

function print_moments(stats)
    for name in (:intensity, :G2, :G3)
        field(prefix) = getproperty(stats, Symbol(prefix, "_", name, "_apparent"))
        println("  $name   pooled = ", field(:pooled), "   mean = ", field(:mean),
                "   SD = ", field(:std), "   SEM = ", field(:sem))
    end
    println("  Mean registered g^(3) = ", stats.mean_g3_registered)
end

function connected_bsr(bias, signal)
    scale = abs(signal)
    iszero(scale) && return (mean=NaN, sem=NaN)
    return (mean=bias.G3c.mean / scale, sem=bias.G3c.sem / scale)
end

function main(cfg=configuration(); report_bsr=false)
    model = prepare(cfg; compute_signal=report_bsr)
    println("Threads = ", Threads.nthreads(), "   trajectories = ", cfg.trajectories)
    println("Steady-state equal-time references = ", model.reference)
    elapsed = @elapsed result = run_ensemble(model)
    bin = first(result.configured_dead_time.per_trajectory_results)
    println(bin.number_of_bins, " bins of width ", bin.bin_width,
            "   exposure = ", bin.effective_time, "   discarded time = ", bin.discarded_time)
    println("Configured detector dead time = ", cfg.detector_dead_time)
    print_moments(result.configured_dead_time)
    println("Zero-dead-time reference")
    print_moments(result.zero_dead_time)
    println("Bias_tau_dd (G3c at zero minus configured dead time) = ", result.bias.G3c)
    println("Individual moment biases   I = ", result.bias.intensity,
            "   G2 = ", result.bias.G2, "   G3 = ", result.bias.G3)
    println("Ensemble time (s) = ", elapsed)
    report_bsr || return result

    signal = model.signal
    bsr = connected_bsr(result.bias, signal)
    @printf("Fixed-bin signal S = %.10g\n", signal)
    if iszero(signal)
        println("Connected B.S.R. is undefined because S = 0.")
    else
        @printf("Connected B.S.R. = %.7g ± %.7g (paired S.E.)\n", bsr.mean, bsr.sem)
    end
    return (; result..., signal, bsr)
end

end # module FullBias

if abspath(PROGRAM_FILE) == @__FILE__
    FullBias.BLAS.set_num_threads(1)
    FullBias.main()
end
