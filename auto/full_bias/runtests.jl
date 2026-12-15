using Test, LinearAlgebra, Random, Statistics
include("g3c_SNR_full_bias_optimized.jl")
using .FullBias
BLAS.set_num_threads(1)

const LEGACY = normpath(joinpath(@__DIR__, "..", "..", "g3c_SNR_full_bias.jl"))

# Load the original estimators verbatim without running the old top-level
# simulation or importing its external packages. Fail if the markers change.
module LegacyCounters
using Statistics
const Δt = 0.005
const BS_prob = [1/3, 1/3, 1/3]
let source = read(Main.LEGACY, String)
    start = first(findfirst("cross_pair_sum(x, y, z) =", source))
    stop = first(findfirst("G3_stats = estimate_G3_ensemble(", source))
    Base.include_string(@__MODULE__, source[start:prevind(source, stop)], Main.LEGACY)
end
end

@testset "Complete bins, multiplicities, g3 and tails" begin
    cfg = configuration(steps=19, total_time=4.75)
    rec = [1,2,1,3,0,0,0,0, 2,2,3,0,0,0,0,0, 1,2,3]
    m = three_photon_coincidence_counter(rec, cfg)
    @test m.singles == (2,3,2)
    @test m.pair_weight == 7 && m.triple_weight == 2 && m.coincidence_bins == 1
    @test m.effective_time == 4 && m.discarded_time == 0.75
    @test m.intensity_apparent == 7/4
    @test m.G2_apparent ≈ 21/8
    @test m.G3_apparent ≈ 27/8
    @test m.g3_registered ≈ 2/3
    @test_throws ArgumentError three_photon_coincidence_counter([4; rec], cfg)
    @test_throws ArgumentError three_photon_coincidence_counter(rec[1:7], cfg)
    @test_throws ArgumentError estimate_G3_ensemble([], cfg)
    @test_throws ArgumentError prepare(configuration(bin_width=0.012))
    @test_throws ArgumentError prepare(configuration(splitter_probabilities=(0.5,0.4,0.3)))
    @test_throws ArgumentError prepare(configuration(detector_dead_time=-0.1))
    for alpha in (-sqrt(0.08), Inf, NaN)
        @test_throws ArgumentError prepare(configuration(; alpha))
    end
end

@testset "Original counting and ensemble functions on identical records" begin
    rng = Xoshiro(1234)
    for q in ((1/3,1/3,1/3), (0.2,0.3,0.5)), width in (1.5,2.0,3.0)
        LegacyCounters.BS_prob .= q
        cfg = configuration(bin_width=width, splitter_probabilities=q)
        w = round(Int, width / LegacyCounters.Δt)
        for records in (
            [zeros(Int,w)],
            [ones(Int,w), fill(2,2w), fill(3,w+1)],
            [rand(rng,0:3, k*w + rand(rng,0:w-1)) for k in 1:8],
            [rand(rng,[0,0,0,0,1,2,3],15000) for _ in 1:3],
        )
            old = LegacyCounters.estimate_G3_ensemble(records, width)
            new = estimate_G3_ensemble(records, cfg)
            # Includes NaN fields, every trajectory, pooled moments, SD and SEM.
            @test isequal(new, old)
        end
    end
end

@testset "Strict, non-extending dead time across a bin boundary" begin
    cfg = configuration(steps=900, total_time=4.5, detector_dead_time=0.15,
                        splitter_probabilities=(1-2e-8,1e-8,1e-8))
    hits = [399,400,429,430,801]
    stats, dead, ideal = FullBias.route(hits, cfg, 1, true)
    @test findall(!iszero, ideal) == hits
    @test all(==(1), ideal[hits])
    @test findall(!iszero, dead) == [399,430,801]
    @test stats.zero_dead_time.singles == (4,0,0)
    @test stats.configured_dead_time.singles == (2,0,0)
end

@testset "Reduced propagation vs complex sparse propagation" begin
    Sim = FullBias.Sim
    for n in (1,2,4,6)
        cfg = configuration(atom_count=n, trajectories=3, steps=400, total_time=2.0,
                            detector_dead_time=0.15, alpha=sqrt(0.8))
        model = prepare(cfg)
        full = Sim.build_model(cfg)
        @test tr(model.rho_ss) ≈ 1
        @test ishermitian(model.rho_ss)
        # Averaging the jump and no-jump branches must preserve the steady state.
        drift = (model.no_jump * model.x0 - model.x0) / Sim.time_step(cfg)
        @test norm(drift + model.jump * model.x0) < 1e-10
        for i in (1,3)
            ref = Sim.simulate_trajectory(full,i,cfg.trajectories,Val(true),Val(true))
            fast = simulate_trajectory(model,i; records=true)
            @test fast.emission_record == ref.emission_record
            @test fast.branch_record == ref.branch_record
            @test fast.final_state ≈ ref.final_state atol=1e-11
            @test fast.configured_dead_time.G3_apparent == ref.stats.G3_apparent
            @test fast.zero_dead_time.G3_apparent == ref.zero_dead_time_stats.G3_apparent
        end
    end
end

@testset "Form nonlinear products within a trajectory before averaging" begin
    sample(i, p, t) = (intensity_apparent=i, G2_apparent=p, G3_apparent=t)
    ideal = [sample(2.,3.,5.), sample(1.,1.,2.)]
    dead = [sample(1.,1.,0.), sample(1.,1.,2.)]
    @test connected_G3.(ideal) == [3,1]
    @test connected_G3.(dead) == [-1,1]
    bias = FullBias.paired_bias(connected_G3.(ideal),connected_G3.(dead))
    @test bias.mean == 2
    @test bias.sem ≈ 2
    @test connected_G3(sample(0.,0.,0.)) == 0
end

@testset "Paired losses, deterministic threading, vacuum and single trajectory" begin
    for tau in (0.0,0.15)
        cfg = configuration(atom_count=2, trajectories=16, steps=1200, total_time=12.0,
                            bin_width=3.0, detector_dead_time=tau, alpha=sqrt(2.5),
                            splitter_probabilities=(0.2,0.3,0.5))
        model = prepare(cfg)
        result = run_ensemble(model)
        @test isequal(result, run_ensemble(model; threaded=false))
        actual, ideal = result.configured_dead_time, result.zero_dead_time
        @test ideal.mean_G3_apparent > 0
        @test isequal(actual,ideal) == iszero(tau)
        # Reconstruct the signed differences term by term from the original arrays.
        i0, iτ = ideal.per_trajectory_intensity, actual.per_trajectory_intensity
        samples = (ideal.per_trajectory_G3 .- actual.per_trajectory_G3) .-
                  3 .* (ideal.per_trajectory_G2 .* i0 .- actual.per_trajectory_G2 .* iτ) .+
                  2 .* (i0.^3 .- iτ.^3)
        @test result.bias.G3c.mean ≈ mean(samples) atol=1e-13
        @test result.bias.G3c.sem ≈ std(samples)/sqrt(cfg.trajectories) atol=1e-13
        @test (result.bias.G3c.mean == result.bias.G3c.sem == 0) == iszero(tau)
        for (name,field) in ((:intensity,:per_trajectory_intensity),
                             (:G2,:per_trajectory_G2), (:G3,:per_trajectory_G3))
            diff = getproperty(ideal,field) .- getproperty(actual,field)
            bias = getproperty(result.bias,name)
            @test all(>=(0), diff)
            @test bias.mean == mean(diff)
            @test bias.sem == std(diff)/sqrt(cfg.trajectories)
            @test (bias.mean > 0) == (tau > 0)
        end
    end
    vacuum = prepare(configuration(atom_count=2, alpha=0.0, trajectories=1))
    result = run_ensemble(vacuum)
    @test iszero(result.configured_dead_time.pooled_intensity_apparent)
    @test isnan(result.bias.G2.sem) && isnan(result.configured_dead_time.sem_G3_apparent)
    @test result.bias.G3c.mean == 0
    @test isnan(result.bias.G3c.sem)
    @test isnan(result.configured_dead_time.mean_g3_registered)
    @test_throws ArgumentError simulate_trajectory(vacuum,0)
end

@testset "Connected B.S.R. uses the configured fixed-bin signal and paired error" begin
    bias = (G3c=(mean=-0.25, sem=0.125), G3=(mean=1.0, sem=0.25))
    @test FullBias.connected_bsr(bias, -0.5) == (mean=-0.5, sem=0.25)
    @test all(isnan, FullBias.connected_bsr(bias, 0.0))

    for (atoms, power, width, expected) in ((4, 0.1, 2.0, -3.512483445e-7),
                                            (2, 0.8, 3.0, 0.001658828111))
        cfg = configuration(atom_count=atoms, alpha=sqrt(power), bin_width=width,
                            total_time=12., steps=2400, trajectories=32, detector_dead_time=0.25)
        result = redirect_stdout(devnull) do
            FullBias.main(cfg; report_bsr=true)
        end
        @test result.signal ≈ expected rtol=1e-7
        @test result.bsr.mean ≈ result.bias.G3c.mean / abs(result.signal)
        @test result.bsr.sem ≈ result.bias.G3c.sem / abs(result.signal)
    end
    @test isfinite(prepare(configuration(atom_count=1); compute_signal=true).signal)
    @test iszero(prepare(configuration(alpha=0.0); compute_signal=true).signal)
end

if "--legacy" in ARGS
    include("test_legacy.jl")
end

if "--archive" in ARGS
    @testset "Saved nonzero-dead-time runs at both bin widths" begin
        read_counts(dir,file) = [parse.(Int,split(row,','))
                                 for row in readlines(joinpath(@__DIR__,"..",dir,file))[2:end]]
        for n in (2,4)
            rows = read_counts("bsr_dt005","trajectories_N$n.csv")
            @test length(rows) == 2500
            for w in (2,3)
                cfg = configuration(atom_count=n, steps=15_000, trajectories=2500,
                                    bin_width=w, detector_dead_time=0.15, alpha=sqrt(0.8))
                result = run_ensemble(prepare(cfg))
                for (stats,offset) in ((result.zero_dead_time,0),(result.configured_dead_time,1))
                    triples = [m.triple_weight for m in stats.per_trajectory_results]
                    @test triples == [row[2w-1+offset] for row in rows]
                end
            end
        end
        rows = read_counts("bsr_steps24975","connected_counts_N6.csv")
        @test length(rows) == 5000
        for w in (2,3)
            cfg = configuration(atom_count=6, steps=24_975, trajectories=5000,
                                bin_width=w, detector_dead_time=0.15, alpha=sqrt(0.8))
            model = prepare(cfg)
            # Include saved losses in either width and both ends of the seed range.
            for i in (1,67,459,763,5000)
                sample = simulate_trajectory(model,i)
                for (stats,offset) in ((sample.zero_dead_time,0),(sample.configured_dead_time,3))
                    start = 2 + 6*(w-2) + offset
                    @test [sum(stats.singles),stats.pair_weight,stats.triple_weight] ==
                          rows[i][start:start+2]
                end
            end
        end
    end
end
