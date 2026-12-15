# Invoked by runtests.jl --legacy. Run the original code in isolated modules.
# Only adjust parameter assignments in memory and skip the unused Plots import.
# The solver, trajectory, splitting, binning and averaging code run unchanged.
function legacy_source(overrides)
    source = replace(read(LEGACY, String), "using Plots" => "")
    for (name,value) in overrides
        pattern = Regex("(?m)^" * name * " = .*")
        count(pattern, source) == 1 || error("Expected one original assignment for $name")
        source = replace(source, pattern => "$name = $(repr(value))")
    end
    return source
end

module LegacyDefault
Base.include_string(@__MODULE__, Main.legacy_source(["const n_traj"=>8]), Main.LEGACY)
end

module LegacyBright
Base.include_string(@__MODULE__, Main.legacy_source((
    "const n_traj"=>16, "const N"=>2, "const α"=>sqrt(2.5),
    "const steps"=>1200, "const tot_t"=>12.0, "t_bin"=>3.0,
    "const BS_prob"=>[0.2,0.3,0.5], "τdd"=>0.15,
)), Main.LEGACY)
end

function check_legacy(old, cfg)
    model = prepare(cfg)
    @test cfg.steps == old.steps && cfg.trajectories == old.n_traj
    @test cfg.detector_dead_time == old.τdd && cfg.bin_width == old.t_bin
    @test cfg.splitter_probabilities == Tuple(old.BS_prob)
    # DynamicSS and the sparse steady-state solver have different tolerances.
    @test model.rho_ss ≈ old.ρt0 atol=1e-7
    @test model.reference.intensity ≈ real(old.out_power) rtol=2e-6
    @test model.reference.G2 ≈ old.true_G20 rtol=2e-6
    @test model.reference.G3 ≈ real(old.true_G30) rtol=2e-6
    # Isolate the single-step maps from the choice of steady-state solver.
    rho = model.rho_ss
    jump = model.expand * (model.jump * model.x0)
    no_jump = model.expand * (model.no_jump * model.x0)
    @test jump ≈ vec(old.L1(rho)) atol=1e-13
    @test no_jump ≈ vec(rho + old.Δt*old.L0(old.H_prime,rho)) atol=1e-13
    @test dot(model.flux,model.x0) ≈ real(tr(old.n_out*rho)) atol=1e-13
    for i in 1:cfg.trajectories
        sample = simulate_trajectory(model,i; records=true)
        @test sample.emission_record == old.emission_histories[i]
        @test sample.branch_record == old.branch_record[i]
        @test sample.branch_record_zero_dead_time == old.branch_record_zero_dead_time[i]
        @test sample.final_state ≈ old.final_state_list[i] atol=1e-7
        @test isequal(sample.configured_dead_time,old.G3_stats.per_trajectory_results[i])
        @test isequal(sample.zero_dead_time,old.G3_stats_zero_dead_time.per_trajectory_results[i])
    end
    stats = run_ensemble(model)
    @test isequal(stats.configured_dead_time,old.G3_stats)
    @test isequal(stats.zero_dead_time,old.G3_stats_zero_dead_time)
    # Rebuild the new statistic independently from the old script's moment arrays.
    function cumulants(s)
        i = s.per_trajectory_intensity
        return s.per_trajectory_G3 .- 3 .* s.per_trajectory_G2 .* i .+ 2 .* i.^3
    end
    samples = cumulants(old.G3_stats_zero_dead_time) .- cumulants(old.G3_stats)
    @test stats.bias.G3c.mean ≈ mean(samples) atol=1e-13
    @test stats.bias.G3c.sem ≈ std(samples)/sqrt(cfg.trajectories) atol=1e-13
    for (key,field) in ((:intensity,:per_trajectory_intensity),
                        (:G2,:per_trajectory_G2), (:G3,:per_trajectory_G3))
        diff = getproperty(old.G3_stats_zero_dead_time,field) .- getproperty(old.G3_stats,field)
        @test getproperty(stats.bias,key).mean == mean(diff)
        @test getproperty(stats.bias,key).sem == std(diff)/sqrt(cfg.trajectories)
    end
    return stats
end

@testset "Original script end to end" begin
    @testset "Original 4-atom parameters, 8 full-length trajectories" begin
        result = check_legacy(LegacyDefault,configuration(trajectories=8))
        @test result.bias.G3.mean == 0
    end
    @testset "Unequal splitter, finite dead time and multiple coincidences" begin
        result = check_legacy(LegacyBright,configuration(
            atom_count=2, trajectories=16, steps=1200, total_time=12.0,
            bin_width=3.0, alpha=sqrt(2.5), detector_dead_time=0.15,
            splitter_probabilities=(0.2,0.3,0.5)))
        @test result.bias.G3.mean > 0
        @test result.bias.G2.mean > 0
        @test result.bias.intensity.mean > 0
    end
end

# Compare one complete paired trajectory, including both sets of counts.
# Keep the original 2,000-trajectory seed offset, even for sparse indices.
function original_pair(cfg, i)
    old = LegacyDefault
    _, history = old.trajectory(old.ρt0, Xoshiro(cfg.seed + i))
    function sample(dead_time)
        rng = Xoshiro(cfg.seed + cfg.trajectories + i)
        record = old.BS_branch_selector(history,rng; detector_dead_time=dead_time)
        return old.three_photon_coincidence_counter(record,cfg.bin_width)
    end
    return (configured_dead_time=sample(cfg.detector_dead_time),zero_dead_time=sample(0.0))
end

@testset "Original 2,000-trajectory seed offset and warmed-up performance" begin
    cfg = configuration()
    model = prepare(cfg)
    @test isequal(original_pair(cfg,1),simulate_trajectory(model,1))
    times_old, times_new = Float64[], Float64[]
    bytes_old, bytes_new = Int[], Int[]
    for i in (2,1000,2000)
        before = @timed original_pair(cfg,i)
        after = @timed simulate_trajectory(model,i)
        @test isequal(before.value,after.value)
        push!(times_old,before.time)
        push!(times_new,after.time)
        push!(bytes_old,before.bytes)
        push!(bytes_new,after.bytes)
    end
    println("Median seconds per paired trajectory (original, optimized) = ",
            (median(times_old),median(times_new)))
    println("Median bytes allocated (original, optimized) = ",
            (median(bytes_old),median(bytes_new)))
    @test median(bytes_new) < median(bytes_old)
end
