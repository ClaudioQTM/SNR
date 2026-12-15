using Dates, LinearAlgebra, Printf, Random, SHA, SparseArrays, Statistics
include("g3c_SNR_auto.jl")
using .G3CSNROptimized
const Sim = G3CSNROptimized

const ROWS = ((2, 2500), (4, 2500), (6, 5000))
const STEPS = 24_975
const RUN_TAG = STEPS == 15_000 ? "dt005" : "steps$STEPS"
const OUT = joinpath(@__DIR__, "bsr_$RUN_TAG")
const HEADER = "trajectory,emissions,w2_ideal,w2_dead,w3_ideal,w3_dead"
const Sample = NTuple{6,Int}
config(n, count, width) = SimulationConfig(
    total_time=75.0, steps=STEPS, trajectories=count, beta=0.08,
    gamma_total=1.0, alpha=sqrt(0.8), atom_count=n, detector_dead_time=0.15,
    bin_width=Float64(width), splitter_probabilities=(1/3, 1/3, 1/3), seed=1234)
samplefile(n) = joinpath(OUT, "trajectories_N$n.csv")

function progress(msg)
    line = string(now(), "  ", msg)
    println(line)
    flush(stdout)
    open(joinpath(OUT, "run.log"), "a") do io
        println(io, line)
    end
end

function replace_file(write_body, path)
    tmp = path * ".part"
    open(write_body, tmp, "w")
    Base.Filesystem.rename(tmp, path)
end

function check_settings()
    # Both bin widths must contain an integer number of steps.
    for width in (2, 3)
        Sim.validate(config(first(ROWS)..., width))
    end
    mkpath(OUT)
    path = joinpath(OUT, "settings.txt")
    simulator = bytes2hex(sha256(read(joinpath(@__DIR__, "g3c_SNR_auto.jl"))))
    spec = "Julia $VERSION\nsimulator SHA256 $simulator\n$HEADER\n" *
        join((repr(config(n, r, w)) for (n, r) in ROWS for w in (2, 3)), "\n") * "\n"
    if isfile(path)
        read(path, String) == spec || error("Settings differ from saved run. Use a separate output folder.")
    else
        any(isfile(samplefile(n)) for (n, _) in ROWS) && error("Missing checkpoint settings")
        write(path, spec)
    end
end

function samples(n, total)
    rows = Sample[]
    isfile(samplefile(n)) || return rows
    open(samplefile(n)) do io
        readline(io) == HEADER || error("Unknown checkpoint format for N=$n")
        for line in eachline(io)
            row = Tuple(parse.(Int, split(line, ',')))::Sample
            row[1] == length(rows)+1 <= total || error("Unexpected trajectory index")
            row[2] >= 0 && row[3] >= row[4] >= 0 && row[5] >= row[6] >= 0 ||
                error("Invalid count in checkpoint")
            push!(rows, row)
        end
    end
    return rows
end

function checkpoint(n, rows)
    replace_file(samplefile(n)) do io
        println(io, HEADER)
        for row in rows
            println(io, join(row, ','))
        end
    end
end

# The simulator already bins width 2. Recover all ideal routes for width 3
# from the same splitter stream, including photons missed during dead time.
function paired_widths(model, cfg3, r)
    c = model.config
    rec = Sim.simulate_trajectory(model, r, c.trajectories, Val(true), Val(true))
    rng = Xoshiro(c.seed + c.trajectories + r)
    binsteps = round(Int, cfg3.bin_width / Sim.time_step(cfg3))
    ideal = zeros(Int, div(c.steps, binsteps), 3)
    dead = zero(ideal)
    for step in findall(rec.emission_record)
        branch = Sim.select_branch(rng, c.splitter_probabilities)
        b = div(step-1, binsteps)+1
        ideal[b,branch] += 1
        if !iszero(rec.branch_record[step])
            @assert rec.branch_record[step] == branch
            dead[b,branch] += 1
        end
    end
    photons = rec.stats.emitted_photons
    @assert sum(ideal) == photons
    z3 = Sim.make_trajectory_stats(ideal, photons, cfg3)
    d3 = Sim.make_trajectory_stats(dead, photons, cfg3)
    @assert rec.stats.number_of_bins == 37 && rec.stats.discarded_steps == round(Int, 1 / Sim.time_step(c))
    @assert d3.number_of_bins == 25 && d3.discarded_steps == 0
    z2, d2 = rec.zero_dead_time_stats.triple_weight, rec.stats.triple_weight
    @assert z2 >= d2 && z3.triple_weight >= d3.triple_weight
    return (r, photons, z2, d2, z3.triple_weight, d3.triple_weight)
end

function verify_records(n, total, rows, m2, cfg3)
    m3 = build_model(cfg3)
    indices = [1]
    loss = findfirst(s -> s[3] > s[4] || s[5] > s[6], rows)
    !isnothing(loss) && loss != 1 && push!(indices, loss)
    for r in indices, (model,k) in ((m2,3), (m3,5))
        ref = Sim.paired_trajectory_statistics(model, r; ensemble_size=total)
        @assert ref.zero_dead_time.triple_weight == rows[r][k]
        @assert ref.configured_dead_time.triple_weight == rows[r][k+1]
        @assert ref.zero_dead_time.emitted_photons == rows[r][2]
    end
    progress("N=$n direct paired checks passed at both widths for indices $indices")
end

function run_row(n, total)
    rows = samples(n, total)
    start = length(rows)
    cfg3 = Sim.validate(config(n, total, 3))
    m2 = build_model(config(n, total, 2))
    progress("N=$n starting at $start/$total, flux=$(real(m2.output_power))")
    t0 = time()
    while length(rows) < total
        first = length(rows) + 1
        batch = first == start + 1 ? 8 : (n == 6 ? 32 : 200)
        last = min(total, first + batch - 1)
        resize!(rows, last)
        Threads.@threads :static for r in first:last
            rows[r] = paired_widths(m2, cfg3, r)
        end
        checkpoint(n, rows)
        elapsed = time() - t0
        eta = elapsed * (total - last) / (last - start)
        progress(@sprintf("N=%d %d/%d, elapsed %.1f s, row ETA %.1f s", n, last, total, elapsed, eta))
    end
    verify_records(n, total, rows, m2, cfg3)
    for k in (3,5)
        losses = [s[k] - s[k+1] for s in rows]
        progress("N=$n width=$(div(k+1,2)) affected=$(count(>(0), losses)), lost triples=$(sum(losses))")
    end
end

include("bsr_signal.jl")
include("bsr_report.jl")

function main(args)
    mode = isempty(args) ? "--all" : only(args)
    mode in ("--all", "--trajectories", "--theory", "--report") ||
        error("Use --all, --trajectories, --theory or --report")
    BLAS.set_num_threads(1)
    check_settings()
    progress("Julia $VERSION, $(Threads.nthreads()) threads, $mode")
    if mode in ("--all", "--trajectories")
        for (n, total) in ROWS
            run_row(n, total)
        end
        progress("All trajectory rows verified")
    end
    if mode == "--theory"
        calculate_signals()
    elseif mode != "--trajectories"
        report()
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS)
end
