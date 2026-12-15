include("g3c_SNR_full_bias_optimized.jl")
using .FullBias

cfg = configuration(
    total_time = 75.0,
    steps = 75_000,
    trajectories = 5_000,
    beta = 0.08,
    gamma_total = 1.0,
    alpha = sqrt(0.1),
    atom_count = 4,
    detector_dead_time = 0.25,
    bin_width = 2.0,
)

result = FullBias.main(cfg; report_bsr=true);
