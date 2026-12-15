include("diagnostics.jl")
using Test

function check_centering(hits,r,cfg)
    stats,dead,ideal = FullBias.route(hits,cfg,r,true)
    w = cfg.bin_width
    b = stats.zero_dead_time.number_of_bins
    h = stats.zero_dead_time.bin_steps
    for (s,rec) in ((stats.zero_dead_time,ideal),(stats.configured_dead_time,dead))
        bins = reshape(view(rec,1:h*b),h,b)
        x = [3count(==(arm),bin)/w for arm in 1:3, bin in eachcol(bins)]
        @test mean(x) ≈ s.intensity_apparent
        @test mean(prod(x,dims=1)) ≈ s.G3_apparent
        @test mean(prod(x .- mean(x),dims=1)) ≈ connected_G3(s) atol=1e-13
    end
end

# Independent thinning check. Enumerate all subsets of a short record.
function check_thinning()
    cfg = settings()
    record = zeros(Int,cfg.steps)
    clicks = [1,2,3,4,2001,2002]
    record[clicks] .= [1,1,2,3,3,1]
    z = three_photon_coincidence_counter(record,cfg)
    e = 0.83
    avg = 0.
    for mask in 0:(2^length(clicks)-1)
        d = copy(record)
        for (k,t) in enumerate(clicks)
            iszero((mask>>(k-1))&1) && (d[t] = 0)
        end
        p = e^count_ones(mask)*(1-e)^(length(clicks)-count_ones(mask))
        avg += p*connected_G3(three_photon_coincidence_counter(d,cfg))
    end
    i, p, t = z.intensity_apparent,z.G2_apparent,z.G3_apparent
    totals = (record_terms(i,p,t)...,record_terms(e*i,e^2*p,e^3*t)...)
    estimate = contrasts(10 .* totals,10,z.effective_time).thinPlugin
    @test estimate ≈ connected_G3(z)-avg atol=1e-15
end

function bias_samples(data)
    i,p,t,j,q,u = eachrow(data)
    A = t .- u
    D = @. A - 3*(i*p-j*q) + 2*(i^3-j^3)
    return (raw=A,connected=D)
end

function timecheck(histories,cfg)
    finer = settings(steps=2cfg.steps,runs=cfg.trajectories,seed=cfg.seed)
    refined = additional_histories(finer)
    coarse = bias_samples(measurements(histories,cfg))
    fine = bias_samples(measurements(refined,finer))
    for name in (:raw,:connected)
        v = fine[name] ./ SIGNAL[2.]
        shift = v .- coarse[name] ./ SIGNAL[2.]
        println(name, " dt=0.0005 BSR and SE = ",(mean(v),std(v)/sqrt(length(v))),
                "   paired shift and SE = ",(mean(shift),std(shift)/sqrt(length(shift))))
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    @testset "Centered count identity and matched independent thinning" begin
        check_thinning()
        small = settings(runs=80,seed=3_000_000)
        for (r,h) in enumerate(additional_histories(small))
            check_centering(h,r,small)
        end
    end
    if "--refine" in ARGS
        cfg = settings(runs=200_000,seed=9_000_000)
        timecheck(additional_histories(cfg),cfg)
    end
end
