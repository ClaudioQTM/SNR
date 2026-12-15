using Test
include("run_bsr.jl")
BLAS.set_num_threads(1)

@testset "Timestep, bins and routing" begin
    c2, c3 = config(2,2500,2), config(2,2500,3)
    dt = Sim.time_step(c2)
    @test dt == 75 / STEPS
    blocked = floor(Int, c2.detector_dead_time / dt)
    @test blocked*dt <= c2.detector_dead_time < (blocked+1)*dt
    @test divrem(c2.steps,round(Int,2/dt)) == (37,round(Int,1/dt))
    @test divrem(c3.steps,round(Int,3/dt)) == (25,0)
    m2, m3 = build_model(c2), build_model(c3)
    # Include a nonzero loss and a noncontiguous, late trajectory.
    for r in (1,3,2500)
        row = paired_widths(m2, c3, r)
        for (m,k) in ((m2,3),(m3,5))
            original = Sim.paired_trajectory_statistics(m,r)
            @test original.zero_dead_time.triple_weight == row[k]
            @test original.configured_dead_time.triple_weight == row[k+1]
            @test original.configured_dead_time.emitted_photons == row[2]
        end
    end
end

@testset "Statistics, including one or zero losses" begin
    data = [(1,8,2,2,3,3), (2,7,1,0,2,2)]
    x = summarize(data, (n=2,width=2,definition="fixed_bin",delta401=-0.4,delta801=-0.5))
    @test x.bias ≈ 27/(2*37*2^3)
    @test x.bsr ≈ 2x.bias
    @test x.se ≈ x.bsr
    @test x.lo == 0
    @test x.hi ≈ 2.96x.bsr
    @test x.affected == x.lost_triples == 1
    y = summarize(data, (n=2,width=3,definition="fixed_bin",delta401=0.4,delta801=0.5))
    @test y.bsr == y.se == y.affected == 0
    @test y.effective_time == 75 && x.effective_time == 74
    @test_throws AssertionError summarize(data, (n=2,width=2,definition="square",delta401=0.4,delta801=0.5))
end

@testset "Fixed-bin placement and normalization" begin
    m = 8
    # Analytical moments of the ordered delays u and v for three uniform times.
    u = [i/m for i in 0:m, k in 0:m]
    v = [k/m for i in 0:m, k in 0:m]
    @test bin_average(ones(Float32,m+1,m+1)) ≈ 1
    @test bin_average(u) ≈ 1/4
    @test bin_average(v) ≈ 1/2
    @test bin_average(v .- 0.5) ≈ 0 atol=1e-14
    unused = [i>k || k==m ? NaN : 1.0 for i in 0:m, k in 0:m]
    @test bin_average(unused) ≈ 1
    @test_throws ArgumentError bin_average(ones(4,4))
    @test_throws ArgumentError bin_average(ones(3,4))
    @test_throws ArgumentError bin_average(ones(1,1))
end

@testset "Fixed-bin quantum regression" begin
    model = build_model(config(2,2500,2))
    ops = qrt_operators(model)
    # Independent dense propagation and Gauss-Legendre integration.
    for (w, delta, ideal) in ((2,0.00208578902877107,0.133968111354639),
                              (3,0.00165882858289005,0.134634457890901))
        signal = fixed_bin_signal(model,ops,w)
        @test signal.definition == "fixed_bin"
        @test signal.delta801 ≈ delta rtol=5e-7
        @test signal.ideal801 ≈ ideal rtol=5e-7
        @test signal.ideal801 - signal.gaussian801 ≈ signal.delta801
        @test signal.relative_change < 2e-6
        @test abs(signal.delta801-delta) < abs(signal.delta401-delta)
    end
    @test gaussian_connected(1.0,zeros(3),zeros(3),1,2,3) == 0
    @test gaussian_connected(0.0,zeros(3),ones(3),1,2,3) == 2
end
