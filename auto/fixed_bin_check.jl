# Check the two regenerated reports against the independent fixed-bin
# calculation saved before the switch. No trajectory simulation is needed.
using Test

function read_rows(folder, name)
    lines = readlines(joinpath(@__DIR__, folder, name))
    header = Symbol.(split(first(lines), ','))
    return [NamedTuple{Tuple(header)}(Tuple(split(line, ','))) for line in lines[2:end]]
end

function fixed_bin_check()
    original = read_rows(joinpath("legacy_forward","bsr_steps24975"), "fixed_bin_signals.csv")
    @test length(original) == 6
    for folder in ("bsr_dt005", "bsr_steps24975")
        @testset "$folder fixed-bin report" begin
            signals = read_rows(folder, "signals.csv")
            report = read_rows(folder, "comparison.csv")
            previous = read_rows(joinpath("legacy_forward",folder), "comparison.csv")
            @test length(signals) == length(report) == length(previous) == length(original)
            for (s,r,p,ref) in zip(signals,report,previous,original)
                @test (s.n,s.width) == (r.n,r.width) == (p.n,p.width) == (ref.n,ref.width)
                @test s.definition == r.definition == "fixed_bin"
                @test s.delta801 == r.delta801
                @test s.delta401 == r.delta401
                @test (r.bias,r.bias_se,r.lost_triples,r.affected) == (p.bias,p.bias_se,p.lost_triples,p.affected)
                delta = parse(Float64, s.delta801)
                @test parse(Float64, s.delta401) ≈ parse(Float64, ref.fixed401) rtol=1e-10
                @test delta ≈ parse(Float64, ref.fixed801) rtol=1e-10
                @test parse(Float64, s.ideal801) ≈ parse(Float64, ref.ideal_fixed801) rtol=1e-10
                @test delta ≈ parse(Float64,s.ideal801)-parse(Float64,s.gaussian801)
                @test parse(Float64, r.bsr) ≈ parse(Float64, p.bias)/abs(delta)
                @test parse(Float64, r.se) ≈ parse(Float64, p.bias_se)/abs(delta)
            end
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    fixed_bin_check()
end
