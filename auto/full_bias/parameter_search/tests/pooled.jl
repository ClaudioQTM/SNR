# Run from parameter_search with julia --startup-file=no tests/pooled.jl
using Test, Statistics
include("../pooled.jl")

# Independent reference. Average the three raw densities from selected
# trajectories, including any multiplicities, before forming the cumulant.
function connected(rows, offset, T, w)
    nb = T ÷ w
    singles, pairs, triples = (mean(row[offset+j] for row in rows) for j in 1:3)
    intensity = singles/(nb*w)
    pair = pairs/(nb*w^2*(3/9))
    triple = triples/(nb*w^3*(1/27))
    triple - 3pair*intensity + 2intensity^3
end

@testset "Exhaustive empirical bootstrap, two complete-bin exposures" begin
    rows = [(0,0,0,0,0,0), (3,3,1,3,3,1), (4,5,2,3,3,1), (4,5,2,3,3,1)]
    h = Pooled.Hist()
    for row in rows
        h[row] = get(h,row,0)+1
    end
    for (T,w) in ((75,2),(100,3))
        est = Pooled.summarize(h,T,w;B=100_000)
        c0(x) = connected(x,0,T,w)
        cd(x) = connected(x,3,T,w)
        @test est.ideal ≈ c0(rows)
        @test est.dead ≈ cd(rows)
        @test est.bias ≈ c0(rows)-cd(rows)
        @test est.bias ≈ est.triple + est.pair + est.cube
        @test !isapprox(est.bias,mean(c0([x])-cd([x]) for x in rows))
        all_samples = collect(Iterators.product(rows,rows,rows,rows))
        @test length(all_samples) == 256
        zero_c, dead_c = c0.(all_samples), cd.(all_samples)
        @test est.ideal_se ≈ std(zero_c;corrected=false) rtol=.015
        @test est.dead_se ≈ std(dead_c;corrected=false) rtol=.015
        @test est.bias_se ≈ std(zero_c.-dead_c;corrected=false) rtol=.015
    end
end

@testset "Pairing, reproducibility and histogram integrity" begin
    a,b = (1,0,0,1,0,0), (3,3,1,3,3,1)
    h = Pooled.Hist(a=>7,b=>3)
    v = Pooled.summarize(h,75,2)
    @test v.bias_se == v.bias == 0.0
    @test v.ideal_se == v.dead_se > 0
    @test v == Pooled.summarize(Pooled.combine!(Pooled.Hist(b=>3),Pooled.Hist(a=>7)),75,2)
    @test !isfinite(v.rel) && !isfinite(v.influence)
    @test isnan(Pooled.summarize(Pooled.Hist(a=>1),75,2).dead_se)
    @test_throws ArgumentError Pooled.summarize(h,75,2;B=1)
    mktempdir() do dir
        path = joinpath(dir,"chunk.csv")
        digest = Pooled.savehist(path,h)
        @test Pooled.loadhist(path,digest) == h
        open(io -> println(io,"0,0,0,0,0,0,10"),path,"a")
        @test_throws ErrorException Pooled.loadhist(path,digest)
    end
end
