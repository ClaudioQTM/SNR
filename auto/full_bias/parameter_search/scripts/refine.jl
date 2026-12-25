# Refine the best weak-drive region and the onset of the feasible region.
function refinements()
    rows=Tuple{Int,Float64,Float64}[]
    for m in (2,4), b in (.095,.0975,.099,.0999), i in (40:5:65...,225:5:300...)
        push!(rows,(m,i/1000,b))
    end
    return rows
end
if abspath(PROGRAM_FILE)==@__FILE__
    include("signals.jl")
    include("run.jl")
    function refinestudy()
        jobs=refinements()
        SearchSignals.main([string(v) for tup in jobs for v in tup])
        for (M,p,b) in jobs
            runpoint("pilot",M,p,b,4096)
        end
    end
    refinestudy()
end
