# Independent unweighted confirmation on the four manuscript chains.
include("run.jl")
function confirm(p)
    rows=readlines(joinpath(dirname(@__DIR__), "confirmations.csv"))
    @assert first(rows)=="stage,p,beta,R2,R4,R6,R7"
    selected=only(filter(s->parse(Float64,split(s,',')[2])==p,rows[2:end]))
    stage,_,beta,counts...=split(selected,',')
    @assert length(counts)==4
    for (M,n) in zip((2,4,6,7),counts)
        runpoint(stage,M,p,parse(Float64,beta),parse(Int,n))
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    confirm(isempty(ARGS) ? .25 : parse(Float64,only(ARGS)))
end
