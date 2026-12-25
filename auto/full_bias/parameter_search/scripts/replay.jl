# Replay the saved tasks in a fresh workspace or resume from results/blocks.
# Seeds depend on the stage, M, p, beta and record index only.
include("run.jl")
include("signals.jl")
function replay()
    lines = readlines(joinpath(OUT,"runs.csv"))
    @assert first(lines)=="stage,M,p,beta,n,seed"
    jobs = [split(s,',') for s in lines[2:end]]
    sargs = [String(z) for job in jobs for z in job[2:4]]
    SearchSignals.main(sargs)
    for (stage,M,p,b,n,seed) in jobs
        key=join((stage,M,p,b),"_")
        @assert parse(Int,seed)==parse(Int,bytes2hex(sha256("bsr4:"*key))[1:15],base=16)
        runpoint(stage,parse(Int,M),parse(Float64,p),parse(Float64,b),parse(Int,n))
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    replay()
end
