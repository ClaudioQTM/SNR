# Trace the change of sign at fixed coupling on a regular QRT grid.
include("signals.jl")
args=String[]
for M in (2,4), k in 5:5:300
    append!(args,string.((M,k/1000,.0999)))
end
for M in (6,7),p in (.05,.10)
    append!(args,string.((M,p,.0999)))
end
SearchSignals.main(args)
